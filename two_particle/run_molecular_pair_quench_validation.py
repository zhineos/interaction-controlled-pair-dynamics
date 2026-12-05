"""Drive only the registered same-state nominal diagonal quench validation."""

import ctypes as ct
import json
import os
from math import pi
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from time import perf_counter

import numpy as np
from scipy.integrate import cumulative_simpson, solve_ivp
from threadpoolctl import threadpool_limits

from two_particle.check_molecular_pair_quench_preparation import (
    D, FIELD, INITIAL, N, OUT as PREP, PROTOCOL, blocks, contraction, run,
)
from two_particle.run_molecular_pair_raw_reversal import save_arrays, write_json
from two_particle.run_molecular_pair_short_arc import density


OUT = PREP.parent/"finite_time"
PREPARATION = run.ROOT/"two_particle"/"molecular_pair_quench_preparation.sha256"
SOURCE = Path(__file__).with_name("molecular_quench_one_leg.cpp")
COARSE, REF = 2048, 4096


def load_initial(n, order):
    path = INITIAL if n==N else run.OUT/f"nominal_diagonal_0.20_n32{'' if order==2 else '_quad3'}.npz"
    with np.load(path,allow_pickle=False) as z:
        ans = [z[key] for key in ("initial","k","weights")]
        run.check(np.array_equal(z["score_s"],run.CLOCK),"Archived score grid changed.")
    k,w = run.quad_rule(order)
    run.check(np.array_equal(ans[1],k) and np.array_equal(ans[2],w)
              and ans[0].shape==(len(w),n*n,4,4),"Wrong archived state or quadrature.")
    return ans


class OneLeg:
    def __init__(self, directory, h, tau, axes):
        so = directory/"one_leg.dylib"
        subprocess.run(["clang++",*run.FLAGS,str(SOURCE),"-o",str(so)],check=True)
        self.lib = ct.CDLL(str(so))
        self.solve = self.lib.quench_one_leg
        self.solve.argtypes = [ct.c_int]*5+[ct.c_void_p]*11
        self.solve.restype = ct.c_int
        self.r = np.array(list(h))
        self.t = np.array(list(h.values()))
        self.bond = (self.r[:,None,None,:]+tau[None,None,:,:]-tau[None,:,None,:])@D
        self.v = FIELD*(tau@D)
        self.rates = np.unique(self.r@D)
        self.radius = (abs(run.A)+abs(run.B))*(sum(np.linalg.norm(t,2) for t in self.t)+run.maxabs(self.v))
        self.norm = np.linalg.norm(D/axes)
        self.tau = tau

    def operators(self, p):
        spatial = np.exp(1j*p@self.r.T)
        s = [spatial[...,self.r@D==rate] for rate in self.rates]
        hs,js = [],[]
        for phase,d in zip(s,self.rates,strict=True):
            mask = self.r@D==d
            hs.append(np.einsum("...r,rij->...ij",phase,self.t[mask],optimize=True))
            js.append(np.einsum("...r,rij->...ij",phase,1j*self.bond[mask]*self.t[mask],optimize=True))
        return np.array(hs),np.array(js)

    def evolve(self, p, factors, weights, steps):
        h,v = self.operators(p)
        s = np.linspace(0,1/8,steps+1)
        ds = s[1]-s[0]
        gauss = np.stack([np.exp(-1j*pi*(s+c*ds)[:,None]*self.rates)
                          for c in (.5-np.sqrt(3)/6,.5+np.sqrt(3)/6)])
        first = (run.B*gauss[0]+run.A*gauss[1])/self.radius
        second = (run.A*gauss[0]+run.B*gauss[1])/self.radius
        phase = np.exp(-1j*pi*s[:,None]*self.rates)
        coef = run.polynomial(pi*ds*self.radius/FIELD)
        count = factors.size//16
        samples = np.empty((257,*factors.shape),complex)
        raw_current = np.empty(len(s))
        vals = [np.ascontiguousarray(a) for a in (h,v,phase,first,second,self.v/(2*self.radius),coef,factors,weights)]
        ptr = lambda x: ct.c_void_p(x.ctypes.data)
        begin = perf_counter()
        status = self.solve(count,len(self.rates),steps,len(coef),min(8,os.cpu_count() or 1),
                            *(ptr(x) for x in vals),ptr(samples),ptr(raw_current))
        run.check(status==0,f"One-leg solver status {status}.")
        sec = perf_counter()-begin
        print(f"One leg: {count} momenta, {steps} steps, {sec:.1f}s",flush=True)
        return samples, pi/self.norm*raw_current, s, h, v, sec

    def mapped(self, s, x):
        phase = np.exp(1j*pi*s*(self.tau@D))
        return phase[:,None]*x

    def dop853(self, k):
        p = pi*k
        init = np.broadcast_to(np.eye(4,dtype=complex),(len(k),4,4))
        samples,_,_,_,_,_ = self.evolve(p,init,np.ones(len(k)),REF)
        solutions = []
        for q in p:
            bare = np.exp(1j*q@self.r.T)[:,None,None]*self.t

            def rhs(s, y):
                h = np.sum(bare*np.exp(-1j*pi*s*self.bond),axis=0)
                return (-1j*pi/FIELD*h@y.reshape(4,4)).ravel()

            sol = solve_ivp(rhs,(0,1/8),np.eye(4,dtype=complex).ravel(),t_eval=run.CLOCK,
                            method="DOP853",rtol=2e-12,atol=2e-13)
            run.check(sol.success,"Independent one-electron DOP853 did not finish.")
            solutions.append(sol.y.T.reshape(257,4,4))
        dop = np.array(solutions).transpose(1,0,2,3)
        mapped = np.array([self.mapped(s,x) for s,x in zip(run.CLOCK,samples,strict=True)])
        diff = np.linalg.norm(mapped-dop,axis=(-2,-1))
        return {"dop853_temporal":dop,"one_leg_temporal":mapped,"state_norm_error":diff,"score_s":run.CLOCK}


def energy_trace(energy, norm):
    # The switch-on removes U before the reference energy is evaluated.
    return -(energy-energy[0])/(2*norm)


def integrated(s, current, steps):
    full = cumulative_simpson(current,x=s,initial=0.)
    half = cumulative_simpson(current[::2],x=s[::2],initial=0.)
    return full[::steps//256],run.maxabs(full[::2]-half)


def reduced(engine, n, order, steps, full=None, direct_kin=None):
    state,k,w = load_initial(n,order)
    q,swap = run.relative(n)
    p = pi*k[:,None,:]+q[None,:,:]
    samples,current,s,h,v,seconds = engine.evolve(p,state,np.repeat(w,n*n),steps)
    hminus,vminus = h[:,:,swap],v[:,:,swap]
    norm = engine.norm
    renergy,rj,trace = [],[],[]
    de,dj,err_rho,err_trace = [],[],[],[]
    for i,s0 in enumerate(run.CLOCK):
        x = samples[i]
        rp = x@x.swapaxes(-1,-2).conj()
        rm = rp[:,swap]  # Same evolution on the exchange-related minus leg.
        coeff = np.exp(-1j*pi*s0*engine.rates)
        kl,kr,jl,jr = [np.einsum("r,rbqij->bqij",coeff,a,optimize=True) for a in (h,hminus,v,vminus)]
        renergy.append(contraction(rp,kl,w)+contraction(rm,kr,w))
        rj.append(pi/(2*norm)*(contraction(rp,jl,w)+contraction(rm,jr,w)))
        trace.append(np.trace(rp,axis1=-2,axis2=-1).real.sum(axis=1))
        if full is not None:
            z = run.expand(full,i,n)
            dp,dm = blocks(z)
            phase = np.exp(1j*pi*s0*(engine.tau@D))
            gauge = phase[:,None]*phase.conj()
            ep,em = gauge*rp-dp,gauge*rm-dm
            err_rho.append(np.sqrt(np.linalg.norm(ep.ravel())**2+np.linalg.norm(em.ravel())**2))
            err_trace.append(run.maxabs(np.trace(dp+dm,axis1=-2,axis2=-1).sum(axis=1)-2))
            de.append(density(z,direct_kin.action(direct_kin.one(s0))(z),w))
            dj.append(pi/norm*sum(D[j]*density(z,direct_kin.action(direct_kin.one(s0,j),velocity=True)(z),w)
                                  for j in range(2)))
    fine,half = integrated(s,current,steps)
    energy = np.array(renergy)
    rj,trace = np.array(rj),np.array(trace)
    literal = run.maxabs(rj-current[::steps//256])
    run.check(literal<1e-10,"One-leg microstep current disagrees with direct density contraction.")
    edisp = energy_trace(energy,norm)
    end = samples[-1]
    end_rho = end@end.swapaxes(-1,-2).conj()
    arrays = {"s":s,"score_s":run.CLOCK,"k":k,"weights":w,"reduced_micro_current":current,
              "reduced_scored_current":rj,"reduced_kinetic_energy":energy,"reduced_D_eV_A":fine,
              "reduced_energy_D_eV_A":edisp,"reduced_trace_per_fiber":trace,
              "reduced_final_density_plus_scalar":end_rho,"reduced_final_density_minus_scalar":end_rho[:,swap]}
    scores = {"steps":steps,"relative_box":n,"packet_order":order,"reduced_native_seconds":seconds,
              "half_current_error_eV_A":half,"energy_error_eV_A":run.maxabs(edisp-fine),
              "literal_current_error_eV_A":literal,"max_unit_trace_error":run.maxabs(trace-1),
              "peak_to_peak_eV_A":float(np.ptp(fine))}
    if full is not None:
        direct_end = run.expand(full,-1,n)
        dp,dm = blocks(direct_end)
        de,dj = np.array(de),np.array(dj)
        stride = steps//256
        direct_edisp = energy_trace(de,norm)
        run.check(run.maxabs(dj-full["current"][::stride])<1e-10,"Direct current contraction mismatch.")
        arrays.update(direct_kinetic_energy=de,direct_scored_current=dj,direct_D_eV_A=full["dense"],
                      direct_micro_current=full["current"],direct_energy_D_eV_A=direct_edisp,
                      direct_final_density_plus_temporal=dp,direct_final_density_minus_temporal=dm,
                      density_frobenius_error=err_rho,direct_trace_error=err_trace)
        scores.update(direct_native_seconds=full["seconds"],direct_post_quench_energy_eV=de[0],
                      density_frobenius_error=max(err_rho),current_agreement_eV_A=run.maxabs(rj-dj),
                      micro_current_agreement_eV_A=run.maxabs(current-full["current"]),
                      displacement_agreement_eV_A=run.maxabs(fine-full["dense"]),
                      direct_energy_error_eV_A=run.maxabs(direct_edisp-full["dense"]),
                      direct_half_current_error_eV_A=full["half_error"])
    return arrays,scores


def seal(result):
    write_json(OUT/"results.json",result)
    (OUT/"SHA256SUMS").write_text("".join(f"{run.digest(p)}  {p.name}\n" for p in sorted(OUT.iterdir())))
    print("Quench method validation passed:", result["passed"],flush=True)


def main():
    run.check(not OUT.exists(),"Use a fresh one-case finite-time archive.")
    run.verify_manifest(run.ROOT,PREPARATION)
    run.verify_manifest(PREP,PREP/"SHA256SUMS")
    for archive in (run.OUT,run.PACKET):
        run.verify_manifest(archive,archive/"SHA256SUMS")
    prep=json.loads((PREP/"results.json").read_text())
    run.check(prep["passed"] and prep["protocol_sha256"]==run.digest(PROTOCOL)
              and prep["source_state_sha256"]==run.digest(INITIAL),"Static preparation gate was not qualified.")
    arm,_,_,axes,tau,_ = run.context()
    h = arm["nominal"]
    packet = json.loads((run.PACKET/"results.json").read_text())
    limit = .05*abs(packet["raw_contrasts"]["diagonal"]["signed_eV_A"])
    state,k,w = load_initial(N,2)
    result = {"case":"nominal/diagonal/0.20","protocol_sha256":run.digest(PROTOCOL),
              "preparation_sha256":run.digest(PREPARATION),"initial_archive_sha256":run.digest(INITIAL),
              "runner_sha256":run.digest(Path(__file__)),"one_leg_source_sha256":run.digest(SOURCE),
              "direct_source_sha256":run.digest(run.SOURCE),
              "compiler":subprocess.check_output(["clang++","--version"],text=True),"flags":run.FLAGS,
              "budget_limit_eV_A":limit,"quench_U_eV":0.}
    OUT.mkdir()
    with TemporaryDirectory(dir=run.PREFERRED_TEMP if run.PREFERRED_TEMP.is_dir() else None) as temp, \
            threadpool_limits(limits=1):
        engine = OneLeg(Path(temp),h,tau,axes)
        direct = run.Kernel(Path(temp))
        full = direct.run(h,0.,tau,D,axes,FIELD,k,w,N,REF,"peierls",state)
        print(f"Direct two-electron reference: {full['seconds']:.1f}s",flush=True)
        kin = run.Hamiltonian(h,0.,tau,D,FIELD,k,N,False)
        a,x = reduced(engine,N,2,REF,full,kin)
        del full
        save_arrays(OUT/"reference.npz",a)
        dep = engine.dop853(k)
        save_arrays(OUT/"dop853_q0.npz",dep)
        stateerr = run.maxabs(dep["state_norm_error"])
        run.check(max(abs(q-prep["kinetic_energy_eV"]) for q in (x["direct_post_quench_energy_eV"],a["reduced_kinetic_energy"][0]))<1e-11,
                  "Energy was not referenced to the prepared state immediately after removal of U.")
        checks = {"density":x["density_frobenius_error"]<1e-8,"current":x["current_agreement_eV_A"]<1e-8,
                  "displacement":x["displacement_agreement_eV_A"]<1e-9,"dop853_q0":stateerr<1e-7}
        result.update(reference=x,q0_dop853_state_norm=stateerr,method_gates=checks,passed=False)
        print("Reference and DOP853 gates:",run.js(result),flush=True)
        if not all(checks.values()):
            seal(result)
            return
        rest = {}
        for name,n,order,steps in (("coarse",N,2,COARSE),("box32",32,2,REF),("quad3",32,3,REF)):
            data,record = reduced(engine,n,order,steps)
            save_arrays(OUT/f"{name}.npz",data)
            rest[name] = data,record
    b,c,y = (rest[name][0]["reduced_D_eV_A"] for name in ("coarse","box32","quad3"))
    z = a["reduced_D_eV_A"]
    accepted = [x,rest["box32"][1],rest["quad3"][1]]
    terms = {"time":run.maxabs(z-b),"box":run.maxabs(z-c),"packet":run.maxabs(c-y),
             "current_integration":max(x["direct_half_current_error_eV_A"],
                                       *(q["half_current_error_eV_A"] for q in accepted)),
             "energy_identity":max(x["direct_energy_error_eV_A"],*(q["energy_error_eV_A"] for q in accepted)),
             "implementation":x["displacement_agreement_eV_A"]}
    total = sum(terms.values())
    result.update(refinements={name:q[1] for name,q in rest.items()},budget_terms_eV_A=terms,
                  budget_eV_A=total,budget_passed=total<limit,passed=total<limit)
    print("Time, box and packet allowance:",run.js(terms),flush=True)
    seal(result)


if __name__ == "__main__":
    main()
