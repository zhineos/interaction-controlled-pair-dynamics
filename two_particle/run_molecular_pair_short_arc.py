"""Nominal-first full-Hilbert-space molecular short-arc field benchmark."""

from itertools import product
import json
from math import pi

import numpy as np
from scipy.integrate import cumulative_simpson, solve_ivp
from scipy.linalg import expm
from scipy.special import jv
from threadpoolctl import threadpool_limits

from ambient_cooling.run_band_projection_audit import check
from two_particle.check_molecular_pair_field import DIRECTIONS, site_phase
from two_particle.check_molecular_pair_short_arc import (
    BASE, OUT as PACKET, PROTOCOL, FIELDS, WIDTH, PacketBands, context, quad_rule, verify_manifest,
)
from two_particle.check_molecular_pair_spectrum import maxabs
from two_particle.molecular_pair_spectrum import E_DIAG, Kernel, distances, relative
from two_particle.run_molecular_pair_spectrum import digest, guesses, js


OUT = BASE/"evolution"
LOCK = PROTOCOL.with_name("MOLECULAR_PAIR_SHORT_ARC_RUN_LOCK.md")
SQ3 = np.sqrt(3.)
A = (3.-2*SQ3)/12
B = (3.+2*SQ3)/12
SCORE = ("norm", "lowest", "bound", "rms_A", "seam", "energy_eV", "hbar_v_a", "hbar_v_c")


def polynomial(z):
    # After m > 2z, the Bessel power-series bound decreases
    # geometrically; compute a longer tail explicitly before cutting.
    m = int(2*z+65)
    order = np.arange(m+1)
    coef = 2*(-1j)**order*jv(order,z)
    coef[0] /= 2
    tail = np.cumsum(abs(coef)[::-1])[::-1]
    keep = np.flatnonzero(tail < 3e-16)[0]
    return coef[:keep]


def exponential(action, state, center, radius, coeff):
    """exp[-i dt (H-center)] via a converged normalized Chebyshev recurrence."""
    def inner(x):
        return (action(x)-center*x)/radius
    a = state
    b = inner(state)
    y = coeff[0]*a+coeff[1]*b
    for c in coeff[2:]:
        a,b = b,2*inner(b)-a
        y += c*b
    return y


class Hamiltonian:
    def __init__(self,h,u,tau,d,F,k,n,scalar):
        self.h,self.u,self.k,self.n,self.d = h,u,k,n,d
        self.p,self.swap = relative(n)
        self.r = np.array(list(h))
        self.t = np.array(list(h.values()))
        self.delta = tau[None,:,:]-tau[:,None,:]
        self.field_offset = F*((tau[:,None,:]+tau[None,:,:])@d) if scalar else np.zeros((4,4))
        self.scalar = scalar
        self.space = self.r[:,None,None,:]+self.delta if not scalar else self.r[:,None,None,:]
        self.fourier = np.exp(1j*(pi*k[:,None,:]+self.p[None,:,:])@self.r.T)
        self.rate = self.space@d
        self.tau = tau

    def one(self,s,axis=None):
        x = self.t*np.exp(-1j*pi*s*self.rate)
        if axis is not None:
            x = x*1j*(self.r[:,None,None,axis]+self.delta[:,:,axis])
        return (self.fourier@x.reshape(-1,16)).reshape(len(self.k),self.n**2,4,4)

    def action(self,a,strength=1.,velocity=False):
        b = a[:,self.swap].swapaxes(-2,-1).copy()
        if velocity:
            return lambda z: (a@z+z@b)/2
        u = self.u*strength
        offset = strength*self.field_offset
        def apply(z):
            y = a@z+z@b
            if self.scalar:
                y+=z*offset
            diag = z[:,:,E_DIAG,E_DIAG].mean(axis=1)
            y[:,:,E_DIAG,E_DIAG] += u*diag[:,None,:]
            return y
        return apply

    def temporal_phase(self,s):
        return np.exp(1j*pi*s*((self.tau[:,None,:]+self.tau[None,:,:])@self.d))


class Instantaneous:
    def __init__(self,h,w,u,k,n,d,tau):
        self.box,self.w,self.u=PacketBands(h,n),w,u
        self.k,self.d,self.tau=k,d,tau
        self.gamma=self.vectors(np.zeros((1,2)))[0,...,0]
        self.cache={}

    def vectors(self,k):
        g=guesses(self.box.h,k,self.u)
        rows=[]
        for t,a in zip(k,g,strict=True):
            j=Kernel(self.box,t,self.w).solve(self.u,a,real=True)
            check(np.all(j["resolved"]),"Instantaneous rank-four projector failed.")
            z=np.fft.fft2(j["state"],axes=(0,1),norm="ortho").reshape(-1,4,4,4)
            rows.append(z)
        return np.asarray(rows)

    def at(self,s):
        if s not in self.cache:
            self.cache[s]=self.vectors(self.k-s*self.d)
        return self.cache[s]

    def initial(self,v):
        columns=v[...,0]
        initial=(np.array([site_phase(self.tau,k) for k in self.k])[:,None,:,:])*columns
        phase=np.einsum("qij,bqij->b",self.gamma.conj(),initial)
        check(np.min(abs(phase))>.999,"Initial band gauge ambiguous.")
        return columns*(phase.conj()/abs(phase))[:,None,None,None]


def density(x,y,w):
    return float(np.dot(w,np.sum(x.conj()*y,axis=(1,2,3)).real))


def diagnostics(kin,s,z,columns,w,grid,axes,metrics):
    phase = 1 if kin.scalar else kin.temporal_phase(s)[None,None,:,:,None]
    amp = np.einsum("bqijr,bqij->br",(columns*phase).conj(),z)
    p=abs(amp)**2
    x=np.fft.ifft2(z.reshape(len(w),grid,grid,4,4),axes=(1,2),norm="ortho")
    prob=abs(x)**2
    d,seam=metrics
    rms=np.sqrt(w@np.sum(prob*d*d,axis=(1,2,3,4)))
    energy=density(z,kin.action(kin.one(s),1.)(z),w)-density(z,z*kin.field_offset,w)
    v = [axes[j]*density(z,kin.action(kin.one(s,j),velocity=True)(z),w) for j in range(2)]
    return np.array([density(z,z,w),w@p[:,0],w@p.sum(axis=1),rms,
                     w@prob[:,seam].sum(axis=(1,2,3)),energy,*v])


def propagate(h,w,u,k,weights,n,steps,F,d,tau,axes,inst=None,scalar=False,watch=False):
    kin=Hamiltonian(h,u,tau,d,F,k,n,scalar)
    b=Instantaneous(h,w,u,k,n,d,tau) if inst is None else inst
    s=np.linspace(0,1/8,steps+1)
    columns=b.at(0.)
    z=b.initial(columns)
    initial=z.copy()
    row, history=[], []
    dgeom=distances(n,tuple(tau.ravel()),tuple(axes))
    # A rigorous operator norm bound in the complete relative Hilbert space.
    lo=-2*sum(np.linalg.norm(x,2) for x in h.values())
    hi=-lo+u
    center=(lo+hi)/2
    rad=(abs(A)+abs(B))*((hi-lo)/2+maxabs(kin.field_offset))
    dt=pi*(s[1]-s[0])/F
    coeff=polynomial(dt*rad)
    for j,t in enumerate(s):
        if j:
            columns=b.at(t)
        row.append(diagnostics(kin,t,z,columns,weights,n,axes,dgeom))
        if watch:
            history.append(z*kin.temporal_phase(t) if scalar else z.copy())
        if j==steps:
            break
        mid=(t+s[j+1])/2
        q=SQ3*(s[1]-s[0])/6
        a0,a1=kin.one(mid-q),kin.one(mid+q)
        for alpha,beta in ((B,A),(A,B)):
            op=kin.action(alpha*a0+beta*a1,.5)
            z=exponential(op,z,center/2,rad,coeff)
    trace=np.asarray(row)
    e=d/axes
    norm=np.linalg.norm(e)
    longitudinal=cumulative_simpson(pi*(trace[:,-2:]@(e/norm)),x=s,initial=0.)
    energy=-(trace[:,5]-trace[0,5])/(2*norm)
    saved={"s":s,"trace":trace,"long_eV_A":longitudinal,"energy_eV_A":energy,
           "initial":initial,"final":z,"momentum":k,"weights":weights}
    return saved,history,{"chebyshev_terms":len(coeff),"max_centered_norm_bound_eV":rad}


def preflight_open(h,u,tau):
    cells=list(product(range(2),repeat=2))
    n=16
    p=np.vstack([r+tau for r in cells])
    T=np.zeros((n,n))
    for i,r in enumerate(cells):
        for j,s in enumerate(cells):
            T[4*i:4*i+4,4*j:4*j+4]=h.get(tuple(np.subtract(s,r)),0.)
    onsite=u*np.eye(n).ravel()
    err={}
    for label,d in DIRECTIONS.items():
        phase=.173
        delta=(p[None,:,:]-p[:,None,:])@d
        direct=T*np.exp(-1j*phase*delta)
        g=np.exp(1j*phase*(p@d))
        orig=np.kron(T,np.eye(n))+np.kron(np.eye(n),T)+np.diag(onsite)
        shifted=np.kron(direct,np.eye(n))+np.kron(np.eye(n),direct)+np.diag(onsite)
        G=np.kron(g,g)
        err[label]=maxabs(shifted-G[:,None]*orig*G.conj())
    check(max(err.values())<1e-13,"Independent two-leg open gauge identity failed.")
    # Independent dense exponential against the actual Chebyshev routine.
    tiny=T[:4,:4]
    v=np.arange(1.,5,dtype=complex)/np.sqrt(30)
    m=exponential(lambda x:tiny@x,v,0.,1.,polynomial(7.))
    err["dense_exponential"]=maxabs(m-expm(-7j*tiny)@v)
    check(err["dense_exponential"]<1e-13,"Chebyshev exponential independent check failed.")
    return err


def stats(out,forecast):
    r=out["trace"]
    x=out["long_eV_A"]
    f=forecast[::(len(forecast)-1)//(len(x)-1)]
    err=maxabs(x-f)
    worst={"initial_lowest":r[0,1],"lowest_min":r[:,1].min(),"bound_min":r[:,2].min(),
           "norm_err":maxabs(r[:,0]-1),"rms_max_A":r[:,3].max(),
           "rms_initial_A":r[0,3],"seam_max":r[:,4].max(),"trace_error_eV_A":err,
           "excursion_eV_A":np.ptp(x),"endpoint_eV_A":x[-1],
           "relative_trace_error":err/np.ptp(f),
           "scalar_energy_identity_eV_A":maxabs(x-out["energy_eV_A"])}
    worst["physics_passed"]=bool(r[0,1]>=.9999 and r[:,1].min()>=.99 and r[:,2].min()>=.999
                             and worst["norm_err"]<1e-9 and worst["rms_max_A"]<=2
                             and worst["rms_max_A"]-worst["rms_initial_A"]<=.5
                             and worst["seam_max"]<1e-7 and worst["relative_trace_error"]<.01)
    return worst


def save_run(tag,arm,label,F,terms,w,u,axes,tau,forecast,order,n,steps,cache,scalar=False,watch=False):
    key=(order,n)
    k,p=quad_rule(order)
    d=DIRECTIONS[label]
    if key not in cache:
        cache[key]=Instantaneous(terms,w,u,k,n,d,tau)
    # Cache exact instantaneous projectors for the common (direction,grid,packet)
    # so that the two field strengths see the same reference subspaces.
    x,history,num=propagate(terms,w,u,k,p,n,steps,F,d,tau,axes,cache[key],scalar,watch)
    result=stats(x,forecast)|num
    np.savez_compressed(OUT/f"{arm}_{label}_{F*1e3:.2f}_{tag}.npz", **x)
    return x,history,result


def delta(a,b):
    x,y=(v["long_eV_A"] for v in (a,b))
    if len(x)>len(y):
        x=x[::(len(x)-1)//(len(y)-1)]
    elif len(y)>len(x):
        y=y[::(len(y)-1)//(len(x)-1)]
    return maxabs(x-y)


def run_arm(name,h,w,u,axes,tau,ref):
    cases={}
    for label in DIRECTIONS:
        cases[label]={}
        cache={}
        for F in FIELDS:
            forecasts=[ref[f"{name}_{label}_order{i}"] for i in (2,3)]
            def run(tag,n,steps,i=2,scalar=False,watch=False):
                return save_run(tag,name,label,F,h,w,u,axes,tau,forecasts[i-2],i,n,steps,cache,scalar,watch)
            coarse,_,a=run("standard",8,128)
            gauge_case=name=="nominal" and label in ("a","diagonal") and F==FIELDS[-1]
            fine,v,b=run("reference",16,256,watch=gauge_case)
            numerical=delta(coarse,fine)
            verdict={"standard":a,"reference":b,"joint_box_step_error_eV_A":numerical}
            if name=="nominal" and label=="a":
                st,_,sm=run("step_only",8,256)
                bo,_,bm=run("box_only",16,128)
                pp,_,pm=run("packet3",16,256,3)
                cs=delta(coarse,st)+delta(st,fine)
                cb=delta(coarse,bo)+delta(bo,fine)
                numerical=max(numerical,cs,cb)
                verdict.update(step_only=sm,box_only=bm,packet3=pm,split_step_box_error_eV_A=max(cs,cb),
                               packet_quadrature_error_eV_A=delta(pp,fine))
            if gauge_case:
                scalar,z,g=run("scalar_gauge",16,256,scalar=True,watch=True)
                ge=max(np.sqrt(np.sum(abs(x-y)**2)) for x,y in zip(v,z,strict=True))
                gp=maxabs(scalar["trace"][:,1:3]-fine["trace"][:,1:3])
                verdict.update(scalar_gauge=g,gauge_error_eV_A=delta(scalar,fine),
                               gauge_state_error=ge,gauge_population_error=gp)
                verdict["gauge_passed"]=bool(ge<1e-5 and gp<1e-6 and g["physics_passed"])
            verdict["box_step_allowance_eV_A"]=numerical
            cases[label][f"{F*1e3:.2f}"]=verdict
            print(name,label,F,js(verdict),flush=True)
    return cases


def audit_allowance(cases,packet,arm,ga,qa):
    for label,fields in cases.items():
        d=abs(packet["raw_contrasts"][label]["signed_eV_A"])
        p=packet["arms"][arm][label]["prediction_static_error_eV_A"]
        for x in fields.values():
            zm=x["reference"]
            err=x["box_step_allowance_eV_A"]+p+zm["scalar_energy_identity_eV_A"]+ga+qa
            x["numerical_allowance_eV_A"]=err
            x["per_arm_passed"]=bool(zm["physics_passed"] and err<.05*d and x.get("gauge_passed",True))
    return all(x["per_arm_passed"] for t in cases.values() for x in t.values())


def free_controls(h,w,axes,tau):
    F=FIELDS[-1]
    d=DIRECTIONS["diagonal"]
    k,weights=quad_rule(2)
    s=np.linspace(0,1/8,257)
    # Here q=k/2 in reciprocal cycles.  The centre-of-mass velocity
    # of the two independent translated electrons equals the single velocity.
    r=np.array(list(h))
    t=np.array(list(h.values()))
    bond=r[:,None,None,:]+tau[None,None,:,:]-tau[None,:,None,:]
    all_v=[]; saved=[]
    for k0 in k:
        static = np.exp(1j*pi*(r@k0))
        def one(x,j=None):
            v=t*static[:,None,None]*np.exp(-1j*pi*x*(bond@d))
            return np.sum(v if j is None else v*1j*bond[...,j],axis=0)
        z0=np.linalg.eigh(one(0.))[1][:,0]
        direct=solve_ivp(lambda x,y:-1j*pi/F*(one(x)@y),(0,1/8),z0,
                         t_eval=s,method="DOP853",rtol=2e-11,atol=2e-12)
        check(direct.success,"Independent one-electron integration failed.")
        v=z0
        alt=[v]
        for a,b in zip(s[:-1],s[1:],strict=True):
            mid=(a+b)/2
            q=SQ3*(b-a)/6
            dt=pi*(b-a)/F
            v1,v2=one(mid-q),one(mid+q)
            first,second=expm(-1j*dt*(B*v1+A*v2)),expm(-1j*dt*(A*v1+B*v2))
            step=second@first
            v=step@v
            alt.append(v)
        alt=np.asarray(alt)
        saved.append((one,z0,direct.y.T,alt))
        all_v.append(np.array([[axes[j]*np.vdot(psi,one(x,j)@psi).real for j in range(2)] for x,psi in zip(s,direct.y.T,strict=True)]))
    # Direct sixteen-dimensional pair integration for a representative
    # momentum leg pair, independently of taking a tensor product of solutions.
    a,b=saved[0],saved[-1]
    def rhs(x,y):
        T=np.kron(a[0](x),np.eye(4))+np.kron(np.eye(4),b[0](x))
        return -1j*pi/F*(T@y)
    rr=solve_ivp(rhs,(0,1/8),np.kron(a[1],b[1]),t_eval=s,method="DOP853",rtol=2e-11,atol=2e-12)
    check(rr.success,"Independent free two-electron integration failed.")
    prod=np.array([np.kron(x,y) for x,y in zip(a[2],b[2],strict=True)])
    product_err=maxabs(rr.y.T-prod)
    # For the smooth occupied weight, copies offset in a by 8/WIDTH
    # cells have zero overlap: cos^4 has only harmonics 0,1,2.
    velocity=weights@np.asarray(all_v).reshape(len(weights),-1)
    direction=d/axes
    x=cumulative_simpson(pi*(velocity.reshape(len(s),2)@(direction/np.linalg.norm(direction))),x=s,initial=0.)
    traces=[np.array([[axes[j]*np.vdot(psi,row[0](s0,j)@psi).real for j in range(2)]
                      for s0,psi in zip(s,row[3],strict=True)]) for row in saved]
    y=cumulative_simpson(pi*((weights@np.asarray(traces).reshape(len(weights),-1)).reshape(len(s),2)@
                              (direction/np.linalg.norm(direction))),x=s,initial=0.)
    np.savez_compressed(OUT/"free_controls.npz",s=s,single_dop853_eV_A=x,single_cf4_eV_A=y,
                        separated_product_eV_A=x,product_vector=prod,pair_direct_vector=rr.y.T)
    return {"F_eV":F,"separated_translation_cells":int(8/WIDTH),
            "pair_factorization_error":product_err,"single_trace_crosscheck_eV_A":maxabs(x-y),
            "single_endpoint_eV_A":x[-1],"separated_endpoint_eV_A":x[-1],
            "passed":bool(product_err<1e-7 and maxabs(x-y)<1e-5*w)}


def main():
    verify_manifest(PACKET, PACKET/"SHA256SUMS")
    p=json.loads((PACKET/"results.json").read_text())
    check(p["all_passed"] and p["protocol_sha256"]==digest(PROTOCOL),"Packet/field registration not qualified.")
    check(not OUT.exists(),"Use a fresh short-arc output folder.")
    h,w,u,axes,tau,_=context()
    OUT.mkdir()
    result={"packet_manifest_sha256":digest(PACKET/"SHA256SUMS"),"frozen_protocol_sha256":digest(PROTOCOL),
            "propagation_lock_sha256":digest(LOCK),"trace_columns":SCORE,
            "runs":{},"raw_contrasts":{}}
    with np.load(PACKET/"packet_forecasts_and_tubes.npz",allow_pickle=False) as ref, threadpool_limits(limits=1):
        result["operator_checks"]=preflight_open(h["nominal"],u,tau)
        runs=result["runs"]
        n=runs["nominal"]=run_arm("nominal",h["nominal"],w,u,axes,tau,ref)
        ga=max(x.get("gauge_error_eV_A",0.) for y in n.values() for x in y.values())
        qa=max(x.get("packet_quadrature_error_eV_A",0.) for y in n.values() for x in y.values())
        result["nominal_passed"]=audit_allowance(n,p,"nominal",ga,qa)
        if result["nominal_passed"]:
            raw=runs["raw"]=run_arm("raw",h["raw"],w,u,axes,tau,ref)
            result["raw_per_arm_passed"]=audit_allowance(raw,p,"raw",ga,qa)
            for label,x in raw.items():
                d=p["raw_contrasts"][label]["signed_eV_A"]
                result["raw_contrasts"][label]={}
                for field,r in x.items():
                    a=n[label][field]
                    val=r["reference"]["excursion_eV_A"]-a["reference"]["excursion_eV_A"]
                    num=r["numerical_allowance_eV_A"]+a["numerical_allowance_eV_A"]
                    good=r["per_arm_passed"] and val*d>0 and abs(val-d)<.20*abs(d) and num<.10*abs(d)
                    result["raw_contrasts"][label][field]={"measured_eV_A":val,"forecast_eV_A":d,
                                                          "numerical_uncertainty_eV_A":num,"passed":bool(good)}
            result["raw_passed"]=all(x["passed"] for z in result["raw_contrasts"].values() for x in z.values())
            if result["raw_passed"]:
                mm=runs["matched"]=run_arm("matched",h["matched"],w,u,axes,tau,ref)
                result["matched_passed"]=audit_allowance(mm,p,"matched",ga,qa)
            result["controls"]=free_controls(h["nominal"],w,axes,tau)
    (OUT/"results.json").write_text(json.dumps(js(result),indent=2,allow_nan=False)+"\n")
    (OUT/"SHA256SUMS").write_text("".join(f"{digest(p)}  {p.name}\n" for p in sorted(OUT.iterdir())))
    print("Gates:", {k:v for k,v in result.items() if k.endswith("_passed")},flush=True)


if __name__=="__main__":
    main()
