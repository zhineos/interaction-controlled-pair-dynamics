"""Residual-enclosed contour generator and continuous Lagrange slab."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from decimal import Decimal
from fractions import Fraction as Q
import json
from math import factorial
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits

from two_particle import certify_molecular_pair_static_extension as ext


iv, I, C = ext.iv, ext.I, ext.C
ROOT = ext.ROOT
LOCK = Path(__file__).with_name("molecular_pair_reduced_generator_pilot_registration.sha256")
M, DEGREE = 96, 10
J0, NODE, ARM = 128, 0, "raw"
SPAN, RHO = Q(1,2048), Q(1,128)
LOWER_S = Q(".65")


def hi(x):
    return Q(float(x.u))


def norm(x):
    return hi(ext.frob(x))


def rad(x,e):
    box = I.rat(-e,e)
    return C(x.r+box,x.i+box)


def narrow(x):
    mid = C.pt(x.center())
    return mid,norm(x-mid)


def sym(z):
    return (z+z.conj().T)*.5


def skew(z):
    return (z-z.conj().T)*.5


def pq(u,b,m1):
    c,r = u+b,u/2
    lo,ho = Q(".80"),Q("1.55")
    def tail(x):
        return x**M/(1-x**M)
    lower = u-b
    p = max(tail(b/r),tail(r/lower))
    deriv = (lo*m1/min(lo-b,lower-lo)**2*tail(lo/r) +
             ho*m1/min(ho-b,lower-ho)**2*tail(r/ho))
    return c,r,p,deriv


def derivatives(hops,tc):
    rate = [abs(rec["R"][1]+tc[rec["j"]]-tc[rec["i"]]) for rec in hops]
    sums = [sum(abs(Q(x["h_eV"][ARM]))*v for x,v in zip(hops,rate,strict=True) if x["i"]==i)
            for i in range(4)]
    return 2*iv.PI[1]*max(sums),iv.PI[1]*max(rate)


def seed():
    global HOP,U,B,TC,M1,LAMBDA,J,ONE,ETA,THREAD_LIMIT
    THREAD_LIMIT = threadpool_limits(limits=1)
    HOP,U,b = iv.exact_model()
    B = b[ARM]
    model = json.loads(iv.MODEL.read_text(),parse_float=Decimal)
    TC = [Q(row[1]) for row in model["tau_fractional_ac"]]
    M1,LAMBDA = derivatives(HOP,TC)
    J = np.broadcast_to(np.eye(16,dtype=complex)[:,iv.CONTACT]/64,(64**2,16,4)).copy()
    ONE = C.pt(np.eye(4))
    ETA = I.rat(Q(".0002")/iv.PI[1],Q(".0002")/iv.PI[0])


def contact(z):
    return z[:,iv.CONTACT,:].sum0().scale(I.rat(Q(1,64)))


def add_contact(h,z):
    c = contact(z).scale(I.rat(U/64))
    for x,y,f in ((h.r.l,c.r.l,iv.down),(h.r.u,c.r.u,iv.up),
                  (h.i.l,c.i.l,iv.down),(h.i.u,c.i.u,iv.up)):
        x[:,iv.CONTACT,:] = f(x[:,iv.CONTACT,:]+y)
    return h


class NumericWoodbury:
    """Untrusted candidate actions; later checked against interval H."""

    def __init__(self,h):
        mid = h.center()
        e,v = np.linalg.eigh((mid+mid.conj().swapaxes(-1,-2))*.5)
        self.l,self.r = v[0,:,None],v[1,:,None]
        self.legs = e[0,:,:,None]+e[1,:,None,:]
        self.jhat = self.to_eigen(J)

    def to_eigen(self,x):
        y = x.reshape(4096,4,4,4).transpose(0,3,1,2)
        return self.l.conj().swapaxes(-1,-2) @ y @ self.r.conj()

    def from_eigen(self,x):
        y = self.l @ x @ self.r.swapaxes(-1,-2)
        return y.transpose(0,2,3,1).reshape(4096,16,4)

    def begin(self,z):
        self.inv = 1/(z-self.legs[:,None])
        self.col = self.from_eigen(self.jhat*self.inv)
        self.small = np.eye(4)-float(U)*self.compress(self.col)

    @staticmethod
    def compress(x):
        return x[:,iv.CONTACT,:].sum(axis=0)/64

    def source(self):
        return self.col @ np.linalg.solve(self.small,np.eye(4))

    def apply(self,x):
        y = self.from_eigen(self.to_eigen(x)*self.inv)
        return y+float(U)*self.col @ np.linalg.solve(self.small,self.compress(y))


def resolvent_actions(h,hp,c,r,sample):
    gen = NumericWoodbury(h)
    p,p1 = None,None
    dist = (U-2*B)/2
    res_a,res_b = Q(0),Q(0)
    R = I.rat(r)
    for j in range(M):
        angle = Q(2*(j if j<M//2 else j-M),M)
        w = iv.phase(*iv.interval_mul(iv.PI,(angle,angle))).scale(R)
        z = C(I.rat(c)+w.r,w.i)
        gen.begin(complex(z.center()))
        x = C.pt(gen.source())
        dy = ext.partner_action(hp,x)
        y = C.pt(gen.apply(dy.center()))
        ra = norm(z*x-add_contact(ext.partner_action(h,x),x)-C.pt(J))
        rb = norm(z*y-add_contact(ext.partner_action(h,y),y)-dy)
        res_a,res_b = max(res_a,ra),max(res_b,rb)
        ax,bx = w*x,w*y
        p,p1 = (ax,bx) if p is None else (p+ax,p1+bx)
    z,e = narrow(p.scale(I.rat(Q(1,M))))
    z1,e1 = narrow(p1.scale(I.rat(Q(1,M))))
    _,_,t0,t1 = pq(U,B,M1)
    ea = e+r*res_a/dist+2*t0
    eb = e1+r*(res_b+M1*res_a/dist)/dist+2*t1
    print("resolved contour sample",sample,flush=True)
    return z,z1,ea,eb,res_a,res_b


def conjugate_small(x,err,d):
    z,e = narrow(d@x@d.adj())
    return z,err+e


def check_gauge(j,h,hp):
    # Independent cell-only derivative (all offsets zero); compare
    # the physical derivative with the resulting donor commutator.
    _,hp0 = ext.assemble(HOP,ARM,NODE,j,[Q(0)]*4)
    offsets = [[TC[i]-TC[k] for k in range(4)] for i in range(4)]
    rate_l = np.array([[I.rat(*iv.interval_mul(iv.PI,(d,d))).l for d in row] for row in offsets])
    rate_u = np.array([[I.rat(*iv.interval_mul(iv.PI,(d,d))).u for d in row] for row in offsets])
    comm = C(-h.i,h.r).scale(I(rate_l,rate_u))
    err = norm(hp-hp0-comm)
    assert err<Q("1e-9") and abs((hp-hp0).center()).max()>.01
    return err


def compute_point(i):
    s = Q(J0,2048)+SPAN*Q(i,DEGREE)
    j = 2048*s
    h,hp = ext.assemble(HOP,ARM,NODE,j,TC)
    gauge = check_gauge(j,h,hp)
    c,r,*_ = pq(U,B,M1)
    a,b,ea,eb,ra,rb = resolvent_actions(h,hp,c,r,i)
    g = C.pt(sym(contact(a).center()))
    g1 = C.pt(sym(contact(b).center()))
    eG = ea+norm(g-contact(a))
    eG1 = eb+norm(g1-contact(b))
    cv,ec = narrow((ext.adj3(a)@b).sum0())
    ec += (1+ea)*eb+2*ea
    hx = add_contact(ext.partner_action(h,a),a)
    mv,em = narrow((ext.adj3(a)@hx).sum0())
    em += (U+2*B)*ea*(2+ea)
    gram_check = norm(cv+cv.adj()-g1)
    assert gram_check<Q("1e-8")
    # Validate the three small-matrix solves without trusting their
    # diagonalizer, inverse or computed square-root residual.
    d,v = np.linalg.eigh(g.center())
    S = C.pt(sym((v*np.sqrt(d))@v.conj().T))
    L = C.pt(np.linalg.solve(S.center(),np.eye(4)))
    s0_lower = 1-Q(ext.row_bound(S-ONE))
    assert s0_lower>Q(".5")
    eS = (norm(g-S@S)+eG)/(LOWER_S+s0_lower)
    eL = (norm(ONE-S@L)+eS*norm(L))/LOWER_S
    ds,vs = np.linalg.eigh(S.center())
    D = C.pt(sym(vs@((vs.conj().T@g1.center()@vs)/(ds[:,None]+ds[None,:]))@vs.conj().T))
    eD = (norm(g1-S@D-D@S)+eG1+2*eS*norm(D))/(2*LOWER_S)
    nl = norm(L)

    def trilin_err(mid,err):
        k = norm(mid)
        return eL*(k+err)/LOWER_S+nl*err/LOWER_S+nl*k*eL

    conn,econn = narrow(L@cv@L-D@L)
    econn += trilin_err(cv,ec)+eD/LOWER_S+norm(D)*eL
    mech,emech = narrow(L@mv@L)
    emech += trilin_err(mv,em)
    # Return to the physical contact convention. A and A' were both
    # evaluated as instantaneous cell-frame transforms, not as the
    # derivative of a cell-only spectral projector.
    phases = [iv.phase(*iv.interval_mul(iv.PI,(2*s*t,2*s*t))) for t in TC]
    phase_diag = iv.stack(phases)
    unit = C(phase_diag.r[:,None]*I.pt(np.eye(4)),phase_diag.i[:,None]*I.pt(np.eye(4)))
    conn,econn = conjugate_small(conn,econn,unit)
    mech,emech = conjugate_small(mech,emech,unit)
    heff,eh = narrow(mech+C(conn.i,-conn.r).scale(ETA)-ONE.scale(I.rat(U)))
    eh += emech+hi(ETA)*econn
    adjoints = {"connection":norm(conn+conn.adj()),"generator":norm(heff-heff.adj())}
    assert max(adjoints.values())<Q("1e-8")
    cp,hp0 = C.pt(skew(conn.center())),C.pt(sym(heff.center()))
    econn += norm(cp-conn)
    eh += norm(hp0-heff)
    out = {"s":str(s),"generator_center":record(hp0),"connection_center":record(cp),
           "generator_error_upper_eV":out_hi(eh),"connection_error_upper":out_hi(econn),
           "inverse_action_residual_upper_eV":out_hi(ra),"derivative_action_residual_upper_eV":out_hi(rb),
           "A_error_upper_frobenius":out_hi(ea),"Aprime_error_upper_frobenius":out_hi(eb),
           "gauge_derivative_difference_upper_eV":out_hi(gauge),"gram_derivative_residual":out_hi(gram_check),
           "adjoint_defect":{k:out_hi(v) for k,v in adjoints.items()}}
    return out


def record(z):
    return {"real":z.r.l.tolist(),"imag":z.i.l.tolist()}


def out_hi(q):
    return float(I.rat(q).u)


def lebesgue():
    # Bound the Lagrange factor on each of 128 cells in x∈[0,1].
    maximum = Q(0)
    for j in range(128):
        a,b = Q(j,128),Q(j+1,128)
        v = Q(0)
        for k in range(DEGREE+1):
            f = Q(DEGREE**DEGREE,factorial(k)*factorial(DEGREE-k))
            for i in range(DEGREE+1):
                if i!=k:
                    t = Q(i,DEGREE)
                    f *= max(abs(a-t),abs(b-t))
            v += f
        maximum = max(maximum,v)
    return maximum


def analytic_norms(u,b,m1,max_rate):
    # Exact rational majorants on complex-time disks about any real
    # point of the slab. Use exp(x)≤1/(1-x), x∈[0,1).
    assert max_rate*RHO<1
    mhp = m1/(1-max_rate*RHO)
    dh = mhp*RHO
    dist = (u-2*b)/2
    assert dist>dh
    r = u/2
    eP = r*dh/(dist*(dist-dh))
    g0 = 1-2*b/u
    assert 0<g0-eP
    q = iv.sqrt_rat(g0-eP)[0]
    assert q>0
    Linv = 1/q
    P = r/(dist-dh)
    Pprime = r*mhp/(dist-dh)**2
    V = P*Linv
    Vprime = Pprime*Linv+P*Linv**3*Pprime/2
    connection = V*Vprime
    generator = V*V*(u+2*b+dh)+Q(".0002")/iv.PI[0]*connection+u
    return generator,connection


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--workers",type=int,default=3,choices=(1,2,3))
    args = p.parse_args()
    if args.out.exists():
        raise FileExistsError(args.out)
    ext.rob.run.verify_manifest(ROOT,LOCK)
    ext.rob.verify_upstream()
    seed()
    with ProcessPoolExecutor(max_workers=args.workers,initializer=seed) as pool:
        frames = list(pool.map(compute_point,range(DEGREE+1)))
    norm_h,norm_c = analytic_norms(U,B,M1,LAMBDA)
    rem_h,rem_c = (q*(SPAN/RHO)**(DEGREE+1) for q in (norm_h,norm_c))
    Lb = lebesgue()
    h_err = Lb*Q(max(x["generator_error_upper_eV"] for x in frames))+rem_h
    c_err = Lb*Q(max(x["connection_error_upper"] for x in frames))+rem_c
    _,_,p0,p1 = pq(U,B,M1)
    result = {"scope":"One continuous raw node-0 slab; no propagation.",
              "slab_s":[str(Q(J0,2048)),str(Q(J0+1,2048))],"contour_nodes":M,
              "polynomial_degree":DEGREE,"lebesgue_upper":out_hi(Lb),
              "analytic_disk_radius":str(RHO),
              "analytic_norm_upper":[out_hi(norm_h),out_hi(norm_c)],
              "analytic_remainder_upper":[out_hi(rem_h),out_hi(rem_c)],
              "contour_truncation_upper_P_and_Pprime":[out_hi(p0),out_hi(p1)],
              "slab_generator_error_upper_eV":out_hi(h_err),
              "slab_connection_error_upper":out_hi(c_err),
              "passes":bool(h_err<Q("5e-9") and c_err<Q("2e-6")),"points":frames}
    ext.save(args.out,result)
    print("Continuous slab",h_err.numerator/h_err.denominator,c_err.numerator/c_err.denominator,
          "passes",result["passes"],flush=True)


if __name__=="__main__":
    main()
