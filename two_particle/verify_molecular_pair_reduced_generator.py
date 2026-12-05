"""Check continuous-slab reduction; independent static finite-difference spot check."""

from fractions import Fraction as Q
import json

import numpy as np
from threadpoolctl import threadpool_limits

from two_particle import certify_molecular_pair_reduced_generator as gen
from two_particle import check_molecular_pair_spectral_robustness as rob


PATH = gen.ROOT/"reports/molecular_pair_spectral_robustness/reduced_generator_pilot.json"


def value(x):
    return np.asarray(x["real"])+1j*np.asarray(x["imag"])


def interp(points,x,key):
    n = len(points)-1
    out = np.zeros((4,4),complex)
    for j,pt in enumerate(points):
        factor = Q(1)
        for k in range(n+1):
            if k!=j:
                factor *= (x-Q(k,n))/Q(j-k,n)
        out += float(factor)*value(pt[key])
    return out


def numeric_frame(s):
    hs,w,u,_,tau,_ = rob.run.context()
    h = hs[gen.ARM]
    k = rob.run.quad_rule(2)[0][gen.NODE:gen.NODE+1]
    bands = rob.PacketBands(h,rob.N)
    kin = rob.run.Hamiltonian(h,u,tau,rob.pilot.D,rob.pilot.F,k,rob.N,False)
    en,z,*_ = rob.spectral_frame(h,bands,w,u,k,kin,s)
    z = z[0].reshape(4096,16,4)
    t = z[:,gen.iv.CONTACT,:].sum(axis=0)/64  # J* Z
    gram = t@t.conj().T
    d,g = np.linalg.eigh(gram)
    L = (g/np.sqrt(d))@g.conj().T
    v = t.conj().T@L
    return (z@v).reshape(-1,4),v.conj().T@np.diag(en[0])@v


def main():
    rob.run.verify_manifest(gen.ROOT,gen.LOCK)
    r = json.loads(PATH.read_text())
    points = r["points"]
    assert len(points)==11 and r["contour_nodes"]==96 and r["polynomial_degree"]==10 and r["passes"]
    dates = tuple(map(Q,r["slab_s"]))
    assert dates==(Q(128,2048),Q(129,2048))
    for i,p in enumerate(points):
        assert Q(p["s"])==dates[0]+Q(i,10)*(dates[1]-dates[0])
        h,c = (value(p[name]) for name in ("generator_center","connection_center"))
        np.testing.assert_array_equal(h,h.conj().T)
        np.testing.assert_array_equal(c,-c.conj().T)
        assert all(0<=Q(z)<Q("1e-8") for z in
                   (*p["adjoint_defect"].values(),p["gram_derivative_residual"]))
        assert 0<=Q(p["gauge_derivative_difference_upper_eV"])<Q("1e-9")
        for key in ("inverse_action_residual_upper_eV","derivative_action_residual_upper_eV",
                    "A_error_upper_frobenius","Aprime_error_upper_frobenius",
                    "generator_error_upper_eV","connection_error_upper"):
            assert Q(p[key])>=0
    L = gen.lebesgue()
    gen.seed()
    gamma = gen.U-2*gen.B
    assert gamma/gen.U>Q(".43075745")>gen.LOWER_S**2
    assert gen.M1/gamma<2  # the pointwise C estimate uses ||A'|| <= 2
    assert Q(r["analytic_disk_radius"])==gen.RHO
    assert L<=Q(r["lebesgue_upper"])
    _,_,p0,p1 = gen.pq(gen.U,gen.B,gen.M1)
    assert all(a<=Q(b) for a,b in zip((p0,p1),r["contour_truncation_upper_P_and_Pprime"],strict=True))
    bounds = gen.analytic_norms(gen.U,gen.B,gen.M1,gen.LAMBDA)
    for v,n,rrem,key,cap,ng in zip(bounds,r["analytic_norm_upper"],r["analytic_remainder_upper"],
            ("generator_error_upper_eV","connection_error_upper"),
            (Q("5e-9"),Q("2e-6")),
            ("slab_generator_error_upper_eV","slab_connection_error_upper"),strict=True):
        rem = v*(gen.SPAN/gen.RHO)**(gen.DEGREE+1)
        assert v<=Q(n) and rem<=Q(rrem)
        err = L*Q(max(p[key] for p in points))+rem
        assert err<=Q(r[ng])<cap,ng
        print(ng,r[ng])
    # A noninterpolation-point comparison. It uses ordinary numerical
    # diagonalization and differences and is not part of the certificate.
    x=Q(9,20)
    s=float(dates[0]+x*(dates[1]-dates[0]))
    with threadpool_limits(limits=1):
        z,M = numeric_frame(s)
        ds = 2**-14
        def diff(h):
            a,_=numeric_frame(s+h)
            b,_=numeric_frame(s-h)
            return (a-b)/(2*h)
        d = (4*diff(ds/2)-diff(ds))/3
        c = z.conj().T@d
        h = M-1j*.0002/np.pi*c-float(gen.U)*np.eye(4)
    dh = float(np.linalg.norm(h-interp(points,x,"generator_center"),2))
    dc = float(np.linalg.norm(c-interp(points,x,"connection_center"),2))
    assert dh<r["slab_generator_error_upper_eV"] and dc<r["slab_connection_error_upper"]
    print("off-node floating-point spectral and difference checks",dh,dc)


if __name__=="__main__":
    main()
