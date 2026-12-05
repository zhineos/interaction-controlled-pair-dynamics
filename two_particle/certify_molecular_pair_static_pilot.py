"""Outward arithmetic for the registered static contact-resolvent pilot."""

import argparse
from dataclasses import dataclass
from decimal import Decimal
from fractions import Fraction as Q
from functools import lru_cache
import json
from math import factorial, isqrt
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits

from two_particle import check_molecular_pair_spectral_robustness as rob


ROOT = rob.run.ROOT
LOCK = Path(__file__).with_name("molecular_pair_static_certification_pilot_registration.sha256")
MODEL = ROOT/"manuscript/latex/frozen_model.json"
EXTRACT = ROOT/"reports/molecular_pair_spectral_robustness/sampled_64.npz"
N = 64
CONTACT = np.arange(0,16,5)
QGRID = np.indices((N,N)).reshape(2,-1).T
SCHEDULE = {0:(0,1,2,3),128:(0,1),256:(0,1)}


def down(x):
    return np.nextafter(x,-np.inf)


def up(x):
    return np.nextafter(x,np.inf)


@dataclass
class I:
    """An interval of real binary64 endpoint arrays; no BLAS in this type."""

    l: object
    u: object

    @classmethod
    def pt(cls,x):
        x = np.array(x,dtype=np.float64,copy=True)
        return cls(x,x.copy())

    @classmethod
    def rat(cls,a,b=None):
        if b is None:
            b = a
        l,h = float(a),float(b)
        if Q(l)>a:
            l = float(down(l))
        if Q(h)<b:
            h = float(up(h))
        assert Q(l)<=a<=b<=Q(h)
        return cls(l,h)

    def __add__(self,y):
        return I(down(self.l+y.l),up(self.u+y.u))

    def __neg__(self):
        return I(-self.u,-self.l)

    def __sub__(self,y):
        return self+-y

    def __mul__(self,y):
        xs = np.array(np.broadcast_arrays(self.l*y.l,self.l*y.u,self.u*y.l,self.u*y.u))
        return I(down(xs.min(axis=0)),up(xs.max(axis=0)))

    def __truediv__(self,y):
        assert np.all((y.l>0)|(y.u<0))
        return self*I(down(1/y.u),up(1/y.l))

    def __getitem__(self,i):
        return I(np.asarray(self.l)[i],np.asarray(self.u)[i])

    def reshape(self,*shape):
        return I(np.reshape(self.l,shape),np.reshape(self.u,shape))

    def transpose(self,*axes):
        return I(np.transpose(self.l,axes),np.transpose(self.u,axes))

    def sum0(self):
        """Explicit outward-rounded balanced reduction."""
        x = self
        while len(x.l)>1:
            n = 2*(len(x.l)//2)
            y = x[:n:2]+x[1:n:2]
            x = (I(np.concatenate((y.l,x.l[-1:])),np.concatenate((y.u,x.u[-1:])))
                 if n<len(x.l) else y)
        return x[0]

    def abs_hi(self):
        return np.maximum(abs(self.l),abs(self.u))

    def sq(self):
        lo = np.where((self.l<=0)&(self.u>=0),0.,np.minimum(abs(self.l),abs(self.u)))
        hi = self.abs_hi()
        return I(np.maximum(0,down(lo*lo)),up(hi*hi))

    def sqrt(self):
        return I(np.maximum(0,down(np.sqrt(np.maximum(0,self.l)))),up(np.sqrt(self.u)))


@dataclass
class C:
    r: I
    i: I

    @classmethod
    def pt(cls,x):
        return cls(I.pt(np.real(x)),I.pt(np.imag(x)))

    def __add__(self,y):
        return C(self.r+y.r,self.i+y.i)

    def __sub__(self,y):
        return C(self.r-y.r,self.i-y.i)

    def __mul__(self,y):
        return C(self.r*y.r-self.i*y.i,self.r*y.i+self.i*y.r)

    def scale(self,x):
        return C(self.r*x,self.i*x)

    def __getitem__(self,i):
        return C(self.r[i],self.i[i])

    def reshape(self,*s):
        return C(self.r.reshape(*s),self.i.reshape(*s))

    def conj(self):
        return C(self.r,-self.i)

    def adj(self):
        return C(self.r.transpose(1,0),(-self.i).transpose(1,0))

    def sum0(self):
        return C(self.r.sum0(),self.i.sum0())

    def center(self):
        return .5*(self.r.l+self.r.u)+.5j*(self.i.l+self.i.u)

    def abs2(self):
        return self.r.sq()+self.i.sq()

    def abs1_hi(self):
        return up(self.r.abs_hi()+self.i.abs_hi())

    def __matmul__(self,y):
        n = self.r.l.shape[-1]
        assert n==y.r.l.shape[-2]
        z = self[..., :,0,None]*y[...,None,0,:]
        for i in range(1,n):
            z = z+self[..., :,i,None]*y[...,None,i,:]
        return z


def atan_small(x,n):
    t = sum(((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n)),Q(0))
    rem = (-1)**n*x**(2*n+1)/(2*n+1)
    return min(t,t+rem),max(t,t+rem)


def pi_bounds():
    a,b = atan_small(Q(1,5),26)
    c,d = atan_small(Q(1,239),10)
    return 16*a-4*d,16*b-4*c


def sqrt_rat(x):
    scale = 10**28
    k = isqrt(x.numerator*scale**2//x.denominator)
    return Q(k,scale),Q(k+1,scale)


def interval_mul(a,b):
    values = [x*y for x in a for y in b]
    return min(values),max(values)


PI = pi_bounds()
NODE = (sqrt_rat(Q(1,3)-Q(5,2)/PI[0]**2)[0]/768,
        sqrt_rat(Q(1,3)-Q(5,2)/PI[1]**2)[1]/768)


@lru_cache(maxsize=256)
def phase(a,b):
    """Taylor at rational midpoint with Lagrange and argument allowances."""
    x = (a+b)/2
    assert abs(x)<=4
    even = sum(((-1)**j*x**(2*j)/factorial(2*j) for j in range(21)),Q(0))
    odd = sum(((-1)**j*x**(2*j+1)/factorial(2*j+1) for j in range(20)),Q(0))
    er = Q(4**41,factorial(41))+(b-a)/2
    ei = Q(4**40,factorial(40))+(b-a)/2
    return C(I.rat(even-er,even+er),I.rat(odd-ei,odd+ei))


def stack(cs):
    return C(I(np.array([a.r.l for a in cs]),np.array([a.r.u for a in cs])),
             I(np.array([a.i.l for a in cs]),np.array([a.i.u for a in cs])))


def fourier(hop,arm,node,j):
    # Work on the exact Gaussian quadrature node, not its saved binary value.
    signs = (-1 if node<2 else 1,-1 if node%2==0 else 1)
    s = Q(j,2048)
    p = stack([phase(*interval_mul(PI,(Q(2*i,N),Q(2*i,N))))
               for i in range(-N//2,N//2)])
    # Store ±q single-electron blocks together.
    h = C.pt(np.zeros((2,N*N,4,4)))
    for rec in hop:
        a,c = rec["R"]
        i,k = rec["i"],rec["j"]
        scale = signs[0]*a+signs[1]*c
        nlo,nhi = sorted(x*scale-s*c for x in NODE)
        base = phase(*interval_mul(PI,(nlo,nhi))).scale(I.rat(Q(rec["h_eV"][arm])))
        index = ((QGRID@[a,c]+N//2)%N)
        val = stack([base*p[index],base*p[(-index)%N]])
        prior = h[...,i,k]+val
        for target,source in ((h.r.l,prior.r.l),(h.r.u,prior.r.u),(h.i.l,prior.i.l),(h.i.u,prior.i.u)):
            target[...,i,k] = source
    eye = C.pt(np.eye(4))
    return (h[0,:, :,None,:,None]*eye[None,None,:,None,:]+
            h[1,:,None,:,None,:]*eye[None,:,None,:,None]).reshape(N*N,16,16)


def hermitian_count(c):
    # The floating diagonalizer proposes a basis only; no eigenvalue
    # calculated by it is used as an enclosure.
    m = c.center()
    v = C.pt(np.linalg.eigh((m+m.conj().T)/2)[1])
    g = (v.adj()@v-C.pt(np.eye(4))).abs1_hi()
    assert I.pt(g.T).sum0().u.max()<1,"Congruence may be singular."
    d = v.adj()@c@v
    rad = d.abs1_hi()
    np.fill_diagonal(rad,0.)
    r = I.pt(rad.T).sum0().u
    upper = up(np.diag(d.r.u)+r)
    lower = down(np.diag(d.r.l)-r)
    neg,pos = upper<0,lower>0
    if not np.all(neg|pos):
        raise ValueError("Inertia inconclusive: a Gershgorin interval meets zero.")
    return int(neg.sum()),float(np.min(np.where(neg,-upper,lower)))


def contact_count(t, energy, u, b):
    a = C.pt(np.eye(16)).scale(energy)-t
    src = C.pt(np.eye(16)[:,CONTACT])
    x = C.pt(np.linalg.solve(a.center(),np.broadcast_to(src.center(),(N*N,16,4))))
    r = (a@x-src).abs1_hi()
    # Every column has at most 16 entries, so its norm is at most
    # 4 max|r|. Resolvent norm ≤ 1/(E-2B) for all relative fibers.
    res = I.pt(4.)*I.pt(r.max())/(energy-I.rat(2*b))
    avg = x[:,CONTACT,:].sum0().scale(I.rat(Q(1,N*N)))
    err = I(-res.u,res.u)
    compressed = C(avg.r+err,avg.i+err)
    count, margin = hermitian_count(C.pt(np.eye(4))-compressed.scale(I.rat(u)))
    return {"count":count,"inertia_margin":margin,"max_solve_residual_abs1":float(r.max()),
            "entry_resolvent_error_bound":float(res.u)}


def launch_bound(t,z,center,probe,u,b):
    x = C.pt(z.reshape(N*N,16,1))
    r = (t-C.pt(np.eye(16)).scale(center))@x
    contact = x[:,CONTACT,:].sum0().scale(I.rat(u/(N*N)))
    # Insert the rank-four contact action on every relative fiber.
    for arr,cut in ((r.r.l,contact.r.l),(r.r.u,contact.r.u),
                    (r.i.l,contact.i.l),(r.i.u,contact.i.u)):
        op = down if arr is r.r.l or arr is r.i.l else up
        arr[:,CONTACT,:] = op(arr[:,CONTACT,:]+cut)
    norm = x.abs2().reshape(-1).sum0().sqrt()
    residual = r.abs2().reshape(-1).sum0().sqrt()
    gap = min((center-I.rat(2*b)).l,(probe-center).l)
    assert gap>0
    sin_angle = residual/norm/I.pt(gap)
    assert sin_angle.u<1
    return norm,{"state_norm_bounds":[float(norm.l),float(norm.u)],
                  "residual_upper_eV":float(residual.u),"excluded_spectrum_distance_lower_eV":float(gap),
                  "normalized_vector_phase_distance_upper":float((I.rat(2).sqrt()*sin_angle).u)}


def exact_model():
    doc = json.loads(MODEL.read_text(),parse_float=Decimal)
    h = doc["hoppings"]
    bvals = {}
    for arm in rob.ARMS:
        items = {(row["i"],row["j"],*row["R"]):Q(row["h_eV"][arm]) for row in h}
        assert len(items)==len(h)==24
        assert all(items[j,i,-a,-c]==v for (i,j,a,c),v in items.items())
        assert all(i!=j or (a,c)!=(0,0) for i,j,a,c in items)
        bvals[arm] = max(sum(abs(v) for (i,_,_,_),v in items.items() if i==orb) for orb in range(4))
        assert bvals[arm]<=Q("0.672047")
    u = Q(doc["U_eV"])
    assert u>2*max(bvals.values())
    return h,u,bvals


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    a = p.parse_args()
    assert not a.out.exists()
    rob.run.verify_manifest(ROOT,LOCK)
    rob.verify_upstream()
    h,u,b = exact_model()
    records,sources = rob.load()
    frames,norms,launch = {},{},{}
    with np.load(EXTRACT,allow_pickle=False) as estimates,threadpool_limits(limits=1):
        for j,nodes in SCHEDULE.items():
            for node in nodes:
                for arm in rob.ARMS:
                    v = float(estimates[arm+"_pole_eV"][j,node,0])
                    center = I.pt(v)
                    low,high = center-I.rat(Q("0.00000002")),center+I.rat(Q("0.00000002"))
                    probe = center+I.rat(Q("0.020"))
                    # Use exact dyadic test energies chosen outward from
                    # the registered decimal offsets.
                    points = [I.pt(low.l),I.pt(high.u),I.pt(probe.l)]
                    t = fourier(h,arm,node,j)
                    values = [contact_count(t,x,u,b[arm]) for x in points]
                    if [x["count"] for x in values]!=[4,3,3]:
                        raise ValueError(f"Unexpected counts at {arm}, {j}, {node}: {values}")
                    key = f"{arm}/{j}/{node}"
                    frames[key] = {"test_energies_eV":[float(x.l) for x in points],
                                   "levels_above_tests":values}
                    if j==0:
                        norms[arm,node],launch[arm,node] = launch_bound(t,records[arm]["initial"][node],
                                                                        center,points[-1],u,b[arm])
                        frames[key]["launch"] = launch[arm,node]
                    print(key,"counts",[x["count"] for x in values],flush=True)
    inf = []
    for node in SCHEDULE[0]:
        x,y = (C.pt(records[arm]["initial"][node].ravel()) for arm in rob.ARMS)
        dot = (x.conj()*y).sum0().abs2().sqrt()/(norms["nominal",node]*norms["raw",node])
        err = I.pt(launch["nominal",node]["normalized_vector_phase_distance_upper"])+I.pt(
                   launch["raw",node]["normalized_vector_phase_distance_upper"])
        corr = max(0.,float((dot-err).l))
        delta = I.pt(1.)-I.pt(corr).sq()
        inf.append(float(delta.u))
    weighted = (I.pt(np.array(inf)).sum0()*I.rat(Q(1,4))).u
    assert weighted<I.rat(Q("0.00006")).l
    out = {"scope":"Registered static pilot only; no native leakage or full pole contrast certification.",
           "grid":[N,N],"frames":frames,"source_preparations":sources,
           "row_sum_eV_exact":{a:str(d) for a,d in b.items()},
           "free_to_four_poles_gap_eV_exact":str(u-2*max(b.values())),
           "infidelity_upper_per_node":inf,"weighted_infidelity_upper":float(weighted),
           "identity_for_counts":"negative eigenvalues of I-U J* (E-T)^-1 J count eigenvalues of H greater than E"}
    with a.out.open("x") as f:
        json.dump(out,f,indent=2,allow_nan=False)
        f.write("\n")
    print("Outward-rounded weighted infidelity upper:",weighted,flush=True)


if __name__=="__main__":
    main()
