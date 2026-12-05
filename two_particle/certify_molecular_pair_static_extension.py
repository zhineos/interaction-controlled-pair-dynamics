"""Full sampled pole and 40-frame group-coupling validation, without propagation."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from decimal import Decimal
from fractions import Fraction as Q
import json
from pathlib import Path

import numpy as np
from threadpoolctl import threadpool_limits

from two_particle import certify_molecular_pair_static_pilot as iv
from two_particle import check_molecular_pair_adiabatic_route as ad
from two_particle import check_molecular_pair_spectral_robustness as rob
from two_particle.run_molecular_pair_spectrum import guesses


ROOT = rob.run.ROOT
LOCK = Path(__file__).with_name("molecular_pair_static_certification_extension_registration.sha256")
PILOT = ROOT/"reports/molecular_pair_spectral_robustness/static_interval_pilot.json"
SCORE = range(257)
COUPLE = (0,64,128,192,256)
N = iv.N
I, C = iv.I, iv.C


def assemble(hop,arm,node,j,tau_c=None):
    """Enclose exact h for each leg, and optionally the physical arc derivative."""
    signs = (-1 if node<2 else 1,-1 if node%2==0 else 1)
    s = Q(j,2048)
    phases = iv.stack([iv.phase(*iv.interval_mul(iv.PI,(Q(2*i,N),Q(2*i,N))))
                       for i in range(-N//2,N//2)])
    h = C.pt(np.zeros((2,N*N,4,4)))
    deriv = C.pt(np.zeros((2,N*N,4,4))) if tau_c is not None else None

    def insert(f,i,k,y):
        x = f[...,i,k]+y
        for a,b in ((f.r.l,x.r.l),(f.r.u,x.r.u),(f.i.l,x.i.l),(f.i.u,x.i.u)):
            a[...,i,k] = b

    for rec in hop:
        a,c = rec["R"]
        i,k = rec["i"],rec["j"]
        scale = signs[0]*a+signs[1]*c
        nlo,nhi = sorted(x*scale-s*c for x in iv.NODE)
        base = iv.phase(*iv.interval_mul(iv.PI,(nlo,nhi))).scale(I.rat(Q(rec["h_eV"][arm])))
        index = ((iv.QGRID@[a,c]+N//2)%N)
        val = iv.stack([base*phases[index],base*phases[(-index)%N]])
        insert(h,i,k,val)
        if deriv is not None:
            rate = -(c+tau_c[k]-tau_c[i])
            phase_deriv = I.rat(*iv.interval_mul(iv.PI,(rate,rate)))
            insert(deriv,i,k,C(-val.i,val.r).scale(phase_deriv))
    return h,deriv


def row_bound(a):
    # Operation norm for a Hermitian matrix.
    v = a.abs1_hi()
    return float(I.pt(np.moveaxis(v,-1,0)).sum0().u.max())


def frob(a):
    return a.abs2().reshape(-1).sum0().sqrt()


def prepare_contact(h,b):
    z = h.center()
    e,v = np.linalg.eigh((z+z.conj().swapaxes(-1,-2))/2)
    W = C.pt(v)
    Wadj = C(W.r.transpose(0,1,3,2),-W.i.transpose(0,1,3,2))
    g = row_bound(Wadj@W-C.pt(np.eye(4)))
    assert 0<=g<1e-6
    r = h@W-W.scale(I.pt(e[...,None,:]))
    # A 4x4 residual has Frobenius norm no more than 4 max |entry|.
    rhi = I.pt(4)*I.pt(float(r.abs1_hi().max()))
    espec = I.pt(float(abs(e).max()))
    local = rhi+I.pt(g)*(I.rat(b)+espec)
    # Let W=U sqrt(W*W). Then ||W-U||≤g, and for the two-leg
    # tensor candidate the deviation from U+⊗U- is ≤2g+g².
    pair_basis_err = I.pt(g)*(I.pt(2)+I.pt(g))
    X = (W[0,:,:,:,None]*W[1,:,:,None,:]).reshape(N*N,4,16)
    levels = (I.pt(e[0,:,:,None])+I.pt(e[1,:,None,:])).reshape(N*N,16)
    weights = (X[:,:,None,:]*X[:,None,:,:].conj()).reshape(N*N,4,4,16)
    return levels,weights,2*local.u,2*espec.u,pair_basis_err


def fast_count(data,energy,u,b):
    levels,weights,pair_delta,spectral_norm,basis_err = data
    g_exact = energy-I.rat(2*b)
    g_approx = energy-I.pt(spectral_norm)
    assert g_exact.l>0 and g_approx.l>0
    inv = I.pt(1)/(energy-levels)
    vals = weights.scale(inv[:,None,None,:])
    # Average over all relative momenta; sum over products of the
    # four eigenvectors on each leg (sixteen terms per q).
    vals = C(vals.r.transpose(0,3,1,2),vals.i.transpose(0,3,1,2)).reshape(N*N*16,4,4)
    compressed = vals.sum0().scale(I.rat(Q(1,N*N)))
    err = I.pt(pair_delta)/(g_exact*g_approx)
    err = err+basis_err*(I.pt(2)+basis_err)/g_approx
    box = I(-err.u,err.u)
    contact = C.pt(np.eye(4))-C(compressed.r+box,compressed.i+box).scale(I.rat(u))
    n,margin = iv.hermitian_count(contact)
    return {"count":n,"inertia_margin":margin,"contact_pre_U_error_upper":float(err.u)}


def init_poles():
    global HOP,U,B,EST,PILOT_CHECK,THREADS
    THREADS = threadpool_limits(limits=1)
    HOP,U,B = iv.exact_model()
    with np.load(iv.EXTRACT,allow_pickle=False) as z:
        EST = {arm:z[arm+"_pole_eV"][:,:,0] for arm in rob.ARMS}
    PILOT_CHECK = json.loads(PILOT.read_text())["frames"]


def pole_case(j):
    records = {}
    for arm in rob.ARMS:
        for node in range(4):
            key = f"{arm}/{j}/{node}"
            center = I.pt(EST[arm][j,node])
            lo,hi = center-I.rat(Q("2e-8")),center+I.rat(Q("2e-8"))
            p = center+I.rat(Q(".020"))
            points = [I.pt(lo.l),I.pt(hi.u),I.pt(p.l)]
            if key in PILOT_CHECK:
                assert [x.l for x in points]==PILOT_CHECK[key]["test_energies_eV"]
            data = prepare_contact(assemble(HOP,arm,node,j)[0],B[arm])
            counts = [fast_count(data,x,U,B[arm]) for x in points]
            if [x["count"] for x in counts]!=[4,3,3]:
                raise ValueError(f"Inconclusive {key}: {counts}")
            records[key] = {"test_energies_eV":[float(x.l) for x in points],"levels_above_tests":counts}
    return records


def save(path,obj):
    with path.open("x") as f:
        json.dump(obj,f,indent=2,allow_nan=False)
        f.write("\n")


def run_poles(path,workers):
    if path.exists():
        raise FileExistsError(path)
    frames = {}
    with ProcessPoolExecutor(max_workers=workers,initializer=init_poles) as pool:
        for j,row in enumerate(pool.map(pole_case,SCORE,chunksize=2)):
            frames.update(row)
            if j%32==0:
                print("Certified pole frames",len(frames),flush=True)
    x = {"scope":"All 2056 static frames, no dynamics.","frames":frames,"arms":{}}
    axes = json.loads(iv.MODEL.read_text(),parse_float=Decimal)["axes_A"]
    factor = I.rat(500*Q(axes["c"]))
    pp = {}
    for arm in rob.ARMS:
        intervals = np.array([[frames[f"{arm}/{j}/{n}"]["test_energies_eV"][:2]
                               for j in SCORE] for n in range(4)])
        avg = I(intervals[:,:,0],intervals[:,:,1]).sum0()*I.rat(Q(1,4))
        r = I(max(0.,float(iv.down(avg.l.max()-avg.u.min()))),
              float(iv.up(avg.u.max()-avg.l.min())))
        pp[arm] = factor*r
        x["arms"][arm] = {"sampled_pole_excursion_bounds_meV_A":[float(pp[arm].l),float(pp[arm].u)],
                          "projector_isolation_lower_eV":min(float(iv.down(
                              f["test_energies_eV"][2]-f["test_energies_eV"][1]))
                              for name,f in frames.items() if name.startswith(arm+"/"))}
    contrast = pp["raw"]-pp["nominal"]
    x["pole_contrast_bounds_meV_A"] = [float(contrast.l),float(contrast.u)]
    x["passes_unchanged_pole_target"] = bool(contrast.u<=I.rat(Q("-2.08")).l)
    save(path,x)
    print(x["pole_contrast_bounds_meV_A"],x["passes_unchanged_pole_target"],flush=True)


def adj3(x):
    return C(x.r.transpose(0,2,1),(-x.i).transpose(0,2,1))


def partner_action(blocks,x):
    z = x.reshape(N*N,4,4,4)  # q, site 1, site 2, vector
    a = (blocks[0,:,None,:,:] @ C(z.r.transpose(0,3,1,2),z.i.transpose(0,3,1,2)))
    w = C(z.r.transpose(0,3,1,2),z.i.transpose(0,3,1,2))
    leg = C(blocks[1].r.transpose(0,2,1),blocks[1].i.transpose(0,2,1))
    a = a+w@leg[:,None,:,:]
    return C(a.r.transpose(0,2,3,1),a.i.transpose(0,2,3,1)).reshape(N*N,16,4)


def coupling_sample(hop,arm,node,j,z,e,tc,u,b,m1):
    h,hp = assemble(hop,arm,node,j,tc)
    X = C.pt(z.reshape(N*N,16,4))
    Hx = partner_action(h,X)
    contact = X[:,iv.CONTACT,:].sum0().scale(I.rat(u/(N*N)))
    for arr,add,rounder in ((Hx.r.l,contact.r.l,iv.down),(Hx.r.u,contact.r.u,iv.up),
                            (Hx.i.l,contact.i.l,iv.down),(Hx.i.u,contact.i.u,iv.up)):
        arr[:,iv.CONTACT,:] = rounder(arr[:,iv.CONTACT,:]+add)
    res = frob(Hx-X.scale(I.pt(e)))
    G = (adj3(X)@X).sum0()
    g = row_bound(G-C.pt(np.eye(4)))
    assert 0<=g<1e-6
    min_singular = (I.pt(1)-I.pt(g)).sqrt()
    dist = I.pt(float(min(e)))-I.rat(2*b)
    assert dist.l>0
    proj = res/(dist*min_singular)
    Y = partner_action(hp,X)
    perpendicular = Y-X@(adj3(X)@Y).sum0()
    coupling = frob(perpendicular)/min_singular+I.rat(m1)*(I.pt(g)+I.pt(2)*proj)
    return {"residual_frobenius_upper_eV":float(res.u),"gram_row_defect_upper":g,
            "group_projector_error_upper":float(proj.u),"coupling_upper_eV":float(coupling.u)}


def run_coupling(path):
    if path.exists():
        raise FileExistsError(path)
    hop,u,b = iv.exact_model()
    doc = json.loads(iv.MODEL.read_text(),parse_float=Decimal)
    tc = [Q(p[1]) for p in doc["tau_fractional_ac"]]
    model,w,_,_,_,_ = rob.run.context()
    k,_ = rob.run.quad_rule(2)
    output = {"scope":"40 static group-coupling samples, analytical outside-group leakage only.","arms":{}}
    with threadpool_limits(limits=1):
        for arm in rob.ARMS:
            def moment(n):
                return max(sum(abs(Q(r["h_eV"][arm]))*abs(r["R"][1]+tc[r["j"]]-tc[i])**n
                               for r in hop if r["i"]==i) for i in range(4))
            gamma = u-2*b[arm]
            m1,m2 = (2*iv.PI[1]**n*moment(n) for n in (1,2))
            bands = rob.PacketBands(model[arm],N)
            data = {}
            for j in COUPLE:
                pts = k-j/2048*rob.pilot.D
                for node,point in enumerate(pts):
                    raw = rob.Kernel(bands,point,w).solve(float(u),guesses(model[arm],point[None],float(u))[0],real=True)
                    assert raw["resolved"].all()
                    z = np.fft.fft2(raw["state"],axes=(0,1),norm="ortho")
                    data[f"{j}/{node}"] = coupling_sample(hop,arm,node,j,z,raw["E_residue"],tc,u,b[arm],m1)
                print("Enclosed group couplings",arm,j,flush=True)
            sampled = Q(max(x["coupling_upper_eV"] for x in data.values()))
            pad = (m2+2*m1**2/gamma)/64
            D = sampled+pad
            bound = ad.leakage_bound(m1,m2,gamma,D)
            output["arms"][arm] = {"samples":data,"sampled_coupling_upper_eV":float(sampled),
                "analytical_pad_upper_eV":float(I.rat(pad).u),"D_upper_eV":float(I.rat(D).u),
                "native_below_group_leakage_upper":float(I.rat(bound).u),
                "passes_both_unchanged_targets":bool(D<=Q("1.38") and bound<Q("1e-7"))}
    save(path,output)
    print({arm:{k:v for k,v in d.items() if k!="samples"} for arm,d in output["arms"].items()},flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage",choices=("poles","coupling"))
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--workers",type=int,default=4,choices=range(1,7))
    a = p.parse_args()
    rob.run.verify_manifest(ROOT,LOCK)
    rob.verify_upstream()
    if a.stage=="poles":
        run_poles(a.out,a.workers)
    else:
        run_coupling(a.out)


if __name__=="__main__":
    main()
