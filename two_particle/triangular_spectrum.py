"""Signed triangular hopping, rank-one pair spectrum and independent checks."""

from itertools import product

import numpy as np
from scipy.integrate import cumulative_simpson, solve_ivp
from scipy.linalg import eigh

from two_particle.square_dynamics import K
from two_particle.square_spectrum import bound, require


BONDS = np.array([(1, 0), (0, 1), (1, 1)])
ETAS = (-1., -.5, 0., .5, 1.)
FIELD_ETAS = (-1., 0., .5, 1.)


def hopping(eta, normalize=True):
    a = abs(eta)
    lo = -4-2*a
    hi = 4-2*a if a <= .5 else 1/a+2*a
    if eta < 0:
        lo, hi = -hi, -lo
    raw_width = hi-lo
    scale = 8/raw_width if normalize else 1.
    t = scale*np.array([1.,1.,eta])
    return t, {"unscaled_bandwidth": raw_width, "bandwidth": raw_width*scale,
               "one_electron_min_max": [lo*scale, hi*scale], "scale": scale, "hopping": t.tolist(),
               "signed_loop_product": float(-np.prod(t))}


def single(k, t):
    return -2*(np.cos(k@BONDS.T)@t)


def cosine_grid(shape):
    k = [2*np.pi*np.arange(n)/n for n in shape]
    x, y = np.meshgrid(*k, indexing="ij")
    return np.array([np.cos(x), np.cos(y), np.cos(x+y)]).reshape(3,-1)


def amplitudes(k, t):
    return -4*t*np.cos(k@BONDS.T/2)


def roots(coeff, cosines, u):
    eps = coeff@cosines
    second = (coeff**2).sum(axis=1)/2
    e = u+second/u
    for _ in range(8):
        d = 1/(e[:,None]-eps)
        e += (d.mean(axis=1)-1/u)/np.mean(d*d, axis=1)
    inv = 1/(e[:,None]-eps)
    require(np.max(abs(u*inv.mean(axis=1)-1)) < 2e-13 and np.all(e > eps.max(axis=1)), "Incorrect bound root.")
    phi = inv/np.linalg.norm(inv, axis=1, keepdims=True)
    return e, phi, eps


def moment_path(k, t, u):
    c = np.cos(k@BONDS.T/2)
    d = t*c
    return u+8*np.sum(d*d, axis=-1)/u, -96*np.prod(d, axis=-1)/u**2


def path_data(k, t, u, n, spatial=True):
    cos = cosine_grid((n,n))
    x = np.fft.fftfreq(n)*n
    distance = np.hypot(x[:,None], x).ravel()
    data = []
    for start in range(0,len(k),16):
        e, v, eps = roots(amplitudes(k[start:start+16], t), cos, u)
        res = np.linalg.norm((eps-e[:,None])*v + u*v.mean(axis=1, keepdims=True), axis=1)
        z = abs(v.sum(axis=1)/n)**2
        a = np.fft.ifft2(v.reshape(-1,n,n), axes=(-2,-1), norm="ortho")
        r = abs(a.reshape(-1,n*n))**2@distance if spatial else 0*z
        data.append(np.column_stack((e, eps.max(axis=1), eps.min(axis=1), z, r, res)))
    return np.concatenate(data)


def real_space(shape, t, periodic):
    """Direct first-quantized basis, one orbital for each of the two spins."""
    cells = np.array(list(product(*(range(n) for n in shape))))
    n = len(cells)
    ix = {tuple(x):i for i,x in enumerate(cells)}
    hops = []
    for delta, strength in zip(np.vstack((BONDS,-BONDS)), np.tile(t,2), strict=True):
        h = np.zeros((n,n))
        for i,x in enumerate(cells):
            y = x+delta
            if periodic or np.all((0 <= y) & (y < shape)):
                h[ix[tuple(y%shape)],i] -= strength
        hops.append(np.kron(h,np.eye(n))+np.kron(np.eye(n),h))
    return cells, ix, np.array(hops), np.eye(n).ravel()


def finite_check():
    dims = (4,3)
    u = 16.
    ens, zs, ws, ex, inv = 0.,0.,0.,0.,0.
    for eta in (-1.,0.,1.):
        t,_ = hopping(eta)
        cells, ix, hoppings, contact = real_space(dims,t,True)
        H = hoppings.sum(axis=0)+u*np.diag(contact)
        n = len(cells)
        q = 2*np.pi*cells/dims
        for k in q[[0,1,3,6,8]]:
            lift = np.zeros((n*n,n),complex)
            for i,r in enumerate(cells):
                for j,y in enumerate(cells):
                    lift[i*n+j,ix[tuple((y-r)%dims)]] = np.exp(1j*r@k)/np.sqrt(n)
            h = lift.conj().T@H@lift
            e,v = eigh(h)
            eps = single(q,t)+single(k-q,t)
            predicted = np.linalg.eigvalsh(np.diag(eps)+u/n)
            ep,p = bound(eps,u)
            ens = max(ens,np.max(abs(e-predicted)),abs(e[-1]-ep))
            zs = max(zs,abs(abs(v[0,-1])**2-abs(p.sum())**2/n))
            ws = max(ws,abs(np.sum(abs(v[0,:])**2)-1))
            vec = (lift@v[:,-1]).reshape(n,n)
            ex = max(ex,np.linalg.norm(vec-vec.T))
            inv = max(inv,np.linalg.norm(H@lift-lift@h))
    require(max(ens,zs,inv,ex)<1e-10 and ws<1e-12,"Independent triangular finite check failed.")
    return {"energy_error": ens, "residue_error": zs, "completeness_error": ws,
            "exchange_error": ex, "momentum_invariance_error": inv}


def open_check():
    out = {}
    u = 5.
    times = np.linspace(0.,1.4,401)
    directions = np.vstack((BONDS,-BONDS))
    for eta in (-1.,1.):
        for vecf in ((.60,0.),(.60,.60)):
            f = np.array(vecf)
            t,_ = hopping(eta)
            cells,_,hops,double = real_space((4,3), t, False)
            coords = (cells[:,None,:]+cells[None,:,:]).reshape(-1,2)
            phase = coords@f
            h = np.diag(phase+u*double)+hops.sum(axis=0)
            e,w = eigh(h)
            n=len(cells)
            rng=np.random.default_rng(2807)
            p=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
            psi=(p+p.T).ravel()
            psi/=np.linalg.norm(psi)
            exact=(np.exp(-1j*times[:,None]*e)*(w.T@psi))@w.T

            def action(s,v,ax=None):
                a=np.exp(1j*s*(directions@f))
                if ax is not None:
                    a *= -.5j*directions[:,ax]
                res=np.sum(a[:,None]*(hops@v), axis=0)
                return res if ax is not None else res+u*double*v

            sol=solve_ivp(lambda s,v:-1j*action(s,v),(0,times[-1]),psi,t_eval=times,
                          method="DOP853",atol=3e-14,rtol=3e-13)
            require(sol.success,"Triangular open gauge integrator failed.")
            a=sol.y.T
            err=float(np.max(np.linalg.norm(a-np.exp(1j*times[:,None]*phase)*exact,axis=1)))
            velocity=np.array([[np.vdot(v,action(s,v,ax)).real for ax in (0,1)]
                               for s,v in zip(times,a,strict=True)])
            com=abs(exact)**2@(coords/2)
            disp=float(np.max(abs(cumulative_simpson(velocity,x=times,axis=0,initial=0)-com+com[0])))
            require(err<2e-10 and disp<1e-7,"Triangular open gauge or current check failed.")
            out[f"{eta:g}:{'diagonal' if f[1] else 'axial'}"]={"state_error":err,"displacement_error_a":disp}
    return out


def scan():
    g,x,m = map(np.asarray,((0.,0.),(np.pi,0.),(np.pi,np.pi)))
    k = np.concatenate([np.linspace(a,b,25,endpoint=i==2)
                        for i,(a,b) in enumerate(((g,x),(x,m),(m,g)))])
    ticks = 2*np.pi*np.arange(48)/48
    zone = np.array(list(product(ticks,repeat=2)))
    root64 = cosine_grid((64,64))
    summary, traces, strong = {}, {"K":k}, {}
    for eta in ETAS:
        t, info = hopping(eta)
        a,b = (path_data(k,t,16.,n) for n in (96,192))
        error = np.max(abs(a-b),axis=0)
        require(max(error[[0,3]])<1e-8 and np.max(b[:,5])<1e-9,"Triangular path mesh check failed.")
        bz = np.concatenate([roots(amplitudes(zone[j:j+24],t),root64,16.)[0]
                             for j in range(0,len(zone),24)])
        phase = 2*np.pi*np.arange(192)/192
        field_gaps={}
        for label,axis in (("axial",np.array([1,0])),("diagonal",np.array([1,1]))):
            p=(np.repeat(K,2).reshape(-1,2)[:,None,:]-2*phase[None,:,None]*axis).reshape(-1,2)
            pp=path_data(p,t,16.,96,spatial=False)
            field_gaps[label]=float(np.min(pp[:,0]-pp[:,1]))
        bound_gap = 16.-2*info["one_electron_min_max"][1]
        require(bound_gap>0 and min(field_gaps.values())>0,"Band not isolated along the registered drives.")
        raw = None
        if abs(eta)==1:
            raw_t,_=hopping(eta,False)
            raw_e=np.concatenate([roots(amplitudes(zone[j:j+24],raw_t),root64,16.)[0]
                                  for j in range(0,len(zone),24)])
            raw={"unscaled_U_over_W":16/info["unscaled_bandwidth"], "pair_width":float(np.ptp(raw_e))}
        a2, odd = moment_path(k,t,1.)
        eps=amplitudes(k,t)@cosine_grid((96,96))
        mm = max(np.max(abs(np.mean(eps**2,axis=1)-(a2-1))),
                 np.max(abs(np.mean(eps**3,axis=1)-odd)))
        require(mm<1e-9,"Triangular analytical moments disagree with quadrature.")
        z={}
        for u in (40.,80.):
            s=path_data(k,t,u,96,spatial=False)[:,0]
            second, third = moment_path(k,t,u)
            strong[(eta,u)] = s
            z[str(int(u))]={"second_order_max_error":float(np.max(abs(s-second))),
                           "through_third_order_max_error":float(np.max(abs(s-second-third)))}
        require(z["80"]["second_order_max_error"]<z["40"]["second_order_max_error"],"Second-order convergence failed.")
        summary[f"{eta:g}"]={**info,"uniform_gap_lower_bound":bound_gap,"field_path_min_gaps":field_gaps,
                             "sampled_pair_energy_min_max":[float(bz.min()),float(bz.max())],
                             "sampled_pair_width":float(np.ptp(bz)),"gamma_contact_weight":float(b[0,3]),
                             "path_max_mean_separation_a":float(b[:,4].max()),"mesh_error_energy":float(error[0]),
                             "mesh_error_contact":float(error[3]),"path_residual":float(np.max(b[:,5])),
                             "moment_max_error":float(mm),"strong_coupling":z,"raw_comparison":raw}
        traces[f"eta{eta:g}"]=b
    odd_checks={}
    for eta in (.5,1.):
        t,_=hopping(eta)
        odd_checks[f"{eta:g}"]={}
        for u in (40.,80.):
            actual=(strong[(eta,u)]-strong[(-eta,u)])/2
            predicted=moment_path(k,t,u)[1]
            err=float(np.max(abs(actual-predicted))/np.max(abs(predicted)))
            require(err<.05,"Sign-odd strong-coupling check failed.")
            odd_checks[f"{eta:g}"][str(int(u))]={"relative_error":err,"gamma_half_difference":float(actual[0]),
                                               "gamma_prediction":float(predicted[0])}
    return {"by_eta":summary,"strong_sign_odd":odd_checks}, traces
