"""Axial and diagonal two-electron Peierls evolution on the triangular lattice."""

from math import lcm

import numpy as np
from scipy.integrate import cumulative_simpson

from two_particle.square_dynamics import CYCLES, FIELDS, K, LABELS, S4, SAMPLES, U, W, fourier_stats
from two_particle.square_spectrum import require
from two_particle.triangular_spectrum import BONDS, FIELD_ETAS, cosine_grid, hopping, roots


def amplitude(time, current, field, harm):
    y = current[:-1]-np.mean(current[:-1])
    w = np.sin(np.pi*np.arange(len(y))/len(y))**2
    return float(2*abs((y*w)@np.exp(-1j*harm*field*time[:-1]))/w.sum())


def single_controls():
    """Exact one-electron velocity-gauge dynamics for fixed canonical momentum."""
    out = {}
    for eta in FIELD_ETAS:
        t,_ = hopping(eta)
        out[f"{eta:g}"] = {}
        for field in FIELDS:
            clock = np.linspace(0,2*np.pi/field*CYCLES,SAMPLES*CYCLES+1)
            f={}
            for key,axis in (("axial",(1.,0.)),("diagonal",(1.,1.))):
                rates = BONDS@axis*field
                phase = BONDS@np.array([np.pi/6,np.pi/6])
                integrals = np.column_stack([
                    (np.sin(p)-np.sin(p-r*clock))/r if r != 0 else np.cos(p)*clock
                    for p,r in zip(phase,rates,strict=True)])
                psi=np.exp(2j*integrals@t)
                j = -2*(np.sin(phase[None,:]-clock[:,None]*rates)@(t*BONDS[:,0]))*abs(psi)**2
                targets = [2*t[0],2*abs(t[2])] if key=="diagonal" else [
                    2*abs(t[0]*np.exp(1j*phase[0])+t[2]*np.exp(1j*phase[2])),0.]
                a1,a2 = (amplitude(clock,j,field,k) for k in (1,2))
                err = max(abs(np.array([a1,a2])-targets))
                require(err<1e-10,"One-electron harmonics failed analytical bond check.")
                f[key]={"A1":a1,"A2":a2,"A2_over_A1":a2/a1,"analytical_amplitude_max_error":float(err)}
            out[f"{eta:g}"][f"{field:.2f}"]=f
    return out


class Kinetic:
    def __init__(self, shape, t, field, diagonal):
        self.t = t
        self.shape = shape
        self.full_cos = cosine_grid(shape)
        kk = np.repeat(K,2).reshape(-1,2)
        self.angles = kk@BONDS.T/2
        self.rates = BONDS@np.array([field,field if diagonal else 0.])
        z = lcm(*shape)
        self.index = (np.arange(shape[0])[:,None]*(z//shape[0])+np.arange(shape[1])*(z//shape[1])) % z
        self.lines = [np.cos(2*np.pi*np.arange(n)/n) for n in (*shape,z)]

    def instantaneous(self, time):
        return self.angles-time[...,None,None]*self.rates

    def phase_coeffs(self, start, end):
        alpha = self.instantaneous(start)
        beta = self.instantaneous(end)
        out = np.empty_like(alpha)
        for j,r in enumerate(self.rates):
            if r != 0:
                out[...,j] = (np.sin(alpha[...,j])-np.sin(beta[...,j]))/r
            else:
                out[...,j]=np.cos(self.angles[:,j])*(end-start)[...,None]
        return 4*self.t*out

    def multipliers(self, coeff):
        return [np.exp(1j*coeff[...,j,None]*line) for j,line in enumerate(self.lines)]

    def phases(self, mult):
        factors = mult[0][:,:,None]*mult[1][:,None,:]
        if self.t[2]:
            factors *= mult[2][:,self.index]
        return factors

    def modes(self, time):
        coeff = (-4*self.t*np.cos(self.instantaneous(time))).reshape(-1,3)
        modes=[]
        for i in range(0,len(coeff),12):
            _,v,_=roots(coeff[i:i+12],self.full_cos,U)
            modes.append(v)
        return np.concatenate(modes).reshape(len(time),len(K),*self.shape)


def initial(states, shape, diagonal):
    x,y = (np.fft.fftfreq(n)*n for n in shape)
    heads = (9.,-9.) if diagonal else (0.,36.)
    widths = (2.5,2.5) if diagonal else (4.,12.)
    g = sum(np.exp(-.5*(((x[:,None]-sign*heads[0])/widths[0])**2+
                       ((y-sign*heads[1])/widths[1])**2)) for sign in (-1,1))
    g/=np.linalg.norm(g)
    plane = np.fft.fft2(g,norm="ortho")
    sep = plane - states*np.sum(states*plane,axis=(-2,-1),keepdims=True)
    sep/=np.linalg.norm(sep,axis=(-2,-1),keepdims=True)
    neg_a,neg_c=((-np.arange(n))%n for n in shape)
    require(np.max(abs(sep-sep[:,neg_a[:,None],neg_c]))<1e-12,"Spatial singlet is not exchange symmetric.")
    return sep


def propagate(eta, field, shape, sub, diagonal=False):
    t,_=hopping(eta)
    for n in shape:
        require(np.max(abs(n*K/(4*np.pi)-np.rint(n*K/(4*np.pi))))<1e-12,"Incompatible relative grid.")
    kin=Kinetic(shape,t,field,diagonal)
    time = np.linspace(0,2*np.pi/field*CYCLES,SAMPLES*CYCLES+1)
    dt = time[1]/sub
    modes=kin.modes(time[:SAMPLES])
    pair=modes[0]
    sep=initial(pair,shape,diagonal)
    psi=np.array([pair,sep])
    r = [np.fft.fftfreq(n)*n for n in shape]
    dx,dy = r[0][:,None],r[1]
    distance=np.hypot(dx,dy)
    seam=(abs(dx)>=shape[0]/2-2)|(abs(dy)>=shape[1]/2-2)
    dts = dt*S4
    kicks=np.r_[0.,np.cumsum(dts)[:-1]]+dts/2
    cuts=np.r_[0.,kicks,dt]
    salt=np.exp(-1j*U*dts)-1
    starts=time[:SAMPLES,None,None]+dt*np.arange(sub)[None,:,None]
    mult=kin.multipliers(kin.phase_coeffs(starts+cuts[:-1],starts+cuts[1:]))
    free_mult=kin.multipliers(kin.phase_coeffs(np.zeros_like(time),time))
    sampled=np.empty((len(time),3,7))
    for i,when in enumerate(time):
        inst=modes[i%SAMPLES]
        frees=sep*kin.phases([p[i] for p in free_mult])
        states=np.concatenate((psi,frees[None]),axis=0)
        p=abs(states)**2
        pdf=abs(np.fft.ifft2(states,axes=(-2,-1),norm="ortho"))**2
        norms=p.sum(axis=(-2,-1))@W
        survival=abs(np.sum(inst*states,axis=(-2,-1)))**2@W
        cosine=p.reshape(3,len(K),-1)@kin.full_cos.T
        vel=(2*np.sin(kin.instantaneous(np.asarray(when)))*t*cosine)@BONDS
        vel=np.einsum("pka,k->pa",vel,W)
        sampled[i]=np.column_stack((norms,survival,pdf[:,:,0,0]@W,
                                     (pdf*distance).sum(axis=(-2,-1))@W,
                                     pdf[:,:,seam].sum(axis=-1)@W,vel))
        if i+1==len(time):
            continue
        j=i%SAMPLES
        for s in range(sub):
            for k in range(4):
                psi *= kin.phases([a[j,s,k] for a in mult])
                if k<3:
                    psi += salt[k]*psi.mean(axis=(-2,-1),keepdims=True)
    report, traces={}, {}
    for idx,label in enumerate(LABELS):
        d=sampled[:,idx]
        v=d[:,5:]
        current=-2*v
        move=cumulative_simpson(v,x=time,axis=0,initial=0)
        spectral, freq, spec=fourier_stats(time,current[:,0],field)
        spectral["A4"]=amplitude(time,current[:,0],field,4)
        err=float(np.max(abs(d[:,0]-1)))
        seammax=float(d[:,4].max())
        pmin,pmax=map(float,(d[:,1].min(),d[:,1].max()))
        gates={"norm":err<3e-10,"relative_seam":seammax<2e-5}
        if not diagonal:
            gates["frequency"]=abs(spectral["peak_omega_over_omegaB"]-(2. if label=="bound" else 1.))<.01
            gates["harmonic"]=(spectral["A2"]>5*spectral["A1"] if label=="bound" else spectral["A2"]<.05*spectral["A1"])
        if label=="bound":
            gates["survival"]=pmin>.97
        if label=="separated":
            gates["initial_orthogonality"]=bool(d[0,1]<1e-10)
            gates["survival"]=pmax<.02
        report[label]={**spectral,"norm_error":err,"max_seam_weight":seammax,"gates":gates,
                       "bound_weight_min_max":[pmin,pmax] if label!="free" else None,
                       "contact_min_max":[float(d[:,2].min()),float(d[:,2].max())],
                       "mean_separation_min_max_a":[float(d[:,3].min()),float(d[:,3].max())],
                       "axial_COM_excursion_a":float(np.ptp(move[:,0])),
                       "transverse_net_COM_displacement_a":float(move[-1,1])}
        traces[label]={"contact":d[:,2],"separation":d[:,3],"relative_seam":d[:,4],
                       "current":current,"displacement":move,"frequency":freq,"spectrum":spec}
        if label!="free":
            traces[label]["survival"]=d[:,1]
    return {"eta":eta,"F":field,"shape":shape,"substeps":sub,"direction":"diagonal" if diagonal else "axial",
            "packets":report}, time,traces


def refinement(a,b):
    out={label:{k:float(np.max(abs(a[label][k]-b[label][k]))) for k in ("survival","separation","displacement")
                if k in a[label]} for label in LABELS}
    return {"differences":out,"passes":max(x for p in out.values() for x in p.values())<5e-3}
