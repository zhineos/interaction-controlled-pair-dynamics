"""Two-electron velocity-gauge evolution with an independent open scalar-gauge check."""

import numpy as np
from scipy.integrate import cumulative_simpson, solve_ivp
from scipy.linalg import eigh
from scipy.optimize import minimize_scalar

from two_particle.square_spectrum import HOPS, real_space, require


U = 16.
FIELDS = (.60, .90)
CYCLES = 8
SAMPLES = 192
K = np.pi*np.array([1., 2., 3.])/6
W = np.array([.2, .6, .2])
LABELS = ("bound", "separated", "free")
S4 = np.array([1., -2**(1/3), 1.])/(2-2**(1/3))


def open_gauge_preflight():
    cells, _, hops, double = real_space((4, 3), False)
    n = len(cells)
    f = np.array([.67, .43])
    both = (cells[:, None, :]+cells[None, :, :]).reshape(-1, 2)
    x = both/2
    u = 5.
    scalar = np.diag(both@f+u*double)+hops.sum(axis=0)
    step = np.asarray(HOPS)
    shifts = step@f
    time = np.linspace(0, 1.4, 401)
    rng = np.random.default_rng(63071)
    phi = rng.standard_normal((n,n))+1j*rng.standard_normal((n,n))
    phi = (phi+phi.T).ravel()
    phi /= np.linalg.norm(phi)
    e, w = eigh(scalar)
    direct = (np.exp(-1j*time[:, None]*e)*(w.T@phi))@w.T

    def action(t, state, derivative=None):
        ph = np.exp(1j*shifts*t)
        if derivative is not None:
            ph *= -.5j*step[:, derivative]
        result = np.sum(ph[:, None]*(hops@state), axis=0)
        return result if derivative is not None else result+u*double*state

    v = solve_ivp(lambda t, y: -1j*action(t, y), (0, time[-1]), phi, t_eval=time,
                  method="DOP853", atol=3e-14, rtol=3e-13)
    require(v.success, "Open velocity-gauge integrator failed.")
    state = v.y.T
    gauge = np.exp(1j*time[:, None]*(both@f))
    err = float(np.max(np.linalg.norm(state-gauge*direct, axis=1)))
    comp = np.array([[np.vdot(psi, action(t, psi, ax)).real for ax in range(2)]
                     for t, psi in zip(time, state, strict=True)])
    displacement = cumulative_simpson(comp, x=time, axis=0, initial=0)
    direct_x = abs(direct)**2 @ x
    displacement_error = float(np.max(abs(displacement-(direct_x-direct_x[0]))))
    require(err < 2e-10 and displacement_error < 1e-7, "Open gauge or current/displacement check failed.")
    return {"gauge_state_max_norm_error": err, "integrated_vs_direct_displacement_error_a": displacement_error}


def bound_modes(angle, qsum):
    """Normalized instantaneous rank-one pole at the three kinematic momenta."""
    eps = -4*np.cos(K/2-angle)[:, None, None]*qsum
    e = U+np.mean(eps**2, axis=(-2, -1))/U
    for _ in range(7):
        d = 1/(e[:, None, None]-eps)
        e += (U*np.mean(d, axis=(-2, -1))-1)/(U*np.mean(d*d, axis=(-2, -1)))
    d = 1/(e[:, None, None]-eps)
    require(np.max(abs(U*d.mean(axis=(-2,-1))-1)) < 1e-13 and np.all(e > eps.max(axis=(-2,-1))),
            "Instantaneous bound root failed.")
    return d/np.linalg.norm(d, axis=(-2, -1), keepdims=True)


def fourier_stats(t, current, field):
    # Analyze exactly eight e periods; omit the duplicated endpoint.
    cycles = t[:-1]*field/(2*np.pi)
    y = current[:-1]-np.mean(current[:-1])
    window = np.sin(np.pi*np.arange(len(y))/len(y))**2
    z = y*window
    spec = abs(np.fft.rfft(z))*2/window.sum()
    freqs = np.fft.rfftfreq(len(y), d=cycles[1]-cycles[0])
    j = int(np.argmax(spec[2:])+2)
    df = freqs[1]

    def amplitude(w):
        return float(abs(z @ np.exp(-2j*np.pi*w*cycles))*2/window.sum())

    best = minimize_scalar(lambda w: -amplitude(w), bounds=(freqs[j]-df/2, freqs[j]+df/2),
                           method="bounded", options={"xatol": 1e-9}).x
    a, b = amplitude(1.), amplitude(2.)
    return {"peak_omega_over_omegaB": float(best), "A1": a, "A2": b,
            "A2_over_A1": b/a if a > 1e-14 else None}, freqs, spec


def propagate(field, box, sub):
    require(all(abs(box*K/(4*np.pi)-np.round(box*K/(4*np.pi))) < 1e-12),
            "K/2 is not on the periodic relative grid.")
    q = np.cos(2*np.pi*np.arange(box)/box)
    qsum = q[:, None]+q
    x = np.fft.fftfreq(box)*box
    rx, ry = x[:, None], x[None, :]
    dist = np.hypot(rx, ry)
    seam = (abs(rx) >= box/2-2) | (abs(ry) >= box/2-2)
    shapes = np.array([bound_modes(2*np.pi*j/SAMPLES, qsum) for j in range(SAMPLES)])
    packet = sum(np.exp(-((rx-r)**2+(ry+r)**2)/(2*2.5**2)) for r in (-9, 9))
    plane = np.fft.fft2(packet/np.linalg.norm(packet), norm="ortho")
    pair = shapes[0]
    separated = plane - np.sum(pair*plane, axis=(-2, -1), keepdims=True)*pair
    separated /= np.linalg.norm(separated, axis=(-2, -1), keepdims=True)
    psi = np.array([pair, separated])
    time = np.linspace(0, 2*np.pi/field*CYCLES, SAMPLES*CYCLES+1)
    dt = (time[1]-time[0])/sub
    dts = dt*S4
    kicks = np.r_[0., np.cumsum(dts)[:-1]] + dts/2
    split = np.r_[0., kicks, dt]
    salt = np.exp(-1j*U*dts)-1
    measured = np.empty((len(time), 3, 7))

    def integral(t0, t1):
        return (np.sin(K/2-field*t0)-np.sin(K/2-field*t1))/field

    def phase(t0, t1):
        return np.exp(4j*integral(t0,t1)[:, None, None]*qsum)

    for i, t in enumerate(time):
        instant = shapes[i % SAMPLES]
        states = np.concatenate((psi, (separated*phase(0.,t))[None]), axis=0)
        prob = abs(states)**2
        g = np.fft.ifft2(states, axes=(-2, -1), norm="ortho")
        p = abs(g)**2
        norms = (prob.sum(axis=(-2,-1))@W)
        survival = abs(np.sum(instant.conj()*states, axis=(-2,-1)))**2@W
        vx = 2*(np.sum(prob*q[:, None], axis=(-2,-1))*np.sin(K/2-field*t))@W
        vy = 2*(np.sum(prob*q[None, :], axis=(-2,-1))*np.sin(K/2-field*t))@W
        measured[i] = np.column_stack((norms, survival, p[...,0,0]@W, (p*dist).sum(axis=(-2,-1))@W,
                                        p[...,seam].sum(axis=-1)@W, vx, vy))
        if i+1 == len(time):
            continue
        for substep in range(sub):
            start = t+substep*dt
            for j in range(4):
                psi *= phase(start+split[j], start+split[j+1])
                if j < 3:
                    psi += salt[j]*psi.mean(axis=(-2, -1), keepdims=True)
    notes, fields = {}, {}
    for a, key in enumerate(LABELS):
        d = measured[:,a,:]
        v = d[:,5:]
        current = -2*v
        shift = cumulative_simpson(v, x=time, axis=0, initial=0)
        spectral, freq, spec = fourier_stats(time, current[:,0], field)
        normerr = float(np.max(abs(d[:,0]-1)))
        seammax = float(d[:,4].max())
        required = 2. if key == "bound" else 1.
        checks = {"norm": normerr < 3e-10, "relative_seam": seammax < 2e-5,
                  "frequency": abs(spectral["peak_omega_over_omegaB"]-required) < .01}
        if key == "bound":
            checks.update(harmonic=spectral["A2"] > 5*spectral["A1"], survival=bool(d[:,1].min() > .97))
        else:
            checks["harmonic"] = spectral["A2"] < .05*spectral["A1"]
        if key == "separated":
            checks["initial_orthogonality"] = bool(d[0,1] < 1e-10)
            checks["survival"] = bool(d[:,1].max() < .02)
        notes[key] = {
            **spectral, "gates": checks, "norm_error": normerr, "max_seam_weight": seammax,
            "survival_min_max": [float(d[:,1].min()), float(d[:,1].max())] if key != "free" else None,
            "contact_min_max": [float(d[:,2].min()), float(d[:,2].max())],
            "mean_separation_min_max_a": [float(d[:,3].min()), float(d[:,3].max())],
            "COM_x_excursion_a": float(np.ptp(shift[:,0])),
        }
        fields[key] = {"survival": d[:,1], "contact": d[:,2], "separation": d[:,3],
                       "current": current, "displacement": shift, "freq": freq, "spectrum": spec}
    return {"L": box, "substeps_per_output": sub, "F_per_axis_over_t": field, "packets": notes}, time, fields


def compare(primary, fine):
    checks = {}
    for k in LABELS:
        checks[k] = {obs: float(np.max(abs(primary[k][obs]-fine[k][obs])))
                     for obs in ("survival", "separation", "displacement") if (k, obs) != ("free", "survival")}
    return {"errors": checks, "passed": max(v for row in checks.values() for v in row.values()) < 5e-3}
