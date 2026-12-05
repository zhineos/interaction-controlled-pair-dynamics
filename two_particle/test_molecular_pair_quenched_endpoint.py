"""Synthetic tests only: no frozen molecular wavefunctions or evolution."""

from fractions import Fraction as Q
import unittest

import numpy as np
from scipy.integrate import solve_ivp

from two_particle import molecular_pair_quenched_endpoint as k
from two_particle import verify_molecular_pair_quenched_endpoint as v


def grid(n):
    return np.indices((n,n)).reshape(2,-1).T


class QuenchedEndpointTests(unittest.TestCase):
    def test_inversion_and_nonunitary_tensor_contraction(self):
        q = np.roll(grid(4),3,axis=0)
        p = k.inversion(q,4)
        np.testing.assert_array_equal((q[p]+q)%4,0)
        self.assertEqual(sum(p==np.arange(len(q))),4) # origin and all Nyquist fixed points
        rng = np.random.default_rng(431)
        z = rng.integers(-9,9,(16,4,4))+1j*rng.integers(-9,9,(16,4,4))
        g = rng.integers(-6,6,(16,4,4))+1j*rng.integers(-6,6,(16,4,4))
        h = (g+g.conj().swapaxes(-1,-2))/32
        a = np.eye(4)+g/64  # deliberately not unitary
        ht = h[p].swapaxes(-1,-2)
        zp,zm = a@z,z@a[p].swapaxes(-1,-2)
        contraction = (np.vdot(zp,h@zp)+np.vdot(zm,zm@ht)).real/np.vdot(z,z).real
        # With nonunitary A the direct contraction on the approximate
        # tensor product need not equal the one-leg observable.
        psi = a@z@a[p].swapaxes(-1,-2)
        tensor_energy = np.vdot(psi,h@psi+psi@ht).real/np.vdot(z,z).real
        self.assertGreater(abs(tensor_energy-contraction),1e-4)
        rho = k.aligned_density(k.C.pt(z),p)
        self.assertEqual(rho.r.l.shape[0],16)
        l,u = k.contraction(k.energy_operator(k.C.pt(h),k.C.pt(a)),rho)
        self.assertLessEqual(l,Q(float(contraction)))
        self.assertGreaterEqual(u,Q(float(contraction)))
        direct = k.direct_initial_energy(k.C.pt(z),k.C.pt(h),p)
        l,u = k.contraction(k.C.pt(h),rho)
        self.assertTrue(l<=Q(float(direct.u)) and Q(float(direct.l))<=u)

    def test_registered_radius_dominates_separate_leg_transfer(self):
        b,d,ep,em = map(Q,[".67204651","1e-8","1e-7","2e-7"])
        launch,allow = v.energy_radius(b,d,ep,em)
        self.assertEqual(launch,4*b*d)
        self.assertGreaterEqual(allow,b*(ep*(2+ep)+em*(2+em)))

    def test_trace_norm_for_deliberately_nonunitary_candidate(self):
        z = np.array([[2,1j,0],[.5j,1,-2],[0,1j,1]])
        rho = z@z.conj().T
        u = np.diag(np.exp(1j*np.array([.23,-.5,.41])))
        e = .02
        a = u+np.diag([e,-e/2,e/3])
        delta = u@rho@u.conj().T-a@rho@a.conj().T
        nuclear = np.linalg.svd(delta,compute_uv=False).sum()
        self.assertGreater(np.linalg.norm(a@a.conj().T-np.eye(3)),1e-3)
        self.assertLessEqual(nuclear,(2+e)*e*np.trace(rho).real)

    def test_donor_phases_and_continuous_noncommuting_step(self):
        hops = [(0,1,(1,0),Q("0.1")),(1,0,(-1,0),Q("0.1")),
                (1,2,(0,1),Q("-0.09")),(2,1,(0,-1),Q("-0.09"))]
        tau = list(map(Q,["0",".12",".5","0"]))
        node = tuple((Q(z),Q(z)) for z in (".1","-.2"))
        q = grid(2)
        start = Q(7,64)
        gen,tail = k.hopping_polynomial(hops,tau,node,q,2,start)
        eye = np.broadcast_to(np.eye(4),(4,4,4))
        left = k.C.pt(eye)
        coeff,right = k.candidate_piece(gen,left)
        pol,rem,jump = k.replay_piece(gen,tail,left,coeff,right)

        def h_exact(y):
            s = float(start)+float(k.STEP)*y
            a = np.zeros_like(eye,dtype=complex)
            for i,j,R,h in hops:
                angle = np.pi*(float(R[0]*node[0][0]+R[1]*node[1][0])
                               +q@np.array(R)-s*float(R[1]+tau[j]-tau[i]))
                a[:,i,j] += float(h)*np.exp(1j*angle)
            return a

        self.assertGreater(np.linalg.norm(h_exact(1)@h_exact(0)-h_exact(0)@h_exact(1)),1e-8)
        numerical = solve_ivp(lambda y,w:(-1j*float(k.STEP)*np.pi/.0002*
                    (h_exact(y)@w.reshape(4,4,4))).ravel(),(0,1),eye.astype(complex).ravel(),
                    method="DOP853",atol=1e-14,rtol=1e-13).y[:,-1].reshape(4,4,4)
        # Conventional spot check only; the interval defect is the bound.
        discrepancy = np.linalg.norm(numerical-right.center(),axis=(1,2)).max()
        self.assertLess(discrepancy,float(pol+rem+jump)+1e-13)
        self.assertLess(pol+rem+jump,Q("1e-10"))
        self.assertGreater(tail,0)
        with self.assertRaisesRegex(ValueError,"match"):
            k.replay_piece(gen,tail,k.C.pt(2*eye),coeff,right)

    def test_zero_endpoint_derivatives_do_not_hide_interior_error(self):
        eye = k.C.pt(np.eye(4)[None])
        z = k.C.pt(np.zeros((1,4,4)))
        cand = [eye,z,k.C.pt(3*eye.center()),k.C.pt(-2*eye.center())]+[z]*13
        residual,_,_ = k.replay_piece([z]*9,Q(0),eye,cand,k.C.pt(2*eye.center()))
        self.assertGreaterEqual(residual,2)  # Frobenius distance from the exact I_4

    def test_packet_average_before_extrema_and_failure(self):
        l = {(b,i):Q("1e-8") for b in v.ARMS for i in range(4)}
        b = dict.fromkeys(v.ARMS,Q("0.67204651"))
        r = {}
        for a in v.ARMS:
            for s in v.ARMS:
                for i in range(4):
                    for j in range(3):
                        # In the nominal receiver the peaks of alternating
                        # fibers occur at different times.
                        x = Q(2 if (j==1+i%2) else 0,10000) if a=="nominal" else Q(j,10000)
                        r[a,s,i,j] = {"contraction_eV":[str(x),str(x)],
                                        "shared_propagator_error":"1/100000000"}
        out = v.packet_reduction(r,l,b,samples=3)
        self.assertTrue(out["passes"])
        self.assertTrue(all(lo>0 for lo,hi in out["contrast_meV_A"].values()))
        r["raw","raw",0,0]["shared_propagator_error"] = "1/1000000"
        with self.assertRaisesRegex(ValueError,"one-leg guard"):
            v.packet_reduction(r,l,b,samples=3)

    def test_analytic_energy_and_excursion_with_entangled_launch_uncertainty(self):
        q = grid(2)
        p = k.inversion(q,2)
        eye = np.broadcast_to(np.eye(4),(4,4,4))
        zero = k.C.pt(np.zeros_like(eye))
        base = np.array([np.diag([2+i,-1,-3*i,3]) for i in range(4)])/128
        rate = np.array([np.diag([4,1+i,3,2]) for i in range(4)])/4096
        sources = {}
        for side,b in enumerate(v.ARMS):
            for f in range(4):
                z = np.zeros_like(eye,dtype=complex)
                z[0,0,0],z[0,1,1],z[1,1,0],z[3,0,1] = 4,3+side,1j,1+f
                true = z.copy()
                true[0,0,0] += 2**-25
                sources[b,f] = (k.aligned_density(k.C.pt(z),p),true)
        rows,expected = {},{}
        for arm,a in enumerate(v.ARMS,1):
            a0,e = k.C.pt(eye),Q(0)
            r = arm*rate
            pieces = []
            sums = (Q(0),Q(0),Q(0))
            for j in range(3):
                h0 = base+j*r
                if j:
                    coeff = [k.C.pt(h0-r),k.C.pt(r)]+[zero]*7
                    cand,end = k.candidate_piece(coeff,a0)
                    piece = (coeff,Q(0),cand,end)
                    pieces.append(piece)
                    a0,sums = k.replay_sequence(a0,[piece],prior=sums)
                    ref,all_sums = k.replay_sequence(k.C.pt(eye),pieces)
                    np.testing.assert_array_equal(ref.center(),a0.center())
                    self.assertEqual(all_sums,sums)
                    e = sum(sums)
                energy = k.energy_operator(k.C.pt(h0),a0)
                for (b,f),(rho,true) in sources.items():
                    rows[a,b,f,j] = {"contraction_eV":k.contraction(energy,rho),
                                     "shared_propagator_error":e}
                    # Exact leg propagators only change phases; a diagonal
                    # mechanical observable retains the launch probabilities.
                    expected[a,b,f,j] = np.vdot(true,h0@true+true@h0[p]).real/np.vdot(true,true).real
        radius = {q:Q(1,2**26) for q in sources}
        b = dict.fromkeys(v.ARMS,Q("0.2"))
        out = v.packet_reduction(rows,radius,b,samples=3)
        self.assertTrue(out["passes"])
        ranges = {}
        for a in v.ARMS:
            for b in v.ARMS:
                u = [sum(expected[a,b,f,j] for f in range(4))/4 for j in range(3)]
                for z,(lo,hi) in zip(u,out["packet_energy_intervals_eV"][a,b],strict=True):
                    self.assertLessEqual(float(lo),z)
                    self.assertLessEqual(z,float(hi))
                ranges[a,b] = float(500*Q("8.4161"))*(max(u)-min(u))
        for b in v.ARMS:
            lo,hi = out["contrast_meV_A"][b]
            exact = ranges["raw",b]-ranges["nominal",b]
            self.assertLessEqual(float(lo),exact)
            self.assertLessEqual(exact,float(hi))


if __name__=="__main__":
    unittest.main()
