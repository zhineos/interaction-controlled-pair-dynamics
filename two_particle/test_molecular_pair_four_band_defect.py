"""Synthetic tests only; do not evolve the frozen molecular model."""

from fractions import Fraction as Q
import unittest

import numpy as np

from two_particle import molecular_pair_four_band_defect as d


class DefectTests(unittest.TestCase):
    def test_restriction_reproduces_monomials_exactly(self):
        a,b = Q(11,16),Q(1,16)
        c = list(d.affine_cardinals(10,a,b))
        for j in range(11):
            x = Q(j,10)
            for k in range(11):
                rhs = sum(x**h*sum(Q(i,10)**k*c[i][h] for i in range(11))
                          for h in range(11))
                self.assertEqual(rhs,(a+b*x)**k)

    def test_constant_diagonal_generator(self):
        ds = Q(1,8192)
        spectrum = np.array([.07,-.03,.08,.12])
        centers = [d.C.pt(np.diag(spectrum)) for _ in range(11)]
        g = d.restrict_generator(centers,Q(11,16),Q(1,16))
        b = d.rhs_coefficients(g,ds)
        start_array = np.array([[.5],[.5],[-.5],[.5j]],dtype=complex)
        a = d.candidate(b,d.C.pt(start_array),16)
        e,perturb = d.defect_bounds(a,b,ds,Q("5e-9"))
        last,jump = d.endpoint_and_jump(a)
        # Conventional comparison against the known exact solution.
        exact = np.exp(-1j*float(ds)*np.pi/.0002*spectrum[:,None])*start_array
        self.assertLess(np.linalg.norm(exact-last.center()),float(e+jump))
        self.assertLess(e+jump,Q("1e-10"))
        self.assertGreater(perturb,0)
        self.assertLess(perturb,Q("2e-8"))

    def test_continuous_residual_and_jump_not_caught_by_endpoint_derivatives(self):
        # State polynomial 3x²-2x³, zero RHS: derivatives vanish at
        # both endpoints but the solution error at the right end is 1.
        c = lambda x: d.C.pt(np.array([[x],[0],[0],[0]],dtype=complex))
        a = [c(x) for x in (0,0,3,-2)]
        e,perturb = d.defect_bounds(a,[d.C.pt(np.zeros((4,4)))],Q(1,8192),Q(0))
        self.assertGreaterEqual(e,1)
        self.assertEqual(perturb,0)
        _,j = d.endpoint_and_jump(a,c(Q(3,4)))
        self.assertGreaterEqual(j,Q(1,4))

    def test_weighted_bound_uses_nonunit_trial_and_keeps_error_terms(self):
        base = lambda v: d.C.pt(np.array(v,dtype=complex).reshape(4,1))
        w = base((2,0,0,0))
        ep = Q("1e-8")
        self.assertGreaterEqual(d.native_launch_error(w,ep),1)
        x = base((1,1/1024,0,0))
        e0,e1,e2 = Q("1e-9"),Q("2e-9"),Q("3e-9")
        parts = d.score_amplitude(x,w,e0,e1,e2,ep)
        self.assertEqual(parts[1:4],(e0,e1,e2))
        self.assertGreaterEqual(parts[0],Q(1,1024))
        self.assertLess(parts[0],Q(1,1024)+Q("1e-12"))
        self.assertGreaterEqual(parts[4],ep)
        # One fiber on its own is above threshold, but the packet passes.
        self.assertGreater(sum(parts)**2,Q("8.95e-7"))
        self.assertLess(d.packet_probability_upper([parts]+[(Q(0),)*5]*3),Q("8.95e-7"))


if __name__=="__main__":
    unittest.main()
