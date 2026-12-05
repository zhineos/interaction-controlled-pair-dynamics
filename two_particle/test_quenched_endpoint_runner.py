"""Synthetic integration checks for the executable endpoint; no archived launch opened."""

from dataclasses import replace
from fractions import Fraction as Q
from pathlib import Path
import tempfile
import time
import unittest

import numpy as np
from scipy.linalg import expm

from two_particle import check_quenched_endpoint_field as field
from two_particle import molecular_pair_quenched_checkpoint as ck
from two_particle import molecular_pair_quenched_endpoint as k
from two_particle import molecular_pair_quenched_jobs as jobs
from two_particle import run_molecular_pair_quenched_endpoint as runner
from two_particle.qualify_molecular_pair_quenched_endpoint import fixture
from two_particle.recheck_quenched_endpoint_scores import recheck


class EndpointRunner(unittest.TestCase):
    def test_activation_refuses_missing_seal_before_loading_inputs(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)
            with self.assertRaisesRegex(ValueError,"physical execution is disabled"):
                runner.activation(p)
            self.assertEqual(list(p.iterdir()),[])

    def test_primary_replay_receipt_cannot_be_replaced(self):
        with tempfile.TemporaryDirectory() as d:
            root = Path(d)
            (root/runner.REPORTS).mkdir(parents=True)
            primary = root/runner.PRIMARY
            with self.assertRaises(ValueError):
                runner.receipt_role(root/"replay.json", root)
            self.assertEqual(runner.receipt_role(primary, root), "primary")
            primary.write_text("{}")
            for name in (primary, root/"replay.json"):
                with self.assertRaises(ValueError):
                    runner.receipt_role(name, root)
            self.assertEqual(runner.receipt_role(root/"replay_secondary_1.json", root), "secondary")

    def test_portable_candidates_match_blas_closely(self):
        rng = np.random.default_rng(11)
        x = rng.normal(size=(64,4,4))+1j*rng.normal(size=(64,4,4))
        y = rng.normal(size=(64,4,4))+1j*rng.normal(size=(64,4,4))
        self.assertLess(float(abs(jobs.portable_matmul(x,y)-x@y).max()), 1e-13)

    def test_nonzero_donor_phase_and_rescaled_derivative(self):
        j = fixture(0,side=4,slab_steps=4)
        self.assertEqual(field.check(j.hops,j.tau,j.node,j.grid,j.side,negative_control=True),[73,193])

    def test_bitwise_resume_preserves_prefix_and_ignores_partial_file(self):
        j = fixture(0,side=2,slabs=2,slab_steps=4)
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)
            a,b = p/"resumed",p/"fresh"
            a.mkdir(); b.mkdir()
            slab = a/"slab-00.bin"
            partial = a/".slab-01.bin.synthetic.partial"
            header,z,_,_ = jobs.evolve_slab(j,0,j.binding,j.initial(),jobs.ZERO)
            ck.write_slab(slab,header,z)
            saved = slab.read_bytes()
            partial.write_bytes(b"interrupted write")
            self.assertEqual(jobs.produce(j,a)["recovered_slabs"],1)
            self.assertEqual(jobs.produce(j,b)["recovered_slabs"],0)
            self.assertEqual(slab.read_bytes(),saved)
            self.assertEqual(partial.read_bytes(),b"interrupted write")
            self.assertEqual((a/"slab-01.bin").read_bytes(),(b/"slab-01.bin").read_bytes())
            n,_,_,total,rows = jobs.scan(j,a,semantic=True,complete=True)
            self.assertEqual((n,len(rows)),(2,6))
            self.assertGreater(sum(total),0)
            with self.assertRaises(FileExistsError):
                ck.write_slab(slab,header,z)

    def test_payload_tamper_and_rehashed_semantic_tamper_are_rejected(self):
        j = fixture(0,side=2,slab_steps=4)
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)
            slab = p/"slab-00.bin"
            header,z,_,_ = jobs.evolve_slab(j,0,j.binding,j.initial(),jobs.ZERO)
            ck.write_slab(slab,header,z)
            raw = slab.read_bytes()
            slab.write_bytes(raw[:-33]+bytes([raw[-33]^1])+raw[-32:])
            with self.assertRaisesRegex(ValueError,"digest mismatch"):
                jobs.scan(j,p,semantic=True)
            slab.unlink()
            z[0,0,0,0] += 1
            ck.write_slab(slab,header,z)
            with self.assertRaisesRegex(ValueError,"Semantic checkpoint"):
                jobs.scan(j,p,semantic=True)
            slab.unlink()
            header["predecessor"] = "f"*64
            ck.write_slab(slab,header,z)
            with self.assertRaisesRegex(ValueError,"predecessor"):
                jobs.scan(j,p,semantic=True)

    def test_original_job_clock_is_reused_and_enforced(self):
        spec = fixture(0,side=2,slab_steps=4)
        act = runner.Activation("a"*64,dict.fromkeys(runner.BUDGETS,60),9*2**30)
        batch = runner.batch_record(act,time.time_ns())
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)
            j,clock = runner.select_job(spec,p,batch,act,start=True)
            self.assertEqual(runner.select_job(spec,p,batch,act,start=True),(j,clock))
            self.assertEqual(runner.select_job(spec,p,batch,act,start=False),(j,clock))
            with self.assertRaises(TimeoutError):
                jobs.produce(j,p,deadline_ns=clock["start_ns"])
            self.assertFalse((p/"slab-00.bin").exists())

    def test_eight_jobs_reduce_against_rotating_frame_oracle(self):
        # Two different receiving Hamiltonians, four different fibres and
        # two different entangled representatives shared across receivers.
        side = 2
        grid = np.indices((side,side)).reshape(2,-1).T
        perm = k.inversion(grid,side)
        tau = tuple(map(Q,["0","1/8","3/8","1/2"]))
        tau_matrix = np.diag([float(x) for x in tau])
        node = ((Q(0),Q(0)),)*2
        rng = np.random.default_rng(411)
        raw = {(b,f):(rng.integers(-9,10,(side**2,4,4))+
                      1j*rng.integers(-9,10,(side**2,4,4)))/16 for b,f in runner.ALL_JOBS}
        matrices, specs, bounds = {}, [], {}
        for a,f in runner.ALL_JOBS:
            u = Q(1+f+2*(a=="raw"),64)
            v = Q(2,64)
            hops = ((0,1,(0,0),u),(1,0,(0,0),u),(1,2,(0,0),v),(2,1,(0,0),v))
            h0 = matrices[a,f] = np.zeros((4,4))
            for i,j,_,amp in hops:
                h0[i,j] = float(amp)
            bounds[a] = max(bounds.get(a,Q(0)),u+v)
            specs.append(jobs.Job(a,f,"synthetic",ck.digest([a,f]),side,hops,tau,node,
                                  {b:k.aligned_density(k.C.pt(raw[b,f]),perm) for b in ("nominal","raw")},1,4))
        with tempfile.TemporaryDirectory() as d:
            p = Path(d)/"job-output"
            act = runner.Activation("a"*64,dict.fromkeys(runner.BUDGETS,120),0)
            with self.assertRaises(FileNotFoundError):
                runner.verify(specs,p,act,{},bounds,Q(1))
            runner.produce(specs,p,act,resume=False)
            rr = runner.verify(specs,p,act,dict.fromkeys(runner.ALL_JOBS,Q(0)),bounds,Q(1))
            self.assertEqual(len(rr["fiber_score_inputs"]),32)
            self.assertTrue(any(len(v)>4300 for v in rr["contrast_meV_A"]["raw"]))
            with runner.rational_io():
                self.assertEqual(recheck(rr),rr["status"])

        def exact_ratio(value):
            with runner.rational_io():
                return Q(value)

        # Independent dense tensor contraction using the closed-form rotating
        # frame solution; it shares neither the recursion nor packet reducer.
        traces = {}
        for a in ("nominal","raw"):
            for b in ("nominal","raw"):
                tr = []
                for n in (0,4):
                    s = float(n*k.STEP)
                    gauge = expm(-1j*np.pi*s*tau_matrix)
                    terms = []
                    for f in range(4):
                        h0 = matrices[a,f]
                        v = gauge.conj().T @ expm(-1j*np.pi*s*(h0/.0002+tau_matrix))
                        h = gauge.conj().T @ h0 @ gauge
                        w = raw[b,f]
                        w = v@w@v.T
                        terms.append(np.vdot(w,h@w+w@h.T).real/np.vdot(raw[b,f],raw[b,f]).real)
                    tr.append(sum(terms)/4)
                for exact,(lo,hi) in zip(tr,rr["packet_energy_intervals_eV"][f"{a}/{b}"],strict=True):
                    self.assertLessEqual(float(exact_ratio(lo))-1e-14,exact)
                    self.assertLessEqual(exact,float(exact_ratio(hi))+1e-14)
                traces[a,b] = 500*(max(tr)-min(tr))
        for b in ("nominal","raw"):
            delta = traces["raw",b]-traces["nominal",b]
            lo,hi = map(exact_ratio,rr["contrast_meV_A"][b])
            self.assertLessEqual(float(lo)-1e-11,delta)
            self.assertLessEqual(delta,float(hi)+1e-11)


if __name__ == "__main__":
    unittest.main()
