"""Synthetic tests for the independent final reducer; never read production."""

from fractions import Fraction as Q
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from two_particle import verify_molecular_pair_retained_sign as v


E1 = {"real":[[1],[0],[0],[0]],"imag":[[0]]*4}
E0 = {"real":[[0]]*4,"imag":[[0]]*4}
DEF = Q(1,2**42)


def write_record(path, payload):
    data = (json.dumps(payload,sort_keys=True,separators=(",",":"),allow_nan=False)+"\n").encode()
    h = v.sha256(data).hexdigest()
    path.write_text(json.dumps({"sha256":h,"payload":payload}))
    return h


def score(j,d):
    return {"j":j,"dyadic_state":E1,"amplitude_upper":str(d),
            "amplitude_terms_upper":{x:str(d if x=="evolution" else 0) for x in v.TERMS}}


def fake_job(folder,identity,reset_at=None):
    batch = "synthetic-batch"
    bh = write_record(folder/"budget.json",{"kind":"job","identity":identity,"parent_sha256":batch,
                                            "started_ns":0,"deadline_ns":8*3600*10**9})
    prev = bh
    for i in range(64):
        j = 4*i
        ends = [str(Q(a,2048)) for a in (j,j+4)]
        item = {"header":{"identity":identity,"index":i,"s":ends,
                          "predecessor_sha256":prev,"job_budget_sha256":bh},
                "generator":{"passes":True,"arm":identity["arm"],"node":identity["node"],
                             "slab_s":ends,"contour_nodes":96,"polynomial_degree":10,
                             "points":[{"s":str(Q(j,2048)+Q(k,5120))} for k in range(11)],
                             "scores":[{"j":a,"trial_vector":E1,"projector_error_upper":0}
                                       for a in range(j,j+5)]},
                "evolution":{"steps":[{"s":[str(Q(j,2048)+Q(k+h,8192)) for h in (0,1)],
                                       "coefficients":[E1]+[E0]*16,"next_state":E1,
                                       "local_polynomial_defect":str(DEF),
                                       "local_generator_defect":"0","local_jump":"0"} for k in range(16)],
                             "scores":[score(a,4*a*DEF) for a in range(j+int(i>0),j+5)],
                             "end":{"dyadic_state":E1,"launch":"0","jumps":"0","generator_defect":"0",
                                    "polynomial_defect":str(16*(i+1)*DEF if i!=reset_at else 16*DEF)}}}
        prev = write_record(folder/f"slab-{i:02d}.json",item)
    return batch,prev


class RetainedReducerTests(unittest.TestCase):
    def test_exact_completed_fiber_and_semantic_reset_rejection(self):
        ident = {"arm":"nominal","node":0,"model":{"synthetic":True}}
        with TemporaryDirectory() as td:
            folder = Path(td)
            batch,head = fake_job(folder,ident)
            amps,h = v.reduce_job(folder,ident,batch)
            self.assertEqual(h,head)
            self.assertEqual(amps,[4*j*DEF for j in range(257)])
            batch,_ = fake_job(folder,ident,reset_at=2)
            with self.assertRaisesRegex(ValueError,"Checkpoint reset"):
                v.reduce_job(folder,ident,batch)

    def test_exact_projection_checks_nonunit_trial(self):
        w = {"real":[[2],[0],[0],[0]],"imag":[[0]]*4}
        a = {"real":[[1],[.125],[0],[0]],"imag":[[0]]*4}
        r = {"j":0,"trial_vector":w,"projector_error_upper":0}
        s = score(0,Q(0))
        s["dyadic_state"] = a
        s["amplitude_terms_upper"]["scored"] = s["amplitude_upper"] = "1/8"
        self.assertEqual(v.score_check(s,r,v.vec(a),0,0,0,0,0),Q(1,8))
        s["amplitude_terms_upper"]["scored"] = s["amplitude_upper"] = "1/9"
        with self.assertRaisesRegex(ValueError,"trial-projection"):
            v.score_check(s,r,v.vec(a),0,0,0,0,0)

    def test_sign_composition_requires_both_packet_gates(self):
        s = {"duhamel":Q("5.364e-5"),"pole":(Q("-2.10"),Q("-2.098"))}
        both = v.compose(s,{"nominal":v.CAP,"raw":Q(0)})
        self.assertEqual(both["contrast_upper_meV_A"],{"nominal":"-69/250","raw":"-69/250"})
        self.assertNotIn("contrast_upper_meV_A",v.compose(s,{"nominal":v.CAP,"raw":2*v.CAP}))


if __name__=="__main__":
    unittest.main()
