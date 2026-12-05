"""Production-runner tests using synthetic four-dimensional generators only."""

from fractions import Fraction as Q
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

from two_particle import run_molecular_pair_four_band_production as p


def point(x):
    # M(t) is Hermitian and generally does not commute with M(u).
    a = np.diag([.03,.1,.14,.19]).astype(complex)
    a[0,1] = complex(.002*x,.003*x*x)
    a[1,0] = a[0,1].conjugate()
    return {"generator_center":p.gen.record(p.C.pt(a))}


def data(slab):
    trial = p.gen.record(p.C.pt(np.array([[1],[0],[0],[0]],dtype=complex)))
    return {"points":[point((10*slab+i)/20) for i in range(11)],
            "scores":[{"j":4*slab+i,"trial_vector":trial,"projector_error_upper":1e-10}
                      for i in range(5)],
            "slab_generator_error_upper_eV":3e-10,"passes":True}


class ProductionTests(unittest.TestCase):
    def test_restart_and_replay_preserve_original_launch_and_error(self):
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)
            identity = p.job_identity({"synthetic":True},"nominal",0)
            b = "synthetic-budget"
            d0,d1 = data(0),data(1)
            self.assertEqual(d0["points"][-1],d1["points"][0])
            a = p.evolve(0,d0)
            first = {"header":p.header(identity,0,b,b),"generator":d0,"evolution":a}
            h0 = p.publish(p.slab_path(folder,0),first)

            def reduce(points,trials):
                return next(x for x in (d0,d1) if x["points"]==points and x["scores"]==trials)

            with patch.object(p,"configure"), patch.object(p.wide,"reduce",side_effect=reduce):
                n,previous,h,rows = p.audit_prefix(folder,identity,b)
                self.assertEqual((n,h),(1,h0))
                self.assertEqual([x["j"] for x in rows],list(range(5)))
                restarted = p.evolve(1,d1,previous["evolution"]["end"])
                self.assertEqual(restarted,p.evolve(1,d1,a["end"]))
                new = restarted["end"]
                self.assertEqual(new["launch"],a["end"]["launch"])
                for k in ("polynomial_defect","generator_defect","jumps"):
                    self.assertGreater(Q(new[k]),Q(a["end"][k]))
                second = {"header":p.header(identity,1,h,b),"generator":d1,"evolution":restarted}
                h1 = p.publish(p.slab_path(folder,1),second)
                n,last,h,rows = p.audit_prefix(folder,identity,b)
                self.assertEqual((n,last,h),(2,second,h1))
                self.assertEqual([x["j"] for x in rows],list(range(9)))

    def test_atomic_publication_and_tamper_detection(self):
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)
            path = folder/"checkpoint.json"
            h = p.publish(path,{"x":1})
            with self.assertRaises(FileExistsError):
                p.publish(path,{"x":2})
            self.assertEqual(p.load(path),({"x":1},h))
            self.assertEqual(list(folder.iterdir()),[path])
            rec = json.loads(path.read_bytes())
            rec["payload"]["x"] = 2
            path.write_bytes(p.canonical(rec))
            with self.assertRaisesRegex(ValueError,"Checksum mismatch"):
                p.load(path)

    def test_final_gate_is_a_packet_gate(self):
        records,heads = {},{}
        for arm,node in p.JOBS:
            heads[arm,node] = f"{arm}/{node}"
            term = str(Q("1e-3") if node==0 else Q(0))
            records[arm,node] = [{"amplitude_terms_upper":{"scored":term,"launch":"0",
                "evolution":"0","jumps":"0","projector":"0"}} for j in range(257)]
        res = p.assemble_packet({},records,heads)
        self.assertTrue(res["passes"])
        self.assertEqual(Q(res["arms"]["raw"]["max"]["upper_exact"]),Q("2.5e-7"))
        for node in range(1,4):
            records["raw",node][193]["amplitude_terms_upper"]["scored"] = "1/1000"
        res = p.assemble_packet({},records,heads)
        self.assertFalse(res["passes"])
        self.assertEqual(res["arms"]["raw"]["max"]["j"],193)
        self.assertTrue(res["arms"]["nominal"]["passes"])


if __name__=="__main__":
    unittest.main()
