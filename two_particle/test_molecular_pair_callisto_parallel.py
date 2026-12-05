"""Exercise the scheduler with synthetic jobs; no molecular work."""

import multiprocessing as mp
import time
import unittest

from two_particle import run_molecular_pair_four_band_callisto_parallel as run


def synthetic(_job,live,peak,arrived):
    with live.get_lock():
        live.value += 1
        peak.value = max(peak.value,live.value)
    arrived.wait(timeout=20)
    with live.get_lock():
        live.value -= 1


class ScheduleTest(unittest.TestCase):
    def test_three_jobs_in_flight_and_queue_drains(self):
        ctx = mp.get_context("spawn")
        live,peak = ctx.Value("i",0),ctx.Value("i",0)
        barrier = ctx.Barrier(run.FIBERS)
        run.schedule([("synthetic",i) for i in range(2*run.FIBERS)],synthetic,
                     (live,peak,barrier),time.time_ns()+45*run.p.NS)
        self.assertEqual(peak.value,run.FIBERS)
        self.assertEqual(live.value,0)


if __name__=="__main__":
    unittest.main()
