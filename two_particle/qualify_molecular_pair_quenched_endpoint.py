"""Four-worker full-size synthetic checkpoint and replay qualification; no physical inputs."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as Q
import hashlib
import multiprocessing
import os
from pathlib import Path
import platform
import resource
import shutil
import time

import numpy as np
import scipy
import threadpoolctl

from two_particle.benchmark_molecular_pair_quenched_endpoint import synthetic_hops
from two_particle import molecular_pair_quenched_checkpoint as ck
from two_particle import molecular_pair_quenched_endpoint as k
from two_particle import molecular_pair_quenched_jobs as jobs


SEED = 20261202


def fixture(i, *, side=64, slabs=1, slab_steps=64, arm="nominal"):
    rng = np.random.default_rng(SEED + 100*i + (arm == "raw"))
    hops = tuple(map(tuple,synthetic_hops(rng)))
    tau = tuple(Q(int(x),64) for x in rng.integers(0,64,4))
    node = tuple((Q(int(x),997), Q(int(x),997)+Q(1,2**50)) for x in rng.integers(-300,300,2))
    grid = np.indices((side,side)).reshape(2,-1).T
    perm = k.inversion(grid,side)
    src, hashes = {}, {}
    for b in ("nominal","raw"):
        raw = (rng.integers(-2**20,2**20,(side**2,4,4)) +
               1j*rng.integers(-2**20,2**20,(side**2,4,4)))/2**20
        src[b] = k.aligned_density(k.C.pt(raw),perm)
        hashes[b] = hashlib.sha256(raw.astype(ck.POINT).tobytes()).hexdigest()
    binding = ck.digest({"scope":"synthetic-v1","index":i,"arm":arm,"side":side,"slabs":slabs,
                         "slab_steps":slab_steps,"hops":[[a,b,d,str(t)] for a,b,d,t in hops],
                         "tau":jobs.tokens(tau),"node":[jobs.tokens(v) for v in node],"sources":hashes})
    return jobs.Job(arm,i,"synthetic",binding,side,hops,tau,node,src,slabs,slab_steps)


def worker(i, base, phase):
    begin = time.time_ns()
    t0 = time.perf_counter()
    j = fixture(i)
    directory = base/f"worker-{i}"
    if phase == "produce":
        directory.mkdir(mode=0o700)
        result = jobs.produce(j,directory)
    else:
        t1 = time.perf_counter()
        prefix,pred,point,old_total,_ = jobs.scan(j,directory,semantic=False,complete=True)
        recover = time.perf_counter()-t1
        t1 = time.perf_counter()
        _,digest,last,total,rows = jobs.scan(j,directory,semantic=True,complete=True)
        replay = time.perf_counter()-t1
        if pred != digest or old_total != total or ck.point(point).tobytes() != ck.point(last).tobytes():
            raise ValueError("Recovered state differs from the semantic replay.")
        result = {"recovered_slabs":prefix,"structural_recovery_s":recover,"semantic_replay_s":replay,
                  "last_digest":digest,"scored_source_records":len(rows),
                  "cumulative_allowances":jobs.tokens(total)}
    return {"worker":i,"pid":os.getpid(),"started_ns":begin,"finished_ns":time.time_ns(),
            "elapsed_s":time.perf_counter()-t0,
            "peak_rss_bytes":resource.getrusage(resource.RUSAGE_SELF).ru_maxrss *
                (1024 if platform.system()=="Linux" else 1), **result}


def available_memory():
    if platform.system() != "Linux":
        return None
    with open("/proc/meminfo") as f:
        return next(int(line.split()[1])*1024 for line in f if line.startswith("MemAvailable:"))


def phase(base, label):
    start = time.perf_counter()
    m0 = available_memory()
    with ProcessPoolExecutor(max_workers=4,mp_context=multiprocessing.get_context("fork")) as executor:
        fs = [executor.submit(worker,i,base,label) for i in range(4)]
        rows = [f.result() for f in fs]
    latest_start = max(r["started_ns"] for r in rows)
    first_end = min(r["finished_ns"] for r in rows)
    if len({r["pid"] for r in rows}) != 4 or first_end <= latest_start:
        raise ValueError("Four overlapping processes were not observed.")
    return {"workers":rows,"wall_s":time.perf_counter()-start,
            "four_worker_overlap_s":(first_end-latest_start)/1e9,
            "sum_worker_peak_rss_bytes":sum(row["peak_rss_bytes"] for row in rows),
            "available_ram_bytes_before":m0,"available_ram_bytes_after":available_memory()}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--scratch",type=Path,required=True,help="new directory for synthetic slabs")
    p.add_argument("--out",type=Path,required=True,help="fresh synthetic qualification JSON")
    a = p.parse_args()
    if a.out.exists():
        p.error("Report path already exists.")
    threads = ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS")
    if any(os.environ.get(key) != "1" for key in threads):
        p.error("Pin OMP, OpenBLAS and MKL threads to one.")
    a.scratch.mkdir(mode=0o700)
    free = shutil.disk_usage(a.scratch).free
    if free < 512*2**20:
        raise ValueError("Insufficient synthetic workspace.")
    production = phase(a.scratch,"produce")
    ck.publish_json(a.scratch/"production_metrics.json",production)
    replay = phase(a.scratch,"verify")
    if [r["last_digest"] for r in production["workers"]] != [r["last_digest"] for r in replay["workers"]]:
        raise ValueError("Read-only replay did not preserve the sealed digests.")
    report = {"scope":"synthetic only; no model, launch archives or physical propagation",
              "platform":{"host":platform.node(),"system":platform.system(),"machine":platform.machine(),
                          "python":platform.python_version(),"numpy":np.__version__,"scipy":scipy.__version__,
                          "threadpoolctl":threadpoolctl.__version__,"threads":dict.fromkeys(threads,1)},
              "grid_side":64,"workers_each_phase":4,"microsteps_per_worker":64,
              "builder_sha256":hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              "free_disk_bytes_before":free,"free_disk_bytes_after":shutil.disk_usage(a.scratch).free,
              "production":production,"replay":replay}
    ck.publish_json(a.out,report)
    print(f"Synthetic production and read-only replay complete: {a.out}",flush=True)


if __name__ == "__main__":
    main()
