"""Callisto resource continuation; numerical work uses the sealed production functions."""

import argparse
from hashlib import sha256
import json
import multiprocessing as mp
import platform
import signal
import sys
import time
import traceback

import numpy as np
import scipy
import threadpoolctl

from two_particle import run_molecular_pair_four_band_production as p


LOCK = p.BASE/"molecular_pair_four_band_callisto_registration.sha256"
RECEIPT = p.BASE/"molecular_pair_four_band_callisto_origin.json"
WORKERS, JOB_HOURS, BATCH_HOURS = 6,16,128
PREFIX = 17


def validated_origin():
    if not __debug__:
        raise RuntimeError("Validated guards require Python without -O.")
    assert (platform.system(),platform.machine())==("Linux","x86_64")
    assert sys.version_info[:3]==(3,13,11)
    assert (np.__version__,scipy.__version__,threadpoolctl.__version__)==("2.3.1","1.16.3","3.6.0")
    assert np.geterr()["over"]=="warn" and np.nextafter(0.,1.)>0
    p.gen.ext.rob.run.verify_manifest(p.ROOT,LOCK)
    origin = json.loads(RECEIPT.read_text())
    model = origin["model"]
    assert model["production_registration_sha256"]==p.file_digest(p.LOCK)
    assert model["frozen_model_sha256"]==p.file_digest(p.gen.iv.MODEL)
    assert model["wide_pilot_manifest_sha256"]==p.file_digest(p.BASE/"molecular_pair_wide_generator_pilot.sha256")
    assert model["static_manifest_sha256"]==p.file_digest(p.wide.STATIC)
    for leg,digest in origin["preserved_files"].items():
        assert p.file_digest(p.OUT/leg)==digest,leg
    batch,bh = p.load(p.OUT/"batch.json")
    assert bh==origin["batch_sha256"] and batch["identity"]==model
    assert batch["kind"]=="batch" and batch["parent_sha256"] is None
    assert batch["deadline_ns"]-batch["started_ns"]==p.BATCH_HOURS*3600*p.NS
    b0,b0h = p.load(p.OUT/"nominal-0/budget.json")
    assert b0h==origin["job_sha256"] and b0["parent_sha256"]==bh
    assert b0["identity"]==p.job_identity(model,"nominal",0)
    assert b0["deadline_ns"]-b0["started_ns"]==p.JOB_HOURS*3600*p.NS
    assert p.load(p.slab_path(p.OUT/"nominal-0",PREFIX-1))[1]==origin["prefix_head_sha256"]
    return origin,model,bh


def migration_identity(origin,bh):
    return {"registration_sha256":p.file_digest(LOCK),"origin_batch_sha256":bh,
            "prefix_head_sha256":origin["prefix_head_sha256"],"prefix_slabs":PREFIX}


def run_job(model,bh,act,ah,arm,node):
    ident = p.job_identity(model,arm,node)
    folder = p.OUT/f"{arm}-{node}"
    folder.mkdir(exist_ok=True)
    # Keep the original budget schema as the checkpoint ancestry. The
    # separate Callisto budget is the only clock used by this continuation.
    _,jh = p.get_budget(folder/"budget.json","job",ident,p.JOB_HOURS,bh)
    active,bh_job = p.get_budget(folder/"callisto-budget.json","callisto-job",
                        {"legacy_job_sha256":jh,"job":ident},JOB_HOURS,ah)
    deadline = min(act["deadline_ns"],active["deadline_ns"])
    count,last,prev,_ = p.audit_prefix(folder,ident,jh)
    if count==p.SLABS:
        return
    p.remaining(deadline)
    p.configure(arm,node,count*p.WIDTH)
    print(f"Callisto {arm}/{node}: continuing at slab {count}/{p.SLABS}",flush=True)
    with mp.get_context("spawn").Pool(WORKERS,initializer=p.configure,initargs=(arm,node,0)) as pool:
        for i in range(count,p.SLABS):
            p.wide.FIRST = i*p.WIDTH
            start = 0 if last is None else 1
            tail = pool.map_async(p.get_point,[(p.wide.FIRST,k) for k in range(start,p.gen.DEGREE+1)],
                                  chunksize=1).get(timeout=p.remaining(deadline))
            points = tail if last is None else [last["generator"]["points"][-1],*tail]
            data = p.wide.reduce(points)
            if not data["passes"]:
                p.publish(folder/"failed-generator.json",{"header":p.header(ident,i,prev,jh),
                                                         "generator":data})
                raise ArithmeticError(f"Frozen generator guard failed: {arm}/{node}, slab {i}")
            ev = p.evolve(i,data,None if last is None else last["evolution"]["end"])
            item = {"header":p.header(ident,i,prev,jh),"generator":data,"evolution":ev,
                    "callisto_job_budget_sha256":bh_job}
            p.remaining(deadline)
            prev = p.publish(p.slab_path(folder,i),item)
            last = item
            print(f"{arm}/{node}: sealed slab {i+1}/{p.SLABS} {prev}",flush=True)


def audit_callisto_links(model,ah,bh):
    out = {}
    for arm,node in p.JOBS:
        folder = p.OUT/f"{arm}-{node}"
        legacy,jh = p.load(folder/"budget.json")
        active,jah = p.load(folder/"callisto-budget.json")
        assert legacy["parent_sha256"]==bh
        assert active["kind"]=="callisto-job" and active["parent_sha256"]==ah
        assert active["identity"]=={"legacy_job_sha256":jh,"job":p.job_identity(model,arm,node)}
        assert active["deadline_ns"]-active["started_ns"]==JOB_HOURS*3600*p.NS
        first = PREFIX if (arm,node)==("nominal",0) else 0
        for i in range(first,p.SLABS):
            assert p.load(p.slab_path(folder,i))[0]["callisto_job_budget_sha256"]==jah
        out[f"{arm}/{node}"] = jah
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    group = ap.add_mutually_exclusive_group(required=True)
    group.add_argument("--preflight",action="store_true")
    group.add_argument("--run-all",action="store_true")
    group.add_argument("--verify",action="store_true")
    args = ap.parse_args()
    origin,model,bh = validated_origin()
    identity = migration_identity(origin,bh)
    budget_path = p.OUT/"callisto-continuation.json"
    if args.preflight:
        count,_,head,_ = p.audit_prefix(p.OUT/"nominal-0",p.job_identity(model,"nominal",0),
                                         origin["job_sha256"])
        assert count==PREFIX and head==origin["prefix_head_sha256"]
        print(f"Callisto preflight: all {count} original checkpoints replayed on Linux; head {head}",flush=True)
        return
    if args.verify:
        act,ah = p.load(budget_path)
        assert act["identity"]==identity and act["kind"]=="callisto-batch" and act["parent_sha256"]==bh
        assert act["deadline_ns"]-act["started_ns"]==BATCH_HOURS*3600*p.NS
        links = audit_callisto_links(model,ah,bh)
        packet,ph = p.load(p.OUT/"packet.json")
        result = p.packet_from_disk(p.OUT,model,bh)
        assert result==packet
        end,_ = p.load(p.OUT/"callisto-completion.json")
        assert end=={"continuation_sha256":ah,"packet_sha256":ph,"jobs":links}
        print("Callisto links and all checkpoint residuals and 514 packet scores reproduced.",flush=True)
        return
    signal.signal(signal.SIGTERM,p.terminate)
    with p.writer(p.OUT):
        if any((p.OUT/name).exists() for name in ("packet.json","terminal.json","callisto-terminal.json")):
            raise RuntimeError("Run already has a sealed terminal record or packet verdict.")
        act,ah = p.get_budget(budget_path,"callisto-batch",identity,BATCH_HOURS,bh)
        print(f"Callisto continuation {ah}: {WORKERS} workers, {JOB_HOURS}h/job, {BATCH_HOURS}h batch",flush=True)
        try:
            for arm,node in p.JOBS:
                p.remaining(act["deadline_ns"])
                run_job(model,bh,act,ah,arm,node)
            links = audit_callisto_links(model,ah,bh)
            result = p.packet_from_disk(p.OUT,model,bh,act["deadline_ns"])
            p.remaining(act["deadline_ns"])
            ph = p.digest(p.canonical(result))
            completion = {"continuation_sha256":ah,"packet_sha256":ph,"jobs":links}
            path = p.OUT/"callisto-completion.json"
            if path.exists():
                assert p.load(path)[0]==completion
            else:
                p.publish(path,completion)
            assert p.publish(p.OUT/"packet.json",result)==ph
            print(f"Packet verdict: {result['verdict']} ({ph})",flush=True)
        except KeyboardInterrupt:
            t = time.time_ns()
            p.publish(p.OUT/f"callisto-interruption-{t}.json",{"wall_ns":t,"continuation_sha256":ah,
                      "verdict":"interrupted; keep prefix"})
            raise
        except Exception as e:
            p.publish(p.OUT/"callisto-terminal.json",{"wall_ns":time.time_ns(),"continuation_sha256":ah,
                      "verdict":"inconclusive","reason":str(e) or type(e).__name__,
                      "traceback":traceback.format_exc()})
            raise


if __name__=="__main__":
    main()
