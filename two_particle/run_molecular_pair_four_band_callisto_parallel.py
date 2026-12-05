"""Schedule sealed Callisto fiber jobs concurrently without changing their numerics or clocks."""

import argparse
from collections import deque
import multiprocessing as mp
from multiprocessing.connection import wait
import signal
import time
import traceback

from two_particle import continue_molecular_pair_four_band_callisto as c


p = c.p
LOCK = p.BASE/"molecular_pair_four_band_callisto_parallel_registration.sha256"
FIBERS, WORKERS = 3,5
HANDOFF = "callisto-parallel-handoff.json"


def upstream():
    origin,model,bh = c.validated_origin()
    p.gen.ext.rob.run.verify_manifest(p.ROOT,LOCK)
    act,ah = p.load(p.OUT/"callisto-continuation.json")
    assert act["kind"]=="callisto-batch" and act["identity"]==c.migration_identity(origin,bh)
    assert act["parent_sha256"]==bh and act["deadline_ns"]-act["started_ns"]==c.BATCH_HOURS*3600*p.NS
    return model,bh,act,ah


def handoff(model,bh,ah,create):
    path = p.OUT/HANDOFF
    identity = {"parallel_registration_sha256":p.file_digest(LOCK),"continuation_sha256":ah}
    if not path.exists():
        assert create
        stops = sorted(p.OUT.glob("callisto-interruption-*.json"))
        assert stops
        stop,sh = p.load(stops[-1])
        assert stop["continuation_sha256"]==ah and stop["verdict"]=="interrupted; keep prefix"
        old = {}
        for arm,node in p.JOBS:
            folder = p.OUT/f"{arm}-{node}"
            if not folder.exists():
                continue
            ident = p.job_identity(model,arm,node)
            b,jh = p.load(folder/"budget.json")
            clock,jah = p.load(folder/"callisto-budget.json")
            assert b["identity"]==ident and b["parent_sha256"]==bh
            assert clock["identity"]=={"legacy_job_sha256":jh,"job":ident} and clock["parent_sha256"]==ah
            found = sorted(folder.glob("slab-*.json"))
            assert found==[p.slab_path(folder,i) for i in range(len(found))]
            head = p.load(found[-1])[1] if found else jh
            old[folder.name] = {"count":len(found),"head_sha256":head,
                                "legacy_job_sha256":jh,"callisto_job_sha256":jah}
        p.publish(path,{"identity":identity,"interruption_name":stops[-1].name,
                        "interruption_sha256":sh,"old_jobs":old})
    h,hh = p.load(path)
    assert h["identity"]==identity
    stop,sh = p.load(p.OUT/h["interruption_name"])
    assert sh==h["interruption_sha256"] and stop["continuation_sha256"]==ah
    for folder_name,record in h["old_jobs"].items():
        folder = p.OUT/folder_name
        jh = p.load(folder/"budget.json")[1]
        assert jh==record["legacy_job_sha256"]
        assert p.load(folder/"callisto-budget.json")[1]==record["callisto_job_sha256"]
        n = record["count"]
        assert 0<=n<=p.SLABS
        head = p.load(p.slab_path(folder,n-1))[1] if n else jh
        assert head==record["head_sha256"]
    return h,hh


def fiber(job, model,bh,act,ah):
    signal.signal(signal.SIGTERM,p.terminate)
    c.WORKERS = WORKERS
    arm,node = job
    folder = p.OUT/f"{arm}-{node}"
    with p.writer(folder):
        try:
            c.run_job(model,bh,act,ah,arm,node)
        except KeyboardInterrupt:
            raise SystemExit(130) from None
        except Exception as e:
            p.publish(folder/"callisto-parallel-failure.json",
                      {"arm":arm,"node":node,"continuation_sha256":ah,"wall_ns":time.time_ns(),
                       "reason":str(e) or type(e).__name__,"traceback":traceback.format_exc()})
            raise


def schedule(jobs,target,args,deadline):
    """Keep at most FIBERS independent supervisor processes live."""
    todo = deque(jobs)
    ctx = mp.get_context("spawn")
    live = {}
    try:
        while live or todo:
            while len(live)<FIBERS and todo:
                p.remaining(deadline)
                job = todo.popleft()
                child = ctx.Process(target=target,args=(job,*args),name=f"fiber-{job[0]}-{job[1]}")
                child.start()
                live[child.sentinel] = (job,child)
                print(f"Scheduled {job[0]}/{job[1]} (supervisor PID {child.pid})",flush=True)
            done = wait(live,timeout=p.remaining(deadline))
            if not done:
                raise TimeoutError("Registered Callisto batch wall-clock deadline reached.")
            for fd in done:
                job,child = live.pop(fd)
                child.join()
                status = child.exitcode
                child.close()
                if status!=0:
                    raise RuntimeError(f"Fiber {job[0]}/{job[1]} exited with status {status}")
                print(f"Finished {job[0]}/{job[1]}",flush=True)
    finally:
        for _,child in live.values():
            if child.is_alive():
                child.terminate()
        for _,child in live.values():
            child.join()
            child.close()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    group = ap.add_mutually_exclusive_group(required=True)
    group.add_argument("--preflight",action="store_true")
    group.add_argument("--run-all",action="store_true")
    group.add_argument("--verify",action="store_true")
    args = ap.parse_args()
    model,bh,act,ah = upstream()
    if args.preflight:
        p.remaining(act["deadline_ns"])
        print(f"Parallel preflight: {FIBERS} fibers × {WORKERS} workers; Callisto batch {ah}",flush=True)
        return
    if args.verify:
        _,hh = handoff(model,bh,ah,False)
        result,ph = p.load(p.OUT/"packet.json")
        links = c.audit_callisto_links(model,ah,bh)
        assert result==p.packet_from_disk(p.OUT,model,bh)
        assert p.load(p.OUT/"callisto-completion.json")[0]=={
            "continuation_sha256":ah,"packet_sha256":ph,"jobs":links}
        assert p.load(p.OUT/"callisto-parallel-completion.json")[0]=={
            "handoff_sha256":hh,"packet_sha256":ph}
        print("Parallel provenance, slab replays and all 514 packet scores reproduced.",flush=True)
        return
    signal.signal(signal.SIGTERM,p.terminate)
    with p.writer(p.OUT):
        if any((p.OUT/n).exists() for n in ("packet.json","terminal.json","callisto-terminal.json")):
            raise RuntimeError("Run already has a sealed terminal record or packet verdict.")
        h,hh = handoff(model,bh,ah,True)
        print(f"Callisto parallel handoff {hh}: {h['old_jobs']}",flush=True)
        print(f"Fixed clock; scheduling up to {FIBERS} fibers with {WORKERS} workers each",flush=True)
        try:
            schedule(p.JOBS,fiber,(model,bh,act,ah),act["deadline_ns"])
            links = c.audit_callisto_links(model,ah,bh)
            result = p.packet_from_disk(p.OUT,model,bh,act["deadline_ns"])
            p.remaining(act["deadline_ns"])
            ph = p.digest(p.canonical(result))
            receipts = {"callisto-completion.json":{"continuation_sha256":ah,"packet_sha256":ph,"jobs":links},
                        "callisto-parallel-completion.json":{"handoff_sha256":hh,"packet_sha256":ph}}
            for name,receipt in receipts.items():
                path = p.OUT/name
                if path.exists():
                    assert p.load(path)[0]==receipt
                else:
                    p.publish(path,receipt)
            assert p.publish(p.OUT/"packet.json",result)==ph
            print(f"Packet verdict: {result['verdict']} ({ph})",flush=True)
        except KeyboardInterrupt:
            t = time.time_ns()
            p.publish(p.OUT/f"callisto-parallel-interruption-{t}.json",
                      {"wall_ns":t,"handoff_sha256":hh,"verdict":"interrupted; keep prefixes"})
            raise
        except Exception as e:
            p.publish(p.OUT/"callisto-terminal.json",{"wall_ns":time.time_ns(),"continuation_sha256":ah,
                      "handoff_sha256":hh,"verdict":"inconclusive","reason":str(e) or type(e).__name__,
                      "traceback":traceback.format_exc()})
            raise


if __name__=="__main__":
    main()
