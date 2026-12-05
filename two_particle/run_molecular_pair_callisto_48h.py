"""Budget-only 48-hour extension of the frozen Callisto scheduler."""

import argparse
import multiprocessing as mp
import signal
import time
import traceback

from two_particle import run_molecular_pair_four_band_callisto_parallel as q


p,c = q.p,q.c
LOCK = p.BASE/"molecular_pair_callisto_48h_extension.sha256"
EXTENSION = "callisto-48h-extension.json"
JOB_CLOCK = "callisto-48h-budget.json"
JOB_HOURS = 48


def upstream():
    model,bh,act,ah = q.upstream()
    p.gen.ext.rob.run.verify_manifest(p.ROOT,LOCK)
    _,hh = q.handoff(model,bh,ah,False)
    return model,bh,act,ah,hh


def prefix_head(folder,legacy_hash):
    slabs = sorted(folder.glob("slab-*.json"))
    assert len(slabs)<=p.SLABS and slabs==[p.slab_path(folder,i) for i in range(len(slabs))]
    return len(slabs),p.load(slabs[-1])[1] if slabs else legacy_hash


def extension(model,bh,ah,hh,create):
    path = p.OUT/EXTENSION
    ident = {"registration_sha256":p.file_digest(LOCK),"batch_sha256":ah,"parallel_handoff_sha256":hh}
    if not path.exists():
        assert create
        stops = sorted(p.OUT.glob("callisto-parallel-interruption-*.json"))
        assert stops
        stop,sh = p.load(stops[-1])
        assert stop["handoff_sha256"]==hh and stop["verdict"]=="interrupted; keep prefixes"
        prefixes = {}
        for arm,node in p.JOBS:
            folder = p.OUT/f"{arm}-{node}"
            if not folder.exists():
                continue
            legacy,lh = p.load(folder/"budget.json")
            original,oh = p.load(folder/"callisto-budget.json")
            assert legacy["identity"]==p.job_identity(model,arm,node) and legacy["parent_sha256"]==bh
            assert original["parent_sha256"]==ah and original["identity"]["legacy_job_sha256"]==lh
            n,head = prefix_head(folder,lh)
            prefixes[folder.name] = {"original_job_sha256":lh,"original_callisto_job_sha256":oh,
                                    "count":n,"head_sha256":head}
        p.publish(path,{"identity":ident,"cutover_interruption_file":stops[-1].name,
                        "cutover_interruption_sha256":sh,"prefixes":prefixes,"job_hours":JOB_HOURS})
    item,eh = p.load(path)
    assert item["identity"]==ident and item["job_hours"]==JOB_HOURS
    stop,sh = p.load(p.OUT/item["cutover_interruption_file"])
    assert sh==item["cutover_interruption_sha256"] and stop["handoff_sha256"]==hh
    for name,old in item["prefixes"].items():
        folder = p.OUT/name
        assert p.load(folder/"budget.json")[1]==old["original_job_sha256"]
        assert p.load(folder/"callisto-budget.json")[1]==old["original_callisto_job_sha256"]
        n = old["count"]
        assert 0<=n<=p.SLABS
        head = p.load(p.slab_path(folder,n-1))[1] if n else old["original_job_sha256"]
        assert head==old["head_sha256"]
    return item,eh


def effective_clock(folder,ident,bh,ah,eh,create):
    if create:
        legacy,lh = p.get_budget(folder/"budget.json","job",ident,p.JOB_HOURS,bh)
        orig,oh = p.get_budget(folder/"callisto-budget.json","callisto-job",
                               {"legacy_job_sha256":lh,"job":ident},c.JOB_HOURS,ah)
    else:
        legacy,lh = p.load(folder/"budget.json")
        orig,oh = p.load(folder/"callisto-budget.json")
    assert legacy["parent_sha256"]==bh and legacy["identity"]==ident
    assert orig["parent_sha256"]==ah and orig["identity"]=={"legacy_job_sha256":lh,"job":ident}
    assert legacy["deadline_ns"]-legacy["started_ns"]==p.JOB_HOURS*3600*p.NS
    assert orig["deadline_ns"]-orig["started_ns"]==c.JOB_HOURS*3600*p.NS
    start = min(legacy["started_ns"],orig["started_ns"])
    record = {"job":ident,"original_job_sha256":lh,"original_callisto_job_sha256":oh,
              "extension_sha256":eh,"first_started_ns":start,"deadline_ns":start+JOB_HOURS*3600*p.NS}
    path = folder/JOB_CLOCK
    if not path.exists():
        assert create
        p.publish(path,record)
    actual,jh = p.load(path)
    assert actual==record
    return record["deadline_ns"],lh,oh,jh


def audit_extensions(model,bh,ah,ext,eh):
    clocks = {}
    for arm,node in p.JOBS:
        folder = p.OUT/f"{arm}-{node}"
        _,_,_,jh = effective_clock(folder,p.job_identity(model,arm,node),bh,ah,eh,False)
        old = ext["prefixes"].get(folder.name,{}).get("count",0)
        for i in range(p.SLABS):
            rec,_ = p.load(p.slab_path(folder,i))
            assert rec.get("callisto_extended_job_budget_sha256")== (jh if i>=old else None)
        clocks[f"{arm}/{node}"] = jh
    return clocks


def run_job(job,model,bh,act,ah,eh):
    arm,node = job
    signal.signal(signal.SIGTERM,p.terminate)
    folder = p.OUT/f"{arm}-{node}"
    with p.writer(folder):
        try:
            _run_job(model,bh,act,ah,eh,arm,node,folder)
        except KeyboardInterrupt:
            raise SystemExit(130) from None
        except Exception as e:
            p.publish(folder/"callisto-48h-failure.json",{"extension_sha256":eh,"arm":arm,"node":node,
                      "reason":str(e) or type(e).__name__,"traceback":traceback.format_exc()})
            raise


def _run_job(model,bh,act,ah,eh,arm,node,folder):
    ident = p.job_identity(model,arm,node)
    time_limit,lh,oh,jh = effective_clock(folder,ident,bh,ah,eh,True)
    deadline = min(time_limit,act["deadline_ns"])
    count,last,prev,_ = p.audit_prefix(folder,ident,lh)
    if count==p.SLABS:
        return
    p.remaining(deadline)
    p.configure(arm,node,count*p.WIDTH)
    print(f"Callisto 48h {arm}/{node}: continuing at slab {count}/{p.SLABS}",flush=True)
    # Identical work, bounds and checkpoint publication as the prior
    # Callisto run, with the later clock and its extra provenance key.
    with mp.get_context("spawn").Pool(q.WORKERS,initializer=p.configure,initargs=(arm,node,0)) as pool:
        for i in range(count,p.SLABS):
            p.wide.FIRST = i*p.WIDTH
            first = 0 if last is None else 1
            tail = pool.map_async(p.get_point,[(p.wide.FIRST,k) for k in range(first,p.gen.DEGREE+1)],
                                  chunksize=1).get(timeout=p.remaining(deadline))
            points = tail if last is None else [last["generator"]["points"][-1],*tail]
            data = p.wide.reduce(points)
            if not data["passes"]:
                p.publish(folder/"failed-generator.json",{"header":p.header(ident,i,prev,lh),
                                                         "generator":data})
                raise ArithmeticError(f"Frozen generator guard failed: {arm}/{node}, slab {i}")
            ev = p.evolve(i,data,None if last is None else last["evolution"]["end"])
            item = {"header":p.header(ident,i,prev,lh),"generator":data,"evolution":ev,
                    "callisto_job_budget_sha256":oh,"callisto_extended_job_budget_sha256":jh}
            p.remaining(deadline)
            prev = p.publish(p.slab_path(folder,i),item)
            last = item
            print(f"{arm}/{node}: sealed slab {i+1}/{p.SLABS} {prev}",flush=True)


def receipts(ah,hh,eh,ph,links,clocks):
    return {"callisto-completion.json":{"continuation_sha256":ah,"packet_sha256":ph,"jobs":links},
            "callisto-parallel-completion.json":{"handoff_sha256":hh,"packet_sha256":ph},
            "callisto-48h-completion.json":{"extension_sha256":eh,"packet_sha256":ph,"job_clocks":clocks}}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    group = ap.add_mutually_exclusive_group(required=True)
    group.add_argument("--preflight",action="store_true")
    group.add_argument("--run-all",action="store_true")
    group.add_argument("--verify",action="store_true")
    args = ap.parse_args()
    model,bh,act,ah,hh = upstream()
    if args.preflight:
        assert not any((p.OUT/n).exists() for n in ("packet.json","terminal.json","callisto-terminal.json"))
        p.remaining(act["deadline_ns"])
        print("48-hour clock registration verified; fixed original batch deadline.",flush=True)
        return
    if args.verify:
        ext,eh = extension(model,bh,ah,hh,False)
        clocks = audit_extensions(model,bh,ah,ext,eh)
        links = c.audit_callisto_links(model,ah,bh)
        result,ph = p.load(p.OUT/"packet.json")
        assert result==p.packet_from_disk(p.OUT,model,bh)
        for name,rec in receipts(ah,hh,eh,ph,links,clocks).items():
            assert p.load(p.OUT/name)[0]==rec
        print("Both clock ancestries, all residuals and 514 packet scores reproduced.",flush=True)
        return
    signal.signal(signal.SIGTERM,p.terminate)
    with p.writer(p.OUT):
        assert not any((p.OUT/n).exists() for n in ("packet.json","terminal.json","callisto-terminal.json"))
        ext,eh = extension(model,bh,ah,hh,True)
        print(f"Callisto 48-hour extension {eh}; preserved prefix counts "
              f"{ {k:v['count'] for k,v in ext['prefixes'].items()} }",flush=True)
        try:
            q.schedule(p.JOBS,run_job,(model,bh,act,ah,eh),act["deadline_ns"])
            clocks = audit_extensions(model,bh,ah,ext,eh)
            links = c.audit_callisto_links(model,ah,bh)
            result = p.packet_from_disk(p.OUT,model,bh,act["deadline_ns"])
            p.remaining(act["deadline_ns"])
            ph = p.digest(p.canonical(result))
            for name,rec in receipts(ah,hh,eh,ph,links,clocks).items():
                path = p.OUT/name
                if path.exists():
                    assert p.load(path)[0]==rec
                else:
                    p.publish(path,rec)
            assert p.publish(p.OUT/"packet.json",result)==ph
            print(f"Packet verdict: {result['verdict']} ({ph})",flush=True)
        except KeyboardInterrupt:
            t = time.time_ns()
            p.publish(p.OUT/f"callisto-48h-interruption-{t}.json",
                      {"wall_ns":t,"extension_sha256":eh,"verdict":"interrupted; keep prefixes"})
            raise
        except Exception as e:
            p.publish(p.OUT/"callisto-terminal.json",{"wall_ns":time.time_ns(),"extension_sha256":eh,
                      "verdict":"inconclusive","reason":str(e) or type(e).__name__,
                      "traceback":traceback.format_exc()})
            raise


if __name__=="__main__":
    main()
