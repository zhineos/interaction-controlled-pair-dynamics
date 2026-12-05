"""Checkpointed, residual-validated four-band production on the frozen finite grid."""

import argparse
from contextlib import contextmanager
import fcntl
from fractions import Fraction as Q
from hashlib import sha256
import json
import multiprocessing as mp
import os
from pathlib import Path
import signal
import sys
import tempfile
import time
import traceback

import numpy as np

from two_particle import certify_molecular_pair_wide_generator as wide
from two_particle import molecular_pair_four_band_defect as defect


gen, C = wide.gen, wide.C
ROOT, BASE = wide.ROOT, wide.BASE
LOCK = BASE/"molecular_pair_four_band_production_registration.sha256"
OUT = wide.REPORTS/"four_band_production"
SCHEMA = "molecular-pair-four-band-production/1"
ARMS = ("nominal","raw")
JOBS = tuple((arm,node) for arm in ARMS for node in range(4))
SLABS, WIDTH, STEPS, DEGREE, WORKERS = 64,4,16,16,3
DS = Q(WIDTH,2048*STEPS)
CAP = Q("8.95e-7")
BATCH_HOURS, JOB_HOURS = 64,8
MAX_RECORD = 512*1024
NS = 10**9
STATE_SHAPE, MAT_SHAPE = (4,1),(4,4)


def canonical(obj):
    return (json.dumps(obj,sort_keys=True,separators=(",",":"),allow_nan=False)+"\n").encode()


def digest(data):
    return sha256(data).hexdigest()


def file_digest(path):
    return digest(path.read_bytes())


def sync_directory(path):
    fd = os.open(path,os.O_RDONLY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


def publish(path, payload):
    """Atomically publish a self-checksumming record; never replace a record."""
    h = digest(canonical(payload))
    data = canonical({"sha256":h,"payload":payload})
    if len(data)>MAX_RECORD:
        raise ValueError(f"Record exceeds the registered byte cap: {path}")
    with tempfile.NamedTemporaryFile(dir=path.parent,prefix=".partial-",delete=False) as f:
        temp = Path(f.name)
        try:
            f.write(data)
            f.flush()
            os.fsync(f.fileno())
            os.link(temp,path)
        finally:
            temp.unlink()
    sync_directory(path.parent)
    return h


def load(path):
    if path.stat().st_size>MAX_RECORD:
        raise ValueError(f"Oversized record: {path}")
    rec = json.loads(path.read_bytes())
    h = digest(canonical(rec["payload"]))
    if set(rec)!={"payload","sha256"} or h!=rec["sha256"]:
        raise ValueError(f"Checksum mismatch: {path}")
    return rec["payload"],h


@contextmanager
def writer(folder):
    folder.mkdir(parents=True,exist_ok=True)
    with (folder/".writer.lock").open("a+b") as f:
        fcntl.flock(f.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
        yield


def upstream():
    if not __debug__:
        raise RuntimeError("Validated guards require Python without -O.")
    assert sys.version_info[:3]==(3,13,11)
    import threadpoolctl
    assert np.__version__=="2.3.1" and threadpoolctl.__version__=="3.6.0"
    for lock in (LOCK,BASE/"molecular_pair_wide_generator_pilot.sha256",
                 BASE/"molecular_pair_static_certification_pilot.sha256",
                 BASE/"molecular_pair_static_certification_pilot_registration.sha256"):
        gen.ext.rob.run.verify_manifest(ROOT,lock)
    wide.verify_inputs()
    return {
        "schema":SCHEMA,"production_registration_sha256":file_digest(LOCK),
        "wide_pilot_manifest_sha256":file_digest(BASE/"molecular_pair_wide_generator_pilot.sha256"),
        "static_manifest_sha256":file_digest(wide.STATIC),
        "frozen_model_sha256":file_digest(gen.iv.MODEL),
        "relative_grid":[64,64],"field_direction":"c","field_eV":"1/5000",
        "score_denominator":2048,"weights":["1/4"]*4,
    }


def job_identity(model, arm, node):
    return {"model":model,"arm":arm,"node":node}


def configure(arm, node, first):
    wide.ARM,wide.NODE,wide.FIRST = arm,node,first
    assert wide.WIDTH==WIDTH and gen.M==96 and gen.DEGREE==10
    wide.seed()


def get_point(task):
    first,index = task
    gen.J0 = first
    try:
        return gen.compute_point(index)
    except Exception as e:
        raise RuntimeError(f"Contour point failed: {gen.ARM}/{gen.NODE}, slab start {first}, node {index}") from e


def read_center(item, shape):
    out = wide.load_center(item)
    assert out.r.l.shape==out.i.l.shape==shape
    assert np.all(np.isfinite(out.r.l)) and np.all(np.isfinite(out.i.l))
    return out


def dyadic_upper(x):
    return Q(gen.out_hi(x))


def make_score(rank, state, launch, pol, pert, jumps):
    trial = read_center(rank["trial_vector"],STATE_SHAPE)
    terms = defect.score_amplitude(state,trial,launch,pol+pert,jumps,Q(rank["projector_error_upper"]))
    terms = tuple(dyadic_upper(x) for x in terms)
    return {"j":rank["j"],"dyadic_state":gen.record(state),
            "amplitude_terms_upper":{key:str(x) for key,x in zip(
                ("scored","launch","evolution","jumps","projector"),terms,strict=True)},
            "amplitude_upper":str(sum(terms))}


def evolve(slab, report, prior=None, stored=None):
    """Build or replay a slab from interval generator data; replay trusts no coefficients."""
    first = slab*WIDTH
    points, ranks = report["points"],report["scores"]
    assert [r["j"] for r in ranks]==list(range(first,first+WIDTH+1))
    assert (prior is None)==(slab==0)
    assert stored is None or len(stored["steps"])==STEPS
    hp = [read_center(row["generator_center"],MAT_SHAPE) for row in points]
    eg = Q(report["slab_generator_error_upper_eV"])
    assert 0<=eg<wide.TARGETS[0]
    scores = []
    if prior is None:
        state = read_center(ranks[0]["trial_vector"],STATE_SHAPE)
        launch = dyadic_upper(defect.native_launch_error(state,Q(ranks[0]["projector_error_upper"])))
        pol = pert = jumps = Q(0)
        scores.append(make_score(ranks[0],state,launch,pol,pert,jumps))
    else:
        state = read_center(prior["dyadic_state"],STATE_SHAPE)
        launch,pol,pert,jumps = (Q(prior[k]) for k in
            ("launch","polynomial_defect","generator_defect","jumps"))
        assert min(launch,pol,pert,jumps)>=0
    steps = []
    for k in range(STEPS):
        g = defect.restrict_generator(hp,Q(k,STEPS),Q(1,STEPS))
        rhs = defect.rhs_coefficients(g,DS)
        rec = None if stored is None else stored["steps"][k]
        if rec is None:
            coeffs = defect.candidate(rhs,state,DEGREE)
            nxt = None
        else:
            coeffs = [read_center(obj,STATE_SHAPE) for obj in rec["coefficients"]]
            assert len(coeffs)==DEGREE+1
            nxt = read_center(rec["next_state"],STATE_SHAPE)
        assert gen.record(coeffs[0])==gen.record(state)
        e,gerr = map(dyadic_upper,defect.defect_bounds(coeffs,rhs,DS,eg))
        state,jerr = defect.endpoint_and_jump(coeffs,nxt)
        jerr = dyadic_upper(jerr)
        pol,pert,jumps = pol+e,pert+gerr,jumps+jerr
        steps.append({
            "s":[str(Q(first,2048)+z*DS) for z in (k,k+1)],
            "coefficients":[gen.record(x) for x in coeffs],"next_state":gen.record(state),
            "local_polynomial_defect":str(e),"local_generator_defect":str(gerr),
            "local_jump":str(jerr),
        })
        if (k+1)%(STEPS//WIDTH)==0:
            scores.append(make_score(ranks[(k+1)//(STEPS//WIDTH)],state,launch,pol,pert,jumps))
    end = {"dyadic_state":gen.record(state),"launch":str(launch),"polynomial_defect":str(pol),
           "generator_defect":str(pert),"jumps":str(jumps)}
    return {"steps":steps,"scores":scores,"end":end}


def slab_path(folder, i):
    return folder/f"slab-{i:02d}.json"


def header(identity, index, predecessor, budget_hash):
    assert 0<=index<SLABS
    return {"identity":identity,"index":index,"s":[str(Q(WIDTH*i,2048)) for i in (index,index+1)],
            "predecessor_sha256":predecessor,"job_budget_sha256":budget_hash}


def audit_prefix(folder, identity, budget_hash):
    """Recompute all residuals and error sums, starting from the original launch."""
    arm,node = identity["arm"],identity["node"]
    found = sorted(folder.glob("slab-*.json"))
    assert len(found)<=SLABS and found==[slab_path(folder,i) for i in range(len(found))]
    last,prev,records = None,budget_hash,[]
    if found:
        configure(arm,node,0)
    for i,path in enumerate(found):
        wide.FIRST = i*WIDTH
        item,h = load(path)
        assert item["header"]==header(identity,i,prev,budget_hash)
        data = item["generator"]
        if last is not None:
            assert last["generator"]["points"][-1]==data["points"][0]
        assert wide.reduce(data["points"],trials=data["scores"])==data and data["passes"]
        calc = evolve(i,data,None if last is None else last["evolution"]["end"],item["evolution"])
        assert calc==item["evolution"]
        records.extend(calc["scores"])
        last,prev = item,h
    expected = list(range(1+WIDTH*len(found))) if found else []
    assert [p["j"] for p in records]==expected
    return len(found),last,prev,records


def remaining(deadline):
    dt = (deadline-time.time_ns())/NS
    if dt<=0:
        raise TimeoutError("Registered wall-clock deadline reached.")
    return dt


def get_budget(path, kind, identity, hours, parent=None):
    if not path.exists():
        start = time.time_ns()
        publish(path,{"kind":kind,"identity":identity,"parent_sha256":parent,
                      "started_ns":start,"deadline_ns":start+hours*3600*NS})
    b,h = load(path)
    assert b["kind"]==kind and b["identity"]==identity and b["parent_sha256"]==parent
    assert b["deadline_ns"]-b["started_ns"]==hours*3600*NS
    return b,h


def run_job(folder, model, arm, node, batch, batch_hash):
    identity = job_identity(model,arm,node)
    work = folder/f"{arm}-{node}"
    work.mkdir(exist_ok=True)
    budget,bh = get_budget(work/"budget.json","job",identity,JOB_HOURS,batch_hash)
    count,last,prev,_ = audit_prefix(work,identity,bh)
    if count==SLABS:
        return
    deadline = min(budget["deadline_ns"],batch["deadline_ns"])
    remaining(deadline)
    configure(arm,node,count*WIDTH)
    print(f"{arm}/{node}: resuming at slab {count}/{SLABS}",flush=True)
    # The spawn pool is bounded even on timeout: the context terminates
    # its workers, and no result is published after the registered deadline.
    with mp.get_context("spawn").Pool(WORKERS,initializer=configure,initargs=(arm,node,0)) as pool:
        for i in range(count,SLABS):
            wide.FIRST = i*WIDTH
            start = 0 if last is None else 1
            tail = pool.map_async(get_point,[(wide.FIRST,k) for k in range(start,gen.DEGREE+1)],
                                  chunksize=1).get(timeout=remaining(deadline))
            points = tail if last is None else [last["generator"]["points"][-1],*tail]
            data = wide.reduce(points)
            if not data["passes"]:
                publish(work/"failed-generator.json",{"header":header(identity,i,prev,bh),
                                                       "generator":data})
                raise ArithmeticError(f"Generator or scoring guard failed: {arm}/{node}, slab {i}")
            ev = evolve(i,data,None if last is None else last["evolution"]["end"])
            item = {"header":header(identity,i,prev,bh),"generator":data,"evolution":ev}
            remaining(deadline)
            prev = publish(slab_path(work,i),item)
            last = item
            print(f"{arm}/{node}: sealed slab {i+1}/{SLABS} {prev}",flush=True)


def assemble_packet(model, records, heads):
    arms = {}
    for arm in ARMS:
        rows = []
        for j in range(257):
            terms = [[Q(x) for x in records[(arm,k)][j]["amplitude_terms_upper"].values()]
                     for k in range(4)]
            p = defect.packet_probability_upper(terms)
            rows.append({"j":j,"s":str(Q(j,2048)),"upper_exact":str(p),
                         "probability_upper":gen.out_hi(p),"passes":p<=CAP})
        peak = max(rows,key=lambda x: Q(x["upper_exact"]))
        arms[arm] = {"scores":rows,"max":peak,"passes":all(r["passes"] for r in rows),
                     "job_heads":[heads[(arm,k)] for k in range(4)]}
    passed = all(a["passes"] for a in arms.values())
    return {"model":model,"gate":str(CAP),"arms":arms,"passes":passed,
            "verdict":"pass" if passed else "inconclusive: sufficient occupation gate not reached"}


def packet_from_disk(folder, model, batch_hash, deadline=None):
    records,heads = {},{}
    for arm,node in JOBS:
        if deadline is not None:
            remaining(deadline)
        folder_job = folder/f"{arm}-{node}"
        budget,bh = load(folder_job/"budget.json")
        ident = job_identity(model,arm,node)
        assert budget["identity"]==ident and budget["kind"]=="job" and budget["parent_sha256"]==batch_hash
        assert budget["deadline_ns"]-budget["started_ns"]==JOB_HOURS*3600*NS
        n,_,heads[(arm,node)],records[(arm,node)] = audit_prefix(folder_job,ident,bh)
        assert n==SLABS
    return assemble_packet(model,records,heads)


def terminate(_sig, _frame):
    raise KeyboardInterrupt("External termination")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--run-all",action="store_true")
    group.add_argument("--job",choices=[f"{a}/{k}" for a,k in JOBS])
    group.add_argument("--verify",action="store_true")
    args = parser.parse_args()
    model = upstream()
    if args.verify:
        b,bh = load(OUT/"batch.json")
        assert b["identity"]==model and b["kind"]=="batch" and b["parent_sha256"] is None
        assert b["deadline_ns"]-b["started_ns"]==BATCH_HOURS*3600*NS
        have,_ = load(OUT/"packet.json")
        assert have==packet_from_disk(OUT,model,bh)
        print("All checkpoint residuals and 514 packet scores reproduced.",flush=True)
        return
    signal.signal(signal.SIGTERM,terminate)
    with writer(OUT):
        if (OUT/"terminal.json").exists() or (OUT/"packet.json").exists():
            raise RuntimeError("Run already has a sealed terminal record or packet verdict.")
        b,bh = get_budget(OUT/"batch.json","batch",model,BATCH_HOURS)
        try:
            remaining(b["deadline_ns"])
            jobs = JOBS if args.run_all else [(args.job.split("/")[0],int(args.job.split("/")[1]))]
            for arm,node in jobs:
                remaining(b["deadline_ns"])
                run_job(OUT,model,arm,node,b,bh)
            if args.run_all:
                result = packet_from_disk(OUT,model,bh,b["deadline_ns"])
                remaining(b["deadline_ns"])
                h = publish(OUT/"packet.json",result)
                print(f"Packet verdict: {result['verdict']} ({h})",flush=True)
        except KeyboardInterrupt:
            t = time.time_ns()
            publish(OUT/f"interruption-{t}.json",{"wall_ns":t,"registration_sha256":
                    model["production_registration_sha256"],"verdict":"interrupted; keep prefix"})
            raise
        except Exception as e:
            publish(OUT/"terminal.json",{"registration_sha256":model["production_registration_sha256"],
                    "wall_ns":time.time_ns(),"verdict":"inconclusive","reason":str(e) or type(e).__name__,
                    "traceback":traceback.format_exc()})
            raise


if __name__=="__main__":
    main()
