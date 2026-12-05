"""Molecular U=0 endpoint, fail closed without an independently reviewed executable seal."""

import argparse
import base64
from concurrent.futures import ProcessPoolExecutor
from contextlib import contextmanager
from dataclasses import dataclass, replace
from decimal import Decimal
import fcntl
from fractions import Fraction as Q
from hashlib import file_digest, sha256
from importlib.metadata import distributions
from io import BytesIO
import json
import multiprocessing
import os
from pathlib import Path
import platform
import re
import shutil
import sys
import sysconfig
import time

import numpy as np
from threadpoolctl import threadpool_limits

from two_particle import check_quenched_endpoint_field as field
from two_particle import check_quenched_endpoint_launch as launch
from two_particle import molecular_pair_quenched_checkpoint as ck
from two_particle import molecular_pair_quenched_jobs as engine
from two_particle import molecular_pair_quenched_endpoint as k
from two_particle import verify_molecular_pair_quenched_endpoint as reducer
from two_particle.molecular_pair_quenched_dependencies import closure


ROOT = Path(__file__).resolve().parents[1]
SCOPE = "registered-physical"
REPORTS = "reports/molecular_pair_spectral_robustness"
RUN = REPORTS + "/quenched_endpoint_production"
# The first --verify must write this registered primary receipt; its verdict stands. Later replays
# are secondary, written elsewhere, and can never replace it (reviewer, 4 Dec 2026).
PRIMARY = REPORTS + "/quenched_endpoint_replay_primary.json"
RETAINED = REPORTS + "/retained_sign_reduction_20261201.json"
RETAINED_PACKET = REPORTS + "/four_band_production/packet.json"
PREFLIGHT = REPORTS + "/quenched_endpoint_launch_preflight_20261202.json"
PILOT = REPORTS + "/static_interval_pilot.json"
QUALIFICATION = REPORTS + "/quenched_endpoint_mac_synthetic_20261204b.json"
QUAL_CODE = REPORTS + "/quenched_endpoint_mac_synthetic_20261204b.sha256"
ENVIRONMENT = REPORTS + "/quenched_endpoint_mac_environment_20261204.json"
AP = "two_particle/"
REQUIREMENTS = AP+"molecular_pair_quenched_requirements.txt"
SEAL = AP+"molecular_pair_quenched_endpoint_registration.sha256"
EXECUTION = AP+"molecular_pair_quenched_endpoint_execution.json"
PROTOCOL = "MOLECULAR_PAIR_QUENCHED_ENDPOINT_PROTOCOL.md"
ENDPOINT_IMPLEMENTATION = AP+"molecular_pair_quenched_endpoint_implementation.sha256"
ENDPOINT_PROTOCOL = AP+"molecular_pair_quenched_endpoint_protocol.sha256"
REVIEW = "docs/reviewer/ENDPOINT_REVIEW_20261202.md"
MODEL = "manuscript/latex/frozen_model.json"
RUNNER = "two_particle/run_molecular_pair_quenched_endpoint.py"
QUALIFIER = "two_particle/qualify_molecular_pair_quenched_endpoint.py"
TEST = "two_particle/test_quenched_endpoint_runner.py"
RECHECK = "two_particle/recheck_quenched_endpoint_scores.py"
REQUIRED_INPUTS = {
    PROTOCOL:"d3611a73303969771e9107b606064cfad075898dc70a8d8bfb06ba0d2c816961",
    ENDPOINT_IMPLEMENTATION:"d7184238b6cad1b128be338f9fb6d1447956c9daa3eba26d054d676a85e68638",
    ENDPOINT_PROTOCOL:"b9448877fbfb286b0be0055c19f3b550b478a74b4a99e49e1c81a57adb405ae5",
    MODEL:"48c51a63045b6992b5335617a3a7782cb0a35c675f3ed8f6afbf0fefba2f0b45",
    RETAINED:"740bf443004de943ed177164031dd9e78c3a04578a74651b3fb5d99d716eebd5",
    RETAINED_PACKET:"b40528e1eaf47e51bfedf746eeb74177b7f05b3ed519d29eea479b318126b12c",
    PILOT:"3c71f72341447795283724711aeed4a61ce9b6df11b2351a29aa79c1d5bc5a01",
    PREFLIGHT:"8759423c9ba012b7293ab9718f20898f332960edfe4a4c9c6a22a53f9a9f70b0",
    AP+"check_quenched_endpoint_launch.py":"5f2d67f974407dbed607b9deb3d14b189f9bda696326e482add361c4bc6d348f",
}
BUDGETS = {"production_batch_s","production_job_s","replay_batch_s","replay_job_s"}
THREADS = ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS")
ALL_JOBS = [(a,i) for a in reducer.ARMS for i in range(4)]
NS = 10**9
REPORT_INTEGER_DIGITS = 65536


@contextmanager
def rational_io():
    """Keep long cross-fiber exact fractions; do not round them for JSON."""
    previous = sys.get_int_max_str_digits()
    sys.set_int_max_str_digits(REPORT_INTEGER_DIGITS)
    try:
        yield
    finally:
        sys.set_int_max_str_digits(previous)


def within(root,name):
    p = Path(name)
    if p.is_absolute() or ".." in p.parts or p.as_posix() != name:
        raise ValueError(f"Invalid manifest path: {name}")
    path = root/p
    if not path.resolve().is_relative_to(root.resolve()):
        raise ValueError("Manifest path escapes its execution tree.")
    return path


def manifest(blob,root):
    entries = {}
    for line in blob.decode("ascii").splitlines():
        digest, name = line.split("  ",1)
        if not re.fullmatch(r"[a-f0-9]{64}",digest) or name in entries:
            raise ValueError("Malformed executable seal.")
        if sha256(within(root,name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Manifest digest mismatch: {name}")
        entries[name] = digest
    return entries


@dataclass(frozen=True)
class Activation:
    digest: str
    budgets: dict
    minimum_free_bytes: int


def activation(root=ROOT):
    seal = root/SEAL
    if not seal.is_file() or not (root/EXECUTION).is_file():
        raise ValueError("Executable seal and authorization are absent; physical execution is disabled.")
    raw = seal.read_bytes()
    bound = manifest(raw,root)
    required = {*closure([RUNNER,QUALIFIER,TEST,RECHECK],root),EXECUTION,REQUIREMENTS,PREFLIGHT,
                REVIEW,QUALIFICATION,QUAL_CODE,ENVIRONMENT,
                "MOLECULAR_PAIR_QUENCHED_ENDPOINT_REGISTRATION.md",*REQUIRED_INPUTS}
    if not required <= set(bound):
        raise ValueError(f"Incomplete executable seal: {sorted(required-set(bound))}")
    if any(bound[name] != v for name,v in REQUIRED_INPUTS.items()):
        raise ValueError("A frozen protocol or input does not match the reviewed digest.")
    for locked in (ENDPOINT_IMPLEMENTATION,ENDPOINT_PROTOCOL):
        if not set(manifest((root/locked).read_bytes(),root)) <= set(bound):
            raise ValueError("All files referred to by the nested endpoint seals must be bound.")
    p = json.loads((root/PILOT).read_text())
    if any(bound.get(x["file"]) != x["sha256"] for x in p["source_preparations"].values()):
        raise ValueError("Original launch archives must be bound by their registered digests.")
    q = json.loads((root/EXECUTION).read_text())
    if (set(q) != {"schema","authorization","approval_receipt","budgets_seconds","minimum_free_bytes"}
            or q["schema"] != 1 or q["authorization"] != "physical-endpoint-authorized-after-independent-review"
            or q["approval_receipt"] not in bound or not q["approval_receipt"].startswith("docs/reviewer/")):
        raise ValueError("Explicit independently reviewed physical authorization is missing.")
    b = q["budgets_seconds"]
    if (not isinstance(b,dict) or set(b) != BUDGETS or any(type(v) is not int or v<=0 for v in b.values())
            or b["production_job_s"]>b["production_batch_s"] or b["replay_job_s"]>b["replay_batch_s"]
            or type(q["minimum_free_bytes"]) is not int or q["minimum_free_bytes"] < 9*2**30):
        raise ValueError("Invalid production/replay or storage budgets.")
    proof = json.loads((root/QUALIFICATION).read_text())
    qual_code = manifest((root/QUAL_CODE).read_bytes(),root)
    if (set(qual_code)!=set(closure([QUALIFIER],root)) or
            not set(qual_code)<=set(bound) or proof.get("builder_sha256")!=qual_code[QUALIFIER] or
            (proof.get("workers_each_phase"),proof.get("microsteps_per_worker"),proof.get("grid_side"))!=(4,64,64)):
        raise ValueError("The four-worker synthetic qualification is not bound to this code.")
    workers = [proof[label]["workers"] for label in ("production","replay")]
    if (any([r["worker"] for r in wave]!=list(range(4)) or len({r["pid"] for r in wave})!=4
            for wave in workers) or
            [r["last_digest"] for r in workers[0]] != [r["last_digest"] for r in workers[1]] or
            any(r["recovered_slabs"]!=1 or r["scored_source_records"]!=34 for r in workers[1]) or
            any(proof[label]["four_worker_overlap_s"]<=0 for label in ("production","replay"))):
        raise ValueError("Four complete concurrent synthetic slabs and their recovery are required.")
    retained = json.loads((root/RETAINED).read_text())
    if (retained["packet_sha256"] != json.loads((root/RETAINED_PACKET).read_text())["sha256"]
            or set(retained["contrast_upper_meV_A"]) != set(reducer.ARMS)
            or max(map(Q,retained["contrast_upper_meV_A"].values()))>=0):
        raise ValueError("Both certified retained signs are required.")
    return Activation(sha256(raw).hexdigest(),b,q["minimum_free_bytes"])


def environment(root=ROOT):
    # Registered host changed from Callisto (Linux x86_64; failed integrity qualification, 3 Dec 2026)
    # to the author's Mac (macOS arm64), pending independent review. The interpreter, ABI and every
    # distribution file are still pinned exactly by ENVIRONMENT below.
    if (platform.system(), platform.machine(), platform.python_version()) != ("Darwin","arm64","3.13.11"):
        raise ValueError("Requires the registered macOS arm64 host and CPython 3.13.11.")
    if not __debug__ or any(os.environ.get(key) != "1" for key in THREADS):
        raise ValueError("Use assertions and one numerical-library thread.")
    expected = dict(line.split("==") for line in (root/REQUIREMENTS).read_text().splitlines())
    installed = {d.metadata["Name"].lower().replace("_","-"):d for d in distributions()}
    if {a:b.version for a,b in installed.items()} != expected:
        raise ValueError("Installed distribution set differs from the sealed numerical environment.")
    headers = {"system":platform.system(),"machine":platform.machine(),"python":platform.python_version(),
               "soabi":sysconfig.get_config_var("SOABI"),"libc":list(platform.libc_ver()),
               "python_binary_sha256":sha256(Path(sys.executable).read_bytes()).hexdigest()}
    pins = json.loads((root/ENVIRONMENT).read_text())
    if any(pins.get(key)!=value for key,value in headers.items()) or set(pins["distributions"])!=set(installed):
        raise ValueError("Interpreter or numerical ABI does not match the reviewed environment.")
    for name,d in installed.items():
        record = {"version":d.version, "record_sha256":sha256(d.read_text("RECORD").encode()).hexdigest()}
        if record!=pins["distributions"][name]:
            raise ValueError(f"Distribution metadata changed: {name}")
        for path in d.files:
            if path.hash is not None:
                with d.locate_file(path).open("rb") as f:
                    check = base64.urlsafe_b64encode(file_digest(f,path.hash.mode).digest()).decode().rstrip("=")
                if check != path.hash.value:
                    raise ValueError(f"Distribution payload changed: {name}/{path}")


def authenticate_physical(root=ROOT):
    # This uses exactly the buffers that passed the archived-input preflight,
    # rather than re-opening unknown arrays after the check.
    members, meta = launch.run()
    if ck.canonical(meta) != ck.canonical(json.loads((root/PREFLIGHT).read_text())):
        raise ValueError("Authenticated launch metadata does not reproduce the sealed preflight.")
    model = json.loads((root/MODEL).read_text(),parse_float=Decimal)
    pilot = json.loads((root/PILOT).read_text(),parse_float=Decimal)
    sources = {a:np.load(BytesIO(members[f"{a}/initial.npy"]),allow_pickle=False) for a in reducer.ARMS}
    grid = np.indices((64,64)).reshape(2,-1).T
    perm = k.inversion(grid,64)
    density = [{a:k.aligned_density(k.C.pt(sources[a][i]),perm) for a in reducer.ARMS} for i in range(4)]
    tau = tuple(Q(x[1]) for x in model["tau_fractional_ac"])
    row_norm = {a:Q(pilot["row_sum_eV_exact"][a]) for a in reducer.ARMS}
    radii, jobs = {}, []
    for a,i in ALL_JOBS:
        # Float values in the JSON record are exact encoded binary64 upper bounds;
        # the same bound is serialized in the verified preflight metadata.
        radii[a,i] = Q(meta["launch"][f"{a}/{i}"]["phase_distance_upper_binary64"])
        hops = tuple((h["i"],h["j"],tuple(h["R"]),Q(h["h_eV"][a])) for h in model["hoppings"])
        actual = max(sum(abs(v) for p,_,_,v in hops if p==site) for site in range(len(tau)))
        if len(hops)!=24 or actual!=row_norm[a]:
            raise ValueError("Frozen receiving-arm row-sum bound mismatch.")
        node = tuple(tuple(sorted(s*x for x in launch.static.NODE)) for s in
                     (-1 if i<2 else 1,-1 if i%2==0 else 1))
        field.check(hops,tau,node,grid,64,negative_control=(a=="nominal" and i==0))
        jobs.append(engine.Job(a,i,SCOPE,"0"*64,64,hops,tau,node,density[i],16))
    return jobs,radii,row_norm,Q(model["axes_A"]["c"])


def load_json(path):
    raw = path.read_bytes()
    value = json.loads(raw)
    if not isinstance(value,dict) or ck.canonical(value)+b"\n" != raw:
        raise ValueError(f"Noncanonical execution record: {path.name}")
    return value


def fail(path,error,role=None):
    if not path.exists():
        ck.publish_json(path,{"status":"inconclusive","time_ns":time.time_ns(),"receipt_role":role,
                              "error":f"{type(error).__name__}: {error}"})


def receipt_role(report, root=ROOT):
    """Primary if the registered primary receipt does not exist yet; otherwise secondary only."""
    primary = (root/PRIMARY).resolve()
    if not primary.exists():
        if report.resolve() != primary:
            raise ValueError(f"The first replay must write the registered primary receipt {PRIMARY}.")
        return "primary"
    if report.resolve() == primary or "secondary" not in report.name:
        raise ValueError(f"A primary receipt already exists ({PRIMARY}); its verdict stands. "
                         "A later replay must use a fresh report whose name contains 'secondary'.")
    return "secondary"


def batch_record(act, clock, scope=SCOPE):
    return {"scope":scope,"seal_sha256":act.digest,"start_ns":clock,
            "deadline_ns":clock+act.budgets["production_batch_s"]*NS}


def load_batch(out,act,scope):
    batch = load_json(out/"batch.json")
    if batch != batch_record(act,batch["start_ns"],scope) or not 0 < batch["start_ns"] <= time.time_ns():
        raise ValueError("Batch clock does not match this activation.")
    return batch


def select_job(job,where,batch,act,*,start):
    def clock_at(t):
        return {"job":[job.arm,job.fiber],"batch":ck.digest(batch),"start_ns":t,
                "deadline_ns":min(t+act.budgets["production_job_s"]*NS,batch["deadline_ns"])}
    path = where/"clock.json"
    if start and not path.exists():
        if list(where.glob("slab-*.bin")):
            raise ValueError("Sealed slabs without their original clock.")
        engine.expired(batch["deadline_ns"])
        ck.publish_json(path,clock_at(time.time_ns()))
    clock = load_json(path)
    if (clock != clock_at(clock["start_ns"])
            or not batch["start_ns"] <= clock["start_ns"] < clock["deadline_ns"]
            or clock["start_ns"]>time.time_ns()):
        raise ValueError("Job clock does not derive from its original batch.")
    return replace(job,binding=ck.digest(clock)),clock


def validate_completion(receipt, job, clock, digest, total):
    if (set(receipt) != {"binding","last_digest","cumulative_allowances","finished_ns"}
            or receipt["binding"] != job.binding or receipt["last_digest"] != digest
            or not clock["start_ns"] <= receipt["finished_ns"] < clock["deadline_ns"]
            or receipt["finished_ns"] > time.time_ns()
            or receipt["cumulative_allowances"] != engine.tokens(total)):
        raise ValueError("Production completion receipt mismatch.")
    return receipt


def production_worker(spec,here,batch,act):
    if (here/"terminal.json").exists():
        raise ValueError("Inconclusive job is terminal.")
    try:
        job,clock = select_job(spec,here,batch,act,start=True)
        completion = here/"complete.json"
        if completion.exists():
            end = load_json(completion)
            # Completed jobs are replayed in the distinct --verify phase, not under
            # an expired production clock. The tail has to be present now.
            h,_,last = ck.read_slab(here/f"slab-{job.slabs-1:02d}.bin",job.shape)
            return validate_completion(end,job,clock,last,tuple(map(Q,h["cumulative_end"])))
        record = engine.produce(job,here,clock["deadline_ns"])
        engine.expired(clock["deadline_ns"])
        receipt = {"binding":job.binding,"last_digest":record["last_digest"],
                   "cumulative_allowances":record["cumulative_allowances"],"finished_ns":time.time_ns()}
        validate_completion(receipt,job,clock,record["last_digest"],
                            tuple(map(Q,record["cumulative_allowances"])))
        ck.publish_json(completion,receipt)
        return receipt
    except Exception as error:
        fail(here/"terminal.json",error)
        raise


def replay_worker(spec,here,batch,act,batch_deadline):
    if (here/"terminal.json").exists():
        raise ValueError("Terminal job cannot be replayed as complete.")
    deadline = min(time.time_ns()+act.budgets["replay_job_s"]*NS,batch_deadline)
    job,clock = select_job(spec,here,batch,act,start=False)
    _,digest,_,total,rows = engine.scan(job,here,semantic=True,complete=True,deadline_ns=deadline)
    return validate_completion(load_json(here/"complete.json"),job,clock,digest,total),rows


def pool(worker,spec,out,*args):
    rows = []
    with ProcessPoolExecutor(max_workers=4,mp_context=multiprocessing.get_context("fork")) as executor:
        # Fixed waves make the scheduling and budgets reviewable. A failed
        # wave does not queue the second receiving arm.
        for arm in reducer.ARMS:
            fs = [executor.submit(worker,j,out/f"{j.arm}-{j.fiber}",*args) for j in spec if j.arm==arm]
            rows.extend(f.result() for f in fs)
    return rows


def job_grid(spec):
    if [(j.arm,j.fiber) for j in spec]!=ALL_JOBS or len({(j.scope,j.slabs,j.slab_steps) for j in spec})!=1:
        raise ValueError("Eight jobs on one common scoring grid are required.")
    j = spec[0]
    return j.scope, 1+j.slabs*j.slab_steps//4


def produce(spec,out,act,resume):
    scope,_ = job_grid(spec)
    if resume:
        if not out.is_dir():
            raise ValueError("Resume requires an existing registered run.")
        if scope==SCOPE:
            credited = sum(min(j.slabs,len(list((out/f"{j.arm}-{j.fiber}").glob("slab-*.bin"))))
                           for j in spec)*64*2**20
            if shutil.disk_usage(out).free < act.minimum_free_bytes-credited:
                raise ValueError("Not enough space to resume with the registered write headroom.")
    else:
        if shutil.disk_usage(out.parent).free < act.minimum_free_bytes:
            raise ValueError("Not enough space for the registered run.")
        out.mkdir(mode=0o700)
    with (out/".writer.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        if (out/"terminal.json").exists() or (out/"production-complete.json").exists():
            raise ValueError("Run is already terminal; do not restart it.")
        if not resume:
            for a,i in ALL_JOBS:
                (out/f"{a}-{i}").mkdir(mode=0o700)
            ck.fsync_dir(out)
            ck.publish_json(out/"batch.json",batch_record(act,time.time_ns(),scope))
        try:
            batch = load_batch(out,act,scope)
            engine.expired(batch["deadline_ns"])
            results = pool(production_worker,spec,out,batch,act)
            engine.expired(batch["deadline_ns"])
            ck.publish_json(out/"production-complete.json",{"batch":ck.digest(batch),"jobs":results})
        except Exception as error:
            fail(out/"terminal.json",error)
            raise


def verify(spec,out,act,radii,row_norm,length):
    scope,samples = job_grid(spec)
    if (out/"terminal.json").exists():
        raise ValueError("Production was inconclusive.")
    batch = load_batch(out,act,scope)
    finished = load_json(out/"production-complete.json")
    deadline = time.time_ns()+act.budgets["replay_batch_s"]*NS
    results = pool(replay_worker,spec,out,batch,act,deadline)
    if finished != {"batch":ck.digest(batch),"jobs":[r for r,_ in results]}:
        raise ValueError("Batch production receipt did not reproduce.")
    rows = {key:value for _,fiber in results for key,value in fiber.items()}
    report = reducer.packet_reduction(rows,radii,row_norm,length=length,samples=samples)
    engine.expired(deadline)
    with rational_io():
        return render_report(scope,batch,act,samples,report,length,radii,row_norm,rows)


def render_report(scope,batch,act,samples,report,length,radii,row_norm,rows):
    return {"scope":scope,"batch":ck.digest(batch),"seal_sha256":act.digest,"scores_per_source_arm":samples,
            "status":"certified-positive-quenched-contrasts" if report["passes"] else "inconclusive",
            "c_length_A":str(length),"launch_phase_radii":{"/".join(map(str,key)):str(x) for key,x in radii.items()},
            "receiving_row_norm_eV":{a:str(x) for a,x in row_norm.items()},
            "fiber_score_inputs":{"/".join(map(str,key)):row for key,row in rows.items()},
            "packet_energy_intervals_eV":{"/".join(key):[engine.tokens(e) for e in v]
                                          for key,v in report["packet_energy_intervals_eV"].items()},
            "fiber_allowances":{"/".join(map(str,key)):{a:str(x) for a,x in v.items()}
                                for key,v in report["fiber_allowances"].items()},
            "excursion_meV_A":{"/".join(key):engine.tokens(v) for key,v in report["excursion_meV_A"].items()},
            "contrast_meV_A":{a:engine.tokens(v) for a,v in report["contrast_meV_A"].items()}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--produce",action="store_true")
    mode.add_argument("--verify",action="store_true")
    parser.add_argument("--resume",action="store_true")
    parser.add_argument("--report",type=Path,help="fresh file outside the run directory, required for --verify")
    args = parser.parse_args()
    out = ROOT/RUN
    if args.resume and not args.produce or args.verify != (args.report is not None):
        parser.error("Use --resume only with --produce and --report only with --verify.")
    if args.report and (args.report.exists() or args.report.resolve().is_relative_to(out.resolve())):
        parser.error("Replay report must be fresh and outside the production tree.")
    try:
        role = receipt_role(args.report) if args.verify else None
        act = activation()
        environment()
    except (ValueError,OSError) as exc:
        parser.exit(2,f"{exc}\n")
    with rational_io(), threadpool_limits(limits=1):
        try:
            spec,radii,row_norm,length = authenticate_physical()
            if args.produce:
                produce(spec,out,act,args.resume)
                print("All jobs complete; no sign has been reduced. Replay required.")
            else:
                report = verify(spec,out,act,radii,row_norm,length)
                report["receipt_role"] = role
                ck.publish_json(args.report,report)
                print(f'{report["status"]} ({role} receipt)')
                if report["status"] == "inconclusive":
                    sys.exit(1)
        except Exception as exc:
            if args.report is not None:
                fail(args.report,exc,role)
            parser.exit(1,f"Endpoint inconclusive: {exc}\n")


if __name__ == "__main__":
    main()
