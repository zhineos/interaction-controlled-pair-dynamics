"""Run the registered clean triangular benchmark in independent geometry batches."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
from time import perf_counter

import numpy as np
from threadpoolctl import threadpool_limits

from two_particle.square_dynamics import FIELDS
from two_particle.square_spectrum import require
from two_particle.triangular_dynamics import propagate, refinement, single_controls
from two_particle.triangular_spectrum import FIELD_ETAS, finite_check, open_check, scan


HERE=Path(__file__).resolve().parent
OUT=HERE.parent/"data"/"triangular_pair_dynamics"


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def manifest(d):
    (d/"SHA256SUMS").write_text("".join(f"{digest(p)}  {p.name}\n" for p in sorted(d.iterdir())
                                       if p.name!="SHA256SUMS"))


def verified(p):
    d={line.split("  ",1)[1]:line.split("  ",1)[0]
       for line in (p.parent/"SHA256SUMS").read_text().splitlines()}
    require(d.get(p.name)==digest(p),f"Changed archived input {p}.")
    return p


def preflight():
    out=OUT/"preflight"
    out.mkdir(parents=True)
    finite=finite_check()
    gauge=open_check()
    single=single_controls()
    bands,traces=scan()
    report={"finite":finite,"gauge":gauge,"single_electron":single,"bands":bands}
    (out/"summary.json").write_text(json.dumps(report,indent=1)+"\n")
    np.savez_compressed(out/"band_traces.npz",**traces)
    manifest(out)
    print("Triangular spectrum, open gauge and exact one-electron preflight passed.",flush=True)


def batch(eta):
    start=perf_counter()
    require(eta in FIELD_ETAS,"Unregistered field geometry.")
    checked=json.loads(verified(OUT/"preflight"/"summary.json").read_text())
    require(checked["bands"]["by_eta"][f"{eta:g}"]["uniform_gap_lower_bound"]>0,
            "No verified bound branch along the drive.")
    out=OUT/f"eta_{eta:g}"
    out.mkdir()

    def run(label, field, box, steps, diagonal=False):
        print(f"eta={eta:g}, {label}: starting L={box} with {steps} substeps",flush=True)
        row,time,data=propagate(eta,field,box,steps,diagonal)
        np.savez_compressed(out/f"{label}.npz",time=time,**{
            f"{name}_{k}":v for name,m in data.items() for k,v in m.items()})
        print(f"eta={eta:g}, {label}: finished",flush=True)
        return row,time,data

    rows={}
    for field in FIELDS:
        name=f"axial_{field:.2f}"
        base,time,traces=run(name,field,(48,288),4)
        rows[name]=base
        if abs(eta)==1. and field==.6:
            fine,t2,fine_traces=run(name+"_fine",field,(72,360),8)
            require(np.array_equal(time,t2),"Refinement sample times changed.")
            rows[name+"_fine"]=fine
            rows["refinement"]=refinement(traces,fine_traces)
    if eta==1.:
        rows["diagonal_0.60"]=run("diagonal_0.60",.6,(72,72),4,True)[0]
    (out/"summary.json").write_text(json.dumps(rows,indent=1)+"\n")
    manifest(out)
    print(f"eta={eta:g} batch completed in {perf_counter()-start:.1f}s.",flush=True)


def extend(eta):
    require(eta in (-1.,1.),"Only the two signed endpoints have a registered convergence follow-up.")
    parent=OUT/f"eta_{eta:g}"
    prior=json.loads(verified(parent/"summary.json").read_text())
    require(not prior["refinement"]["passes"],"The original size comparison already passed.")
    with np.load(verified(parent/"axial_0.60_fine.npz"),allow_pickle=False) as a:
        first_time=a["time"]
        first={k:{obs:a[f"{k}_{obs}"] for obs in ("survival","separation","displacement")
                  if f"{k}_{obs}" in a.files} for k in ("bound","separated","free")}
    dest=OUT/f"eta_{eta:g}_extension"
    dest.mkdir()
    notes,time,traces=propagate(eta,.6,(96,480),16)
    require(np.array_equal(first_time,time),"Follow-up sample times differ.")
    result=refinement(first,traces)
    (dest/"summary.json").write_text(json.dumps({"run":notes,"refinement_from_72x360":result},indent=1)+"\n")
    np.savez_compressed(dest/"axial_0.60.npz",time=time,**{
        f"{name}_{k}":v for name,m in traces.items() for k,v in m.items()})
    manifest(dest)
    print(f"eta={eta:g} bounded follow-up: {result}",flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage",choices=("preflight","dynamics","extend","report"))
    p.add_argument("--eta",type=float)
    args=p.parse_args()
    with threadpool_limits(limits=1):
        if args.stage=="preflight":
            preflight()
        elif args.stage=="dynamics":
            batch(args.eta)
        elif args.stage=="extend":
            extend(args.eta)
        else:
            from two_particle.plot_triangular_benchmark import report
            report()


if __name__=="__main__":
    main()
