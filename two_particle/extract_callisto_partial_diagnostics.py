"""Read-only slim diagnostics from a checksum-verified snapshot of Callisto."""

from datetime import datetime, timezone
from fractions import Fraction as Q
import json

from two_particle import run_molecular_pair_callisto_48h as ext


p = ext.p
TERMS = ("scored","launch","evolution","jumps","projector")
NUMERIC = ("slab_generator_error_upper_eV","slab_connection_error_upper",
           "max_mechanical_error_upper_eV","max_projector_error_upper")


def extract():
    model,bh,act,ah,hh = ext.upstream()
    extend,eh = ext.extension(model,bh,ah,hh,False)
    fibers = {}
    sums = {arm:[Q(0)]*257 for arm in p.ARMS}
    coverage = {arm:[0]*257 for arm in p.ARMS}
    for arm,node in p.JOBS:
        name = f"{arm}/{node}"
        folder = p.OUT/f"{arm}-{node}"
        files = sorted(folder.glob("slab-*.json"))
        item = {"scores":[],"slabs":[]}
        fibers[name] = item
        if not files:
            continue
        assert files==[p.slab_path(folder,j) for j in range(len(files))] and len(files)<=64
        ident = p.job_identity(model,arm,node)
        legacy,lh = p.load(folder/"budget.json")
        prod,ph = p.load(folder/"callisto-budget.json")
        assert legacy["identity"]==ident and legacy["parent_sha256"]==bh
        assert prod["identity"]=={"legacy_job_sha256":lh,"job":ident} and prod["parent_sha256"]==ah
        old = extend["prefixes"].get(folder.name,{}).get("count",0)
        qh = None
        prev,prev_time,prev_phase = lh,None,None
        for i,source in enumerate(files):
            slab,h = p.load(source)
            assert slab["header"]==p.header(ident,i,prev,lh)
            prev = h
            if "callisto_job_budget_sha256" in slab:
                assert slab["callisto_job_budget_sha256"]==ph
            else:
                assert (arm,node)==("nominal",0) and i<ext.c.PREFIX
            if i>=old:
                if qh is None:
                    _,_,_,qh = ext.effective_clock(folder,ident,bh,ah,eh,False)
                assert slab["callisto_extended_job_budget_sha256"]==qh
                phase = "callisto-48h"
            else:
                assert "callisto_extended_job_budget_sha256" not in slab
                phase = "callisto-16h" if "callisto_job_budget_sha256" in slab else "laptop"
            now = source.stat().st_mtime_ns
            dt = (now-prev_time)/1e9 if prev_phase==phase and now>=prev_time else None
            prev_time,prev_phase = now,phase
            g = slab["generator"]
            assert g["passes"]
            item["slabs"].append({"i":i,"sha256":h,"phase":phase,"published_ns":now,
                                  "seconds_since_previous_seal":dt,**{k:g[k] for k in NUMERIC}})
            for row in slab["evolution"]["scores"]:
                j = row["j"]
                assert j==len(item["scores"]) and 0<=j<=256
                amps = {k:Q(row["amplitude_terms_upper"][k]) for k in TERMS}
                assert min(amps.values())>=0 and set(row["amplitude_terms_upper"])==set(TERMS)
                a = sum(amps.values())
                assert a==Q(row["amplitude_upper"])
                item["scores"].append({"j":j,"terms_upper":{k:str(v) for k,v in amps.items()},
                                       "amplitude_upper":str(a),"probability_upper_exact":str(a*a)})
                sums[arm][j] += a*a/4
                coverage[arm][j] += 1
        assert len(item["scores"])==1+4*len(files)
    partial = {arm:[{"j":j,"available_fibers":n,"sum_upper_exact":str(sums[arm][j]),
                     "gate_fraction_exact":str(sums[arm][j]/p.CAP)} for j,n in enumerate(coverage[arm])]
               for arm in p.ARMS}
    return {"schema":"callisto-partial-diagnostics/1","scope":"Read-only sealed prefixes, not a certificate verdict.",
            "evidence":"Payload, predecessor and budget checks plus exact amplitude and packet arithmetic; no interval replay here.",
            "snapshot_utc":datetime.now(timezone.utc).isoformat(),"model":model,"batch_sha256":ah,
            "extension_sha256":eh,"gate":str(p.CAP),"fibers":fibers,"partial":partial}


if __name__=="__main__":
    print(json.dumps(extract(),indent=2,allow_nan=False))
