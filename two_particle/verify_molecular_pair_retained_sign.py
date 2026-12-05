"""Read-only independent rational reduction of a completed retained-U certificate.

The frozen production replay still validates the continuous defect coefficients
and generator/projector reductions. This script does not import the production
numerical code or use its packet arithmetic.
"""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT/"two_particle"
REPORTS = ROOT/"reports/molecular_pair_spectral_robustness"
MODEL = ROOT/"manuscript/latex/frozen_model.json"
PROD = REPORTS/"four_band_production"
ARMS = ("nominal","raw")
CAP = Q("8.95e-7")
TERMS = ("scored","launch","evolution","jumps","projector")


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def hash_file(path):
    with path.open("rb") as f:
        return sha256_file(f)


def sha256_file(f):
    from hashlib import file_digest
    return file_digest(f,"sha256").hexdigest()


def manifest(name):
    path = BASE/(name+".sha256")
    for line in path.read_text().splitlines():
        h,p = line.split(maxsplit=1)
        require(hash_file(ROOT/p)==h,f"Manifest mismatch: {p}")
    return hash_file(path)


def document(path):
    return json.loads(path.read_text())


def load_record(path):
    obj = document(path)
    body = obj["payload"]
    raw = (json.dumps(body,sort_keys=True,separators=(",",":"),allow_nan=False)+"\n").encode()
    h = sha256(raw).hexdigest()
    require(set(obj)=={"sha256","payload"} and obj["sha256"]==h,f"Checksum: {path}")
    return body,h


def static_inputs():
    manifests = {n:manifest("molecular_pair_"+n) for n in
                 ("four_band_production_registration","wide_generator_pilot",
                  "static_certification_extension","static_certification_extension_registration",
                  "static_certification_pilot","static_certification_pilot_registration")}
    model = json.loads(MODEL.read_text(),parse_float=Q)
    u,lattice = Q(model["U_eV"]),Q(model["axes_A"]["c"])
    require((u,lattice)==(Q("2.36119564"),Q("8.4161")),"Frozen U or c length")
    scale = 500*lattice
    static = document(REPORTS/"static_interval_pilot.json")
    bounds = {}
    for arm in ARMS:
        hops = {(x["i"],x["j"],*x["R"]):Q(x["h_eV"][arm]) for x in model["hoppings"]}
        require(len(hops)==len(model["hoppings"])==24,"Hop table")
        require(all((i!=j or (r,t)!=(0,0)) and hops[j,i,-r,-t]==v
                    for (i,j,r,t),v in hops.items()),"Hermiticity or unexpected on-site hop")
        bounds[arm] = max(sum(abs(v) for (i,_,_,_),v in hops.items() if i==j) for j in range(4))
    b = max(bounds.values())
    gap = u-2*b
    require(gap>0 and b<=Q(".672047"),"Free edge")
    require({k:Q(v) for k,v in static["row_sum_eV_exact"].items()}==bounds
            and Q(static["free_to_four_poles_gap_eV_exact"])==gap,"Inconsistent static inputs")
    delta_frames = list(map(Q,static["infidelity_upper_per_node"]))
    delta = Q(static["weighted_infidelity_upper"])
    require(len(delta_frames)==4 and min(delta_frames)>=0 and
            sum(delta_frames)/4<=delta<=Q("6e-5"),"Preparation overlap gate")
    outside = document(REPORTS/"group_leakage_enclosure.json")["arms"]
    qnat = {}
    transfer = Q("5.364e-5")
    for arm in ARMS:
        d = Q(outside[arm]["D_upper_eV"])
        q = Q(outside[arm]["native_below_group_leakage_upper"])
        require(0<=d<=Q("1.38") and 0<=q<=Q("1e-7"),f"Outside-group gate {arm}")
        require((d/(8*gap))**2*q<=transfer**2,f"Projected Duhamel allowance {arm}")
        qnat[arm] = q
    full = document(REPORTS/"full_pole_enclosures.json")
    frames = full["frames"]
    require(set(frames)=={f"{a}/{j}/{k}" for a in ARMS for j in range(257) for k in range(4)},
            "Full pole grid")
    pole = {}
    for arm in ARMS:
        lower,upper = [],[]
        for j in range(257):
            row = []
            for k in range(4):
                f = frames[f"{arm}/{j}/{k}"]
                a,z,c = map(Q,f["test_energies_eV"])
                checks = f["levels_above_tests"]
                require(a>2*b and a<z and z-a<Q("4.000001e-8") and c-z>Q(".01999997")
                        and [x["count"] for x in checks]==[4,3,3]
                        and min(x["inertia_margin"] for x in checks)>0,
                        f"Pole isolation {arm}/{j}/{k}")
                row.append((a,z))
            lower.append(sum(a for a,_ in row)/4)
            upper.append(sum(z for _,z in row)/4)
        pole[arm] = (scale*max(0,max(lower)-min(upper)),scale*(max(upper)-min(lower)))
    bracket = (pole["raw"][0]-pole["nominal"][1],pole["raw"][1]-pole["nominal"][0])
    lo,hi = map(Q,full["pole_contrast_bounds_meV_A"])
    require(lo<=bracket[0]<=bracket[1]<=hi<=Q("-2.08"),"Pole contrast gate")
    cap_b = Q(".672047")
    sq,sh,sd = Q(".00031623"),Q(".001"),Q(".007746")
    require(sq**2>=Q("1e-7") and sh**2>=Q("1e-6") and sd**2>=Q("6e-5"),"Square-root caps")
    below_sum = Q("1e-7")+(sq+sd)**2
    above_sum = Q("1e-6")+(sh+sd)**2
    analytic = scale*((u+4*cap_b)*below_sum+2*cap_b*above_sum)
    require(analytic<Q("1.822"),"Registered excursion allowance")
    return {"manifests":manifests,"model_sha256":hash_file(MODEL),"outside":qnat,
            "overlap":delta,"duhamel":transfer,"pole":(lo,hi),
            "pole_independent":bracket,"analytic_allowance":analytic}


def vec(node):
    r,i = node["real"],node["imag"]
    require(len(r)==len(i)==4 and all(len(x)==1 for x in r+i),"Complex vector shape")
    return tuple((Q(a[0]),Q(b[0])) for a,b in zip(r,i,strict=True))


def normsq(v):
    return sum(a*a+b*b for a,b in v)


def sub(u,v):
    return tuple((a-c,b-d) for (a,b),(c,d) in zip(u,v,strict=True))


def endpoint(coeff):
    return tuple(tuple(sum(x[i][j] for x in coeff) for j in range(2)) for i in range(4))


def launch_check(launch,trial,ep):
    n = normsq(trial)
    radius = launch-Q("1.415")*ep
    require(n>0 and ep>=0 and radius>=0 and max(0,1-radius)**2<=n<=(1+radius)**2,
            "Launch deviation from unit norm")


def score_check(score,rank,state,launch,pdef,gdef,jump,j):
    require(score["j"]==rank["j"]==j and vec(score["dyadic_state"])==state,"Scored state")
    w = vec(rank["trial_vector"])
    ep = Q(rank["projector_error_upper"])
    nw,na = normsq(w),normsq(state)
    require(nw>0 and 0<=ep<Q("3e-7"),"Scored mechanical projector")
    re = sum(a*c+b*d for (a,b),(c,d) in zip(w,state,strict=True))
    im = sum(a*d-b*c for (a,b),(c,d) in zip(w,state,strict=True))
    raw2 = na-(re*re+im*im)/nw
    terms = {k:Q(v) for k,v in score["amplitude_terms_upper"].items()}
    require(set(terms)==set(TERMS) and min(terms.values())>=0,"Amplitude terms")
    require(terms["launch"]>=launch and terms["evolution"]>=pdef+gdef and terms["jumps"]>=jump,
            "Score drops a cumulative error")
    require(0<=raw2<=terms["scored"]**2 and ep**2*na<=terms["projector"]**2,
            "Normalized trial-projection or projector-error term")
    total = sum(terms.values())
    require(total==Q(score["amplitude_upper"]),"Fiber amplitude sum")
    return total


def reduce_job(folder,identity,batch_hash):
    budget,bh = load_record(folder/"budget.json")
    require(budget["kind"]=="job" and budget["identity"]==identity and budget["parent_sha256"]==batch_hash
            and budget["deadline_ns"]-budget["started_ns"]==8*3600*10**9,"Job budget")
    expected = [folder/f"slab-{i:02d}.json" for i in range(64)]
    require(sorted(folder.glob("slab-*.json"))==expected,"Completed 64-slab job required")
    scores = []
    pdef=gdef=jump=Q(0)
    prev,last = bh,None
    for i,path in enumerate(expected):
        slab,h = load_record(path)
        first = 4*i
        require(slab["header"]=={"identity":identity,"index":i,"s":[str(Q(first,2048)),str(Q(first+4,2048))],
                "predecessor_sha256":prev,"job_budget_sha256":bh},f"Slab linkage {path}")
        prev = h
        g,ev = slab["generator"],slab["evolution"]
        nodes = g["points"]
        require(g["passes"] and g["arm"]==identity["arm"] and g["node"]==identity["node"] and
                g["slab_s"]==slab["header"]["s"] and g["contour_nodes"]==96 and g["polynomial_degree"]==10 and
                [Q(x["s"]) for x in nodes]==[Q(first,2048)+Q(k,5120) for k in range(11)],"Generator coordinates")
        require(last is None or last==nodes[0],"Unshared generator endpoint")
        last = nodes[-1]
        require(len(g["scores"])==5 and len(ev["steps"])==16 and len(ev["scores"])==(5 if i==0 else 4),
                "Missing scores or microsteps")
        offset = int(i==0)
        if i==0:
            rank = g["scores"][0]
            state = vec(rank["trial_vector"])
            # Launch is computed once and must remain invariant throughout the chain.
            launch = Q(ev["end"]["launch"])
            launch_check(launch,state,Q(rank["projector_error_upper"]))
            scores.append(score_check(ev["scores"][0],rank,state,launch,pdef,gdef,jump,0))
        for k,step in enumerate(ev["steps"]):
            require(list(map(Q,step["s"]))==[Q(first,2048)+Q(k+d,8192) for d in (0,1)],
                    "Microstep coordinates")
            coeff = [vec(c) for c in step["coefficients"]]
            require(len(coeff)==17 and coeff[0]==state,"Microstep launch chain")
            state = vec(step["next_state"])
            pd,gd,jd = (Q(step[x]) for x in ("local_polynomial_defect","local_generator_defect","local_jump"))
            require(min(pd,gd,jd)>=0 and normsq(sub(endpoint(coeff),state))<=jd**2,"Local defect/jump allowance")
            pdef,gdef,jump = pdef+pd,gdef+gd,jump+jd
            if (k+1)%4==0:
                r = (k+1)//4
                scores.append(score_check(ev["scores"][r-1+offset],g["scores"][r],state,
                                          launch,pdef,gdef,jump,first+r))
        end = ev["end"]
        require(vec(end["dyadic_state"])==state and
                tuple(Q(end[x]) for x in ("launch","polynomial_defect","generator_defect","jumps"))
                ==(launch,pdef,gdef,jump),f"Checkpoint reset or endpoint inconsistency: {path}")
    require(len(scores)==257,"Fiber score count")
    return scores,prev


def compose(static,peaks):
    # Use an exact rational upper bound on sqrt of the registered reduced cap.
    root_cap = Q(".00094605")
    qnative = (root_cap+static["duhamel"])**2
    require(root_cap**2>=CAP and qnative<Q("1e-6"),"Native higher-rank transfer")
    require(set(peaks)==set(ARMS) and min(peaks.values())>=0,"Packet peak records")
    if max(peaks.values())>CAP:
        return {"verdict":"inconclusive: reduced packet gate not reached"}
    upper = static["pole"][1]+Q("1.822")
    require(upper<0,"Retained contrast interval does not prove negativity")
    return {"verdict":"certified negative retained-U raw-minus-nominal sampled excursion contrast",
            "native_higher_rank_upper":str(qnative),
            "contrast_upper_meV_A":{source:str(upper) for source in ARMS}}


def final_reduce(static,packet,packet_hash,batch,bh):
    m = packet["model"]
    require(m==batch["identity"] and batch["kind"]=="batch" and batch["parent_sha256"] is None and
            batch["deadline_ns"]-batch["started_ns"]==64*3600*10**9,"Batch identity")
    require(m["production_registration_sha256"]==static["manifests"]["four_band_production_registration"]
            and m["frozen_model_sha256"]==static["model_sha256"]
            and m["wide_pilot_manifest_sha256"]==static["manifests"]["wide_generator_pilot"]
            and m["static_manifest_sha256"]==static["manifests"]["static_certification_extension"]
            and m["relative_grid"]==[64,64] and m["score_denominator"]==2048
            and m["weights"]==["1/4"]*4 and m["field_direction"]=="c" and Q(m["field_eV"])==Q("0.0002"),
            "Production scope")
    require(Q(packet["gate"])==CAP and set(packet["arms"])==set(ARMS),"Packet gate")
    peaks = {}
    for arm in ARMS:
        fibers,heads = zip(*(reduce_job(PROD/f"{arm}-{k}",{"model":m,"arm":arm,"node":k},bh)
                             for k in range(4)),strict=True)
        rows = packet["arms"][arm]["scores"]
        require(len(rows)==257 and list(heads)==packet["arms"][arm]["job_heads"],"Packet provenance")
        probs = []
        for j,row in enumerate(rows):
            p = sum(f[j]**2 for f in fibers)/4
            require(row["j"]==j and Q(row["s"])==Q(j,2048) and Q(row["upper_exact"])==p and
                    p<=Q(row["probability_upper"]) and row["passes"]==(p<=CAP),"Packet exact reduction")
            probs.append(p)
        jmax = max(range(257),key=probs.__getitem__)
        peaks[arm] = probs[jmax]
        require(packet["arms"][arm]["max"]==rows[jmax]
                and packet["arms"][arm]["passes"]==(peaks[arm]<=CAP),"Packet maximum or verdict")
    require(packet["passes"]==all(p<=CAP for p in peaks.values()),"Batch gate")
    return {"packet_sha256":packet_hash,"batch_sha256":bh,"reduced_peaks":{a:str(q) for a,q in peaks.items()},
            "model_sha256":static["model_sha256"],"manifests":static["manifests"],
            "weighted_infidelity_upper":str(static["overlap"]),
            "native_outside_group_probability_upper":{a:str(q) for a,q in static["outside"].items()},
            "projected_duhamel_amplitude_upper":str(static["duhamel"]),
            "pole_contrast_upper_meV_A":str(static["pole"][1]),**compose(static,peaks)}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--static-only",action="store_true")
    ap.add_argument("--out",type=Path,help="Optional fresh path for final reduction JSON")
    args = ap.parse_args()
    if args.out is not None and (args.static_only or args.out.exists()):
        ap.error("--out requires final reduction and a fresh file")
    static = static_inputs()
    if args.static_only:
        print("Sealed static inputs and rational sign-transfer constants verified; no production data read.")
        print("Conditional exact upper endpoint (meV Å):",static["pole"][1]+Q("1.822"))
        return
    if not (PROD/"packet.json").is_file():
        ap.error("Completed packet verdict required; no live or partial production data read")
    require(not (PROD/"terminal.json").exists(),"Terminal failure present; no sign reduction")
    subprocess.run([sys.executable,"-B","-m","two_particle.run_molecular_pair_four_band_production","--verify"],
                   cwd=ROOT,check=True)
    packet,ph = load_record(PROD/"packet.json")
    batch,bh = load_record(PROD/"batch.json")
    result = final_reduce(static,packet,ph,batch,bh)
    text = json.dumps(result,indent=2,ensure_ascii=False)+"\n"
    if args.out is not None:
        with args.out.open("x") as f:
            f.write(text)
    print(text,end="")


if __name__=="__main__":
    main()
