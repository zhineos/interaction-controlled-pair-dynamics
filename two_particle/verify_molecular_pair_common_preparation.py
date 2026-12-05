"""Read-only pilot verifier: reintegrate checkpoints and rescore contrasts."""

from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_simpson

from two_particle import run_molecular_pair_common_preparation as pilot
from two_particle import plot_molecular_pair_manuscript as plots


def reintegrate(path, mode, prefix=""):
    with np.load(path,allow_pickle=False) as src:
        if mode == "U":
            s,j,x = (src[prefix+name] for name in ("micro_s","micro_current","dense" if prefix else "x"))
            score_s = src["score_s" if prefix else "s"]
        else:
            s,j,x,score_s = (src[name] for name in ("s","reduced_micro_current","reduced_D_eV_A","score_s"))
    stride = (len(s)-1)//256
    assert len(s)==len(j)==1+256*stride
    np.testing.assert_array_equal(s[::stride],score_s)
    y = cumulative_simpson(j,x=s,initial=0.)[::stride]
    plots.check_equal(y,x)
    return y


def main():
    run = pilot.run
    run.verify_manifest(run.ROOT,pilot.LOCK)
    run.verify_manifest(run.ROOT,Path(__file__).with_name("molecular_pair_common_preparation_recovery.sha256"))
    for p in (pilot.OUT,plots.QUENCH,plots.RUNS["nominal"],plots.RUNS["raw"]):
        run.verify_manifest(p,p/"SHA256SUMS")
    result = plots.record(pilot.OUT/"results.json")
    native_q = plots.record(plots.QUENCH/"results.json")["cases"]
    verdict = True
    for prep,receive,direction in (("nominal","raw",1),("raw","nominal",-1)):
        key = f"{receive}_from_{prep}"
        cases = result["cases"][f"{receive}/{prep}"]
        for mode,file in (("U","U_64_2_4096_peierls"),("0","0_reference")):
            row = result["contrasts"][prep][mode]
            x = reintegrate(pilot.OUT/f"{key}_{file}.npz",mode)
            if mode == "U":
                archive = plots.RUNS[prep]
                native = plots.record(archive/"results.json")["cases"]["c/0.20"]
                y = reintegrate(archive/f"{prep}_c_0.20_n64.npz",mode,"4096_peierls_")
                seams = []
                for n,order,steps,gauge in pilot.LEVELS:
                    with np.load(pilot.OUT/f"{key}_U_{n}_{order}_{steps}_{gauge}.npz",allow_pickle=False) as z:
                        seams.append(float(z["diagnostics"][:,4].max()))
                seam_passed = max(seams)<1e-7
                if not seam_passed:
                    assert not row["passed"] and not cases[mode]["passed"]
                print(f"{prep}: max retained-U seam {max(seams):.9g}, passed={seam_passed}")
            else:
                native = native_q[f"{prep}/c/0.20"]
                y = reintegrate(plots.QUENCH/f"{prep}_c_0.20_reference.npz",mode)
            contrast = direction*(np.ptp(x)-np.ptp(y))
            allowance = 2*(sum(cases[mode]["terms"].values())+native["allowance_eV_A"])
            plots.check_equal([np.ptp(x),np.ptp(y),contrast,allowance],
                [row[k] for k in ("crossed_excursion_eV_A","native_excursion_eV_A","contrast_eV_A","allowance_eV_A")])
            verdict &= row["passed"] and (contrast<0 if mode=="U" else contrast>0)
            print(f"{prep} {mode}: {contrast*1e3:+.9f} ± {allowance*1e3:.9f} meV Å; passed={row['passed']}")
    assert verdict==result["both_reversals_resolved"]
    print("Both common-preparation reversals qualified:",verdict)


if __name__=="__main__":
    main()
