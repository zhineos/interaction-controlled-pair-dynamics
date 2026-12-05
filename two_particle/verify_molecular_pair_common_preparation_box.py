"""Rescore the fixed 128² crossed follow-up without running a solver."""

import numpy as np
from scipy.integrate import cumulative_simpson

from two_particle import run_molecular_pair_common_preparation_box as box
from two_particle.plot_molecular_pair_manuscript import check_equal, record


def main():
    run = box.run
    run.verify_manifest(run.ROOT,box.LOCK)
    run.verify_manifest(box.OUT,box.OUT/"SHA256SUMS")
    previous = record(box.pilot.OUT/"results.json")
    new = record(box.OUT/"results.json")
    for prep,receive,sign in (("nominal","raw",1),("raw","nominal",-1)):
        key = f"{receive}_from_{prep}"
        verdict = new[prep]
        with np.load(box.OUT/f"{key}.npz",allow_pickle=False) as a:
            s,micro = a["micro_s"],a["micro_current"]
            x = cumulative_simpson(micro,x=s,initial=0.)[::box.pilot.REF//256]
            check_equal(x,a["x"])
            np.testing.assert_array_equal(a["s"],run.CLOCK)
            tr, part = a["trace"],a["component_metrics"]
            check_equal(part[:,0,2],tr[list(box.MONITOR),2])
            check_equal(part[:,0],part[:,1:].sum(axis=1))
            hist = a["radial"]
            np.testing.assert_allclose(hist.sum(axis=2),part[:,:,0],rtol=0.,atol=2e-11)
            h = hist[-1,2]
            mass, r2, outside_seam = part[-1,2]
            edges = a["radial_bins_A"]
            q = edges[np.searchsorted(np.cumsum(h),np.array([.5,.9])*mass)+1]
            # Quote upper edges of the quantile bins, not interpolated values.
            print(f"{prep} at s=1/8: group weight {part[-1,1,0]:.9g}; outside weight {mass:.9g}; "
                  f"outside conditional RMS {np.sqrt(r2/mass):.4f} Å; radial q50/q90 bin edges {q} Å; "
                  f"outside seam {outside_seam:.9g}, group seam {part[-1,1,2]:.9g}, "
                  f"seam interference {part[-1,3,2]:+.9g}")
            g = verdict["gates"]
            check_equal([tr[:,2].max(),run.maxabs(tr[:,0]-1)], [g["seam"],g["norm"]])
            check_equal(part[:,:,2],verdict["component_seams_at_diagnostics"])
        with np.load(box.pilot.OUT/f"{key}_U_64_2_4096_peierls.npz",allow_pickle=False) as old:
            check_equal(run.maxabs(x-old["x"]),verdict["allowance_terms"]["box"])
        native_path = box.pilot.free.ARMS[prep]/f"{prep}_c_0.20_n64.npz"
        with np.load(native_path,allow_pickle=False) as native:
            d = sign*(np.ptp(x)-np.ptp(native["4096_peierls_dense"]))
        native_allowance = previous["contrasts"][prep]["U"]["allowance_eV_A"]/2
        native_allowance -= previous["cases"][f"{receive}/{prep}"]["U"]["allowance"]
        b = sum(verdict["allowance_terms"].values())
        bt = 2*(b+native_allowance)
        check_equal([d,bt],[verdict["contrast_eV_A"],verdict["contrast_allowance_eV_A"]])
        p = (g["seam"]<1e-7 and g["norm"]<1e-9 and g["current_eV_A"]<1e-10
             and b<verdict["allowance_limit_eV_A"] and abs(d)>bt)
        assert p==verdict["cross_resolution_sign_passed"]
        print(f"{prep}: seam {g['seam']:.9g}, contrast {1e3*d:+.9f} meV Å, passed={p}")


if __name__=="__main__":
    main()
