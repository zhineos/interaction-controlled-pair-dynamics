"""Read-only endpoint preflight at s=0; optionally export the authenticated launch members."""

import argparse
from decimal import Decimal
from fractions import Fraction as Q
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED

import numpy as np

from two_particle import certify_molecular_pair_static_pilot as static
from two_particle import molecular_pair_quenched_endpoint as endpoint


def verified(path, digest):
    data = path.read_bytes()
    if sha256(data).hexdigest() != digest:
        raise ValueError(f"Digest mismatch: {path}")
    return data


def consistent(a, b):
    return all(np.all((x.l <= y.u) & (y.l <= x.u)) for x, y in ((a.r, b.r), (a.i, b.i)))


def kinetic(hops, tau, coords, grid):
    (plus,), _ = endpoint.hopping_polynomial(hops, tau, coords, grid, 64, Q(0), degree=0)
    minus = plus[endpoint.inversion(grid, 64)]
    eye = endpoint.C.pt(np.eye(4))
    tensor = (plus[:, :, None, :, None] * eye[None, None, :, None, :]
              + minus[:, None, :, None, :] * eye[None, :, None, :, None]).reshape(4096, 16, 16)
    return plus, tensor


def run():
    record = json.loads(verified(static.ROOT / "reports/molecular_pair_spectral_robustness/static_interval_pilot.json",
                                 "3c71f72341447795283724711aeed4a61ce9b6df11b2351a29aa79c1d5bc5a01"))
    model = json.loads(verified(static.MODEL, "48c51a63045b6992b5335617a3a7782cb0a35c675f3ed8f6afbf0fefba2f0b45"),
                       parse_float=Decimal)
    members, sources = {}, {}
    grid = np.indices((64, 64)).reshape(2, -1).T
    perm = endpoint.inversion(grid, 64)
    meta = {"scope": "Static launch preflight only; no time evolution.",
            "grid": "np.indices((64,64)).reshape(2,-1).T, unshifted (a,c)",
            "initial_axes": ["packet fiber", "relative momentum index", "plus orbital", "minus orbital"],
            "source_archives": record["source_preparations"], "launch": {}}
    for arm, source in record["source_preparations"].items():
        with ZipFile(BytesIO(verified(static.ROOT / source["file"], source["sha256"]))) as archive:
            for name in ("initial", "k", "weights"):
                members[f"{arm}/{name}.npy"] = archive.read(name + ".npy")
        initial, nodes, weights = (np.load(BytesIO(members[f"{arm}/{name}.npy"]), allow_pickle=False)
                                   for name in ("initial", "k", "weights"))
        if initial.shape != (4, 4096, 4, 4) or initial.dtype != np.complex128 or not np.isfinite(initial).all():
            raise ValueError(f"Invalid initial array: {arm}")
        if not np.array_equal(weights, [.25] * 4) or not np.array_equal(np.sign(nodes), [(-1,-1),(-1,1),(1,-1),(1,1)]):
            raise ValueError(f"Unexpected fiber metadata: {arm}")
        sources[arm] = initial
        for n in range(4):
            entry = record["frames"][f"{arm}/0/{n}"]["launch"]
            d, r, gap, norm = map(Q, (entry["normalized_vector_phase_distance_upper"], entry["residual_upper_eV"],
                                      entry["excluded_spectrum_distance_lower_eV"], entry["state_norm_bounds"][0]))
            if min(d, r, gap, norm) <= 0 or (d * norm * gap)**2 < 2*r**2:
                raise ValueError(f"Invalid launch radius: {arm}/{n}")
            radius = 4 * max(map(Q, record["row_sum_eV_exact"].values())) * d
            if radius >= Q("4.915e-12"):
                raise ValueError(f"Launch allowance exceeds reviewed bound: {arm}/{n}")
            meta["launch"][f"{arm}/{n}"] = {"phase_distance_upper_binary64": float(d),
                                            "launch_energy_radius_upper_eV_exact": str(radius)}
    for name in ("k", "weights"):
        if members[f"nominal/{name}.npy"] != members[f"raw/{name}.npy"]:
            raise ValueError(f"Different packet metadata: {name}")
    for arm in sources:
        hops = [(h["i"], h["j"], h["R"], Q(h["h_eV"][arm])) for h in model["hoppings"]]
        tau = [Q(row[1]) for row in model["tau_fractional_ac"]]
        for n in range(4):
            coords = [tuple(sorted(s*x for x in static.NODE)) for s in (-1 if n < 2 else 1, -1 if n%2 == 0 else 1)]
            reference = static.fourier(model["hoppings"], arm, n, 0)
            plus, tensor = kinetic(hops, tau, coords, grid)
            if not consistent(tensor, reference):
                raise ValueError(f"Static matrix mismatch: {arm}/{n}")
            if arm == "nominal" and n == 0 and consistent(kinetic(hops, tau, coords, grid-32)[1], reference):
                raise ValueError("Centered-grid negative control was not rejected.")
            for source, array in sources.items():
                w = endpoint.C.pt(array[n])
                x = w.reshape(4096, 16, 1)
                direct = (x.conj() * (reference @ x)).r.reshape(-1).sum0() / endpoint.squared_norm(w)
                lo, hi = endpoint.contraction(plus, endpoint.aligned_density(w, perm))
                if not (Q(float(direct.l)) <= hi and lo <= Q(float(direct.u))):
                    raise ValueError(f"Launch contraction mismatch: {source} -> {arm}/{n}")
    meta["checks"] = "8 reference kinetic matrices; centered-grid negative control; 16 static launch contractions"
    meta["member_sha256"] = {name: sha256(data).hexdigest() for name, data in members.items()}
    return members, meta


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--packet", type=Path, help="write a new launch-input zip after every check passes")
    args = parser.parse_args()
    members, meta = run()
    report = json.dumps(meta, indent=2) + "\n"
    if args.packet:
        with ZipFile(args.packet, "x", ZIP_DEFLATED) as packet:
            for name, data in members.items():
                packet.writestr(name, data)
            packet.writestr("metadata.json", report)
    print(report, end="")
