"""No-fit ambient κ-Cl Mori comparison. Run from the project root with -m."""

import argparse
from collections import Counter
import csv
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import re
from subprocess import run
from tempfile import TemporaryDirectory

import numpy as np

from audit_geometry import CORE, OPS, PROJECT, check_donor, load_cod, positions, transform


SOURCES = {
    "extdhg3.f": "20f0718ca3d37ee38ce8795ab634d31e5fcc6710aa17ea53f9f92c8b971e0473",
    "scalg.f": "f7ad7a77a26f37a7c3c240bd43b4e726e593185b5988e42b5adb19a2dda97816",
    "extdh.dat": "4d0a161350de021c6b10b0269bdca66248ad9d32783f0f1d5cebf86d262ce9ae",
}
DIR = PROJECT / "ambient_cooling"
BASIS = ((0, (0, 0, 0)), (4, (1, 0, 1)), (1, (1, 0, -1)), (5, (1, 0, 1)))
SEEDS = {"b1": (0, 1, 0, 0), "b2": (0, 1, 0, -1),
         "short": (0, 2, 0, 0), "long": (0, 3, 0, 0)}
SELF = [(i, i, 0, 0) for i in range(4)]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def records():
    with (PROJECT / "data/structures_manifest.csv").open() as handle:
        return {t: load_cod(int(r["cod_id"]), t, r["sha256"])
                for r in csv.DictReader(handle) if r["cod_id"]
                for t in [int(r["temperature_k_reported"].split("(")[0])]}


def shift(a, c):
    return np.array([a, 0, c])


def reverse(edge):
    i, j, a, c = edge
    return j, i, -a, -c


def pair_graph(geometry, cell):
    return pair_graph_from_sulfur(positions(geometry, CORE[:8]), cell)


def pair_graph_from_sulfur(fractional_sulfur, cell):
    sulfur = np.array([transform(fractional_sulfur, x) for x in BASIS])

    def locate(sites):
        for i, ref in enumerate(sulfur):
            offset = np.round(sites[0] - ref[0]).astype(int)
            if offset[1] == 0 and np.max(abs(sites - ref - offset)) < 1e-10:
                return i, offset
        raise ValueError("Image left the specified four-molecule layer.")

    graph = {}
    for name, (i, j, a, c) in SEEDS.items():
        for op, _ in BASIS:
            x, r = locate(transform(sulfur[i], (op, (0, 0, 0))))
            y, s = locate(transform(sulfur[j] + shift(a, c), (op, (0, 0, 0))))
            d = s - r
            edge = (x, y, int(d[0]), int(d[2]))
            for e in (edge, reverse(edge)):
                require(e not in graph or graph[e] == name, "Bond orbits overlap.")
                graph[e] = name
    require(Counter(graph.values()) == {"b1": 4, "b2": 4, "short": 8, "long": 8},
            "Unexpected bond multiplicities.")

    distances = {}
    for i, j in product(range(4), repeat=2):
        for a, c in product(range(-2, 3), repeat=2):
            e = i, j, a, c
            if e not in SELF:
                differences = (sulfur[j, :, None] + shift(a, c) - sulfur[i, None, :]) * cell
                distances[e] = np.linalg.norm(differences, axis=-1).min()
    # Bound all images outside the enumeration using the sulfur coordinate range.
    require(np.min((3 - np.ptp(sulfur, axis=(0, 1))[[0, 2]]) * cell[[0, 2]]) > 4,
            "Translation search does not bound the 4 Å shell.")
    require({e for e, d in distances.items() if d < 4} == graph.keys(),
            "Symmetry orbits and independent S···S shell differ.")
    return graph


def donor(geometry, branch):
    split = "C9B" in geometry.sites
    require(branch in ("A", "B") and (split or branch == "A"), "No such CIF conformer.")
    ends = ("C7", "C8", "C9" + branch, "C10" + branch) if split else tuple(
        f"C{i}" if f"C{i}" in geometry.sites else f"C{i}A" for i in (7, 8, 9, 10))
    heavy = CORE + ends
    check_donor(geometry, heavy)
    other = "1" if branch == "B" else "2"
    hydrogens = tuple(k for k, s in geometry.sites.items()
                      if s.element == "H" and s.flags[3] != other)
    require(len(hydrogens) == 8, "Incorrect count of occupied/configured H sites.")
    return positions(geometry, heavy + hydrogens)


def compile_backend(src, directory, f2c, libf2c, cutoffs=(10, 16)):
    for name, digest in SOURCES.items():
        require(sha256((src / name).read_bytes()).hexdigest() == digest, f"Wrong revision of {name}.")
    out = []
    builds = [("extdh", "extdhg3.f", None)]
    builds.extend((f"scal{c if c is not None else '_all'}", "scalg.f", c) for c in cutoffs)
    for name, filename, cutoff in builds:
        code = (src / filename).read_bytes().replace(b"\r\n", b"\n")
        if filename == "scalg.f" and cutoff != 10:
            old = b"IF(R.GT.10.0) GO TO 130"
            require(code.count(old) == 1, "SCAL cutoff line changed.")
            test = b"CONTINUE" if cutoff is None else f"IF(R.GT.{cutoff}.0) GO TO 130".encode()
            code = code.replace(old, test)
        fort = directory / f"{name}.f"
        fort.write_bytes(code)
        exe = directory / name
        if f2c:
            run([str(f2c), "-A", fort.name], cwd=directory, check=True, capture_output=True)
            run(["clang", "-O2", "-I", str(libf2c.parent), str(fort.with_suffix(".c")),
                 str(libf2c), "-lm", "-o", str(exe)], check=True, capture_output=True)
        else:
            run(["gfortran", "-std=legacy", "-O2", str(fort), "-o", str(exe)],
                check=True, capture_output=True)
        out.append(exe)
    return out


def ao_deck(src):
    # Transcribe nothing from the example crystal; copy just the pinned parameter block.
    lines = (src / "extdh.dat").read_text().splitlines()[30:42]
    deck = [""]
    for line in lines:
        row = line.split()
        if not row:
            deck.append("")
        elif row[0].isalpha():
            deck.append(f"{row[0]:>4}" + "".join(f"{int(x):4d}" for x in row[1:]))
        else:
            n, l, zeta, energy = row
            deck.append(f"{int(n):4d}{int(l):4d}  {float(zeta):10.5f}{float(energy):10.5f}")
    return "\n".join(deck) + "\n"


def fields(values, width, precision):
    parts = [f"{x:{width}.{precision}f}" for x in values]
    require(all(len(p) == width for p in parts), "Overflow in fixed-form input.")
    return "".join(parts) + "\n"


def decks(xyz, cell, ao, edges):
    atoms = "".join(f"{i:4d} " + fields(x, 10, 7)
                    for i, x in zip([1]*8 + [2]*10 + [3]*8, xyz, strict=True))
    cell_line = fields(cell, 10, 5)  # zero/blank angles mean orthorhombic
    params = f"{1.75:10.5f}{0.01:10.5f}{1:5d}\n"
    extdh = "   5   0   6   0   0\n  26   1\n" + cell_line + atoms + ao
    extdh += f"{0:5d}{48:5d}{0:5d}{10:5d}\n96.\n" + params + "   1\n   0\n"
    scal = "   5  99   6\n  26\n" + atoms + ao + params + cell_line
    for op, integer_shift in BASIS:
        signs, double_translation = OPS[op]
        scal += fields([*np.diag(signs).ravel(), *(np.array(double_translation)/2 + integer_shift)], 5, 1)
    scal += " 10.0\n  120    1   10\n"
    translations = [(0, 0), *sorted({e[2:] for e in edges} - {(0, 0)})]
    require(len(translations) < 10 and len(edges) < 30, "SCAL deck capacity exceeded.")
    for a, c in translations:
        scal += fields(shift(a, c), 5, 1)
    scal += " 10.0\n"
    for i, j, a, c in edges:
        scal += f"{translations.index((a, c))+1:5d}{i+1:5d}{j+1:5d} pair\n"
    return extdh, scal + "    0\n   0\n"


def check_homo(path, coefficients):
    table = np.array([r.split() for r in re.findall(
        r"(?m)^ +(?:47|48|49)(?: +[-.\d]+){4} *$", path.read_text())][:3], dtype=float)
    require(table.shape == (3, 5) and np.array_equal(table[:, 0], [47, 48, 49])
            and np.array_equal(table[:, -1], [2, 2, 0]), "EXTDH HOMO occupation check failed.")
    require("E ( 48 )" in coefficients and min(np.diff(table[:, 3])) > 0.01,
            "HOMO not isolated or not exported.")


def project(matrix_rows, transfers):
    matrices = {r: np.zeros((4, 4)) for r in {edge[2:] for edge in matrix_rows}}
    for (i, j, a, c), t in matrix_rows.items():
        matrices[a, c][i, j] = t
    iso = np.array([[0, transfers["b1"], 0, 0], [transfers["b1"], 0, 0, 0],
                    [0, 0, 0, transfers["b1"]], [0, 0, transfers["b1"], 0]])
    s = np.sign(transfers["b1"])
    P = np.array([[1, 0], [s, 0], [0, 1], [0, s]]) / np.sqrt(2)
    require(np.allclose(iso @ P, P * abs(transfers["b1"])), "Dimer eigenvectors invalid.")
    require(all(np.allclose(T, matrices[-a, -c].T) for (a, c), T in matrices.items()),
            "Molecular block Hermiticity failed.")
    reduced = {r: P.T @ matrix @ P for r, matrix in matrices.items()}
    require(all(np.allclose(T, reduced[-a, -c].T) for (a, c), T in reduced.items()),
            "Projected block Hermiticity failed.")
    diagonals = [T[0, 1] for T in reduced.values() if abs(T[0, 1]) > 1e-12]
    stack = np.diag(reduced[0, -1])
    require(len(diagonals) == 4 and np.allclose(diagonals, diagonals[0])
            and np.allclose(stack, stack[0]), "Projection broke layer equivalences.")
    require(abs(diagonals[0]) > 1e-12, "Projected diagonal hopping vanishes.")

    def as_rows(blocks):
        return [{"R_ac": r, "matrix_eV": np.round(M, 8).tolist()} for r, M in sorted(blocks.items())]

    return as_rows(matrices), as_rows(reduced), abs(stack[0] / diagonals[0])


def raw_overlaps(xyz, graph, cell, ao, engines, cwd, cutoffs):
    edges = SELF + sorted(graph)
    text, overlaps = decks(xyz, cell, ao, edges)
    (cwd / "extdh.dat").write_text(text)
    (cwd / "scal.dat").write_text(overlaps)
    extdh, *scal = engines
    run([str(extdh)], cwd=cwd, check=True, capture_output=True)
    check_homo(cwd / "extdh.out", (cwd / "fort.10").read_text())
    for cutoff, exe in zip(cutoffs, scal, strict=True):
        run([str(exe)], cwd=cwd, check=True, capture_output=True)
        data = (cwd / "scal.out").read_text()
        values = [float(s) for s in re.findall(r"(?m)^ S = +([-\d.E+]+)", data)]
        require(len(values) == len(edges) and "WARNING" not in data, "SCAL pair output incomplete.")
        require(max(abs(np.array(values[:4])-1)) < 5e-4, "Molecular orbital normalization failed.")
        raw = dict(zip(edges[4:], np.array(values[4:]) * -10, strict=True))
        require(max(abs(t-raw[reverse(e)]) for e, t in raw.items()) < 1e-5,
                "Reversed overlap differs.")
        groups = {name: [t for e, t in raw.items() if graph[e] == name] for name in SEEDS}
        require(max(np.ptp(x) for x in groups.values()) < 1e-5, "Pnma symmetry of overlaps failed.")
        # Group-average only numerical roundoff after the independent checks above.
        signed = {name: float(np.mean(group)) for name, group in groups.items()}
        yield cutoff, signed, values[:4]


def run_geometry(geometry, cell, branch, ao, engines, cwd):
    graph = pair_graph(geometry, cell)
    solutions = {}
    for cutoff, signed, _ in raw_overlaps(donor(geometry, branch), graph, cell,
                                          ao, engines, cwd, (10, 16)):
        r = abs(signed["b2"]) / (abs(signed["short"]) + abs(signed["long"]))
        molecular, dimers, projected_ratio = project({e: signed[name] for e, name in graph.items()}, signed)
        solutions[f"{cutoff}_bohr"] = {
            "signed_transfers_eV": {name: round(t, 8) for name, t in signed.items()},
            "ratio": round(r, 8),
            "projected_magnitude_ratio": round(float(projected_ratio), 8),
            "molecular_blocks": molecular, "projected_dimer_blocks": dimers,
        }
    return solutions


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_dir", type=Path)
    parser.add_argument("--f2c", type=Path, help="Alternative to the default gfortran build")
    parser.add_argument("--libf2c", type=Path, help="libf2c.a beside its f2c.h header")
    args = parser.parse_args()
    require(bool(args.f2c) == bool(args.libf2c), "Pass both f2c paths or neither.")
    src = args.source_dir.resolve()
    data = records()
    reference = data[298]
    out = []
    with TemporaryDirectory(prefix="kcl-mori-") as directory:
        root = Path(directory)
        engines = compile_backend(src, root, args.f2c.resolve() if args.f2c else None,
                                  args.libf2c.resolve() if args.libf2c else None)
        ao = ao_deck(src)
        for t, record in sorted(data.items()):
            for branch in ("A", "B") if t >= 200 else ("A",):
                entries = {}
                for name, geometry in (("measured", record), ("affine", reference)):
                    work = root / f"{t}_{branch}_{name}"
                    work.mkdir()
                    entries[name] = run_geometry(geometry, record.lengths, branch, ao, engines, work)
                require(t != 298 or entries["measured"] == entries["affine"],
                        "298 K reference-minus-self check failed.")
                out.append({"temperature_K": t, "conformer": "ordered" if t < 200 else branch,
                            **entries})
    print(json.dumps({"status": "independent model comparison, not Hiramatsu inputs",
                      "molecular_basis": ["A1", "A2", "B1", "B2"], "dimer_basis": ["A", "B"],
                      "source_sha256": SOURCES, "rows": out}, indent=2))


if __name__ == "__main__":
    main()
