"""Check version-pinned κ-Cl source records without constructing a DFT input."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import prod, sqrt
import json
from pathlib import Path
import shlex


ROOT = Path(__file__).resolve().parent / "data"
COD = {
    7234060: (100, "979a27d07b327c05a15369d7e31091a7cc3249b3e04c0978f3b7202c5d3e52b4"),
    7234061: (150, "3dccaf61f540cb8c1121e654d6aa93f7102a602bc42766dc409c7455b6c324b6"),
    7234062: (200, "969bb37d9a70554eb018d9d5ab8d656276a10f83b2233cbe8db27fbce404296e"),
    7234063: (250, "59969dedf3d7799ecfe10979c7df03c0ee409ce4f7301905643bd88b606ef324"),
    7234064: (298, "e66109d3840267d2966528167eeac57d1e24bc996288801f1fd8b0f0d13e1f8b"),
}

# Conventional Pnma (#62), origin as in the COD series. Each entry is
# (coordinate signs, translations in half-cell units).
OPS = (
    ((1, 1, 1), (0, 0, 0)),
    ((-1, -1, 1), (1, 0, 1)),
    ((1, -1, -1), (1, 1, 1)),
    ((-1, 1, -1), (0, 1, 0)),
    ((-1, -1, -1), (0, 0, 0)),
    ((1, 1, -1), (-1, 0, -1)),
    ((-1, 1, 1), (-1, -1, -1)),
    ((1, -1, 1), (0, -1, 0)),
)


def number(value):
    return Fraction(value.split("(", 1)[0])


def image(xyz, operation):
    signs, shifts = operation
    return tuple(s * p + Fraction(t, 2) for p, s, t in zip(xyz, signs, shifts))


def check_pressure_transcription():
    record = json.loads((ROOT / "schultz_1993_298k_029gpa.json").read_text())
    lengths = [number(value) for value in record["cell_lengths_angstrom_reported"]]
    volume = float(prod(lengths))
    atoms = record["atom_sites"]
    assert len(atoms) == 25 and len({a[0] for a in atoms}) == len(atoms)
    expanded = Counter()
    sulfurs = {}
    for label, element, x, y, z, _ in atoms:
        xyz = (number(x), number(y), number(z))
        positions = {tuple(t % 1 for t in image(xyz, op)) for op in OPS}
        expanded[element] += len(positions)
        if element == "S":
            sulfurs[label] = xyz

    # Heavy-atom count only. A missing H row is not an H atom with zero occupancy.
    assert expanded == {"C": 88, "Cl": 4, "Cu": 4, "N": 12, "S": 64}
    assert expanded["Cu"] == record["table_3_orthorhombic_z"]
    assert expanded["Cu"] != record["table_1_printed_z"]
    # Table 3 gives 3240.3(9); the product uses the rounded printed axes.
    assert abs(volume - float(number(record["table_3_same_cell_volume_angstrom3"]))) < 0.9
    print(f"Schultz 1993: {len(atoms)} unique heavy sites, {sum(expanded.values())} "
          f"heavy atoms per expanded cell; implied Z={expanded['Cu']}, V={volume:.3f} Å^3")

    # One asymmetric ET molecule contains all eight sulfur labels. Exclude
    # its untouched image when taking the shortest intermolecular distance.
    def intermolecular_distance(left, right):
        x, y = sulfurs[left], sulfurs[right]
        best = float("inf")
        for i, op in enumerate(OPS):
            y_image = image(y, op)
            for shift in product((-1, 0, 1), repeat=3):
                if i == 0 and shift == (0, 0, 0):
                    continue
                d2 = sum((l * (v - u + t))**2 for l, u, v, t
                         in zip(lengths, x, y_image, shift))
                best = min(best, sqrt(d2))
        return best

    # Compare against distances independently tabulated on p. 284, not
    # against numbers computed from this transcription.
    for left, right, reported in (("S(5)", "S(7)", 3.44), ("S(3)", "S(5)", 3.52),
                                  ("S(1)", "S(8)", 3.57)):
        distance = intermolecular_distance(left, right)
        assert abs(distance - reported) <= 0.011, (left, right, distance, reported)
        print(f"  {left}···{right}: {distance:.4f} Å (Table 4: {reported:.2f} Å)")


def check_cod():
    for entry, (temperature, digest) in COD.items():
        raw = (ROOT / "hiramatsu_2015_cod" / f"{entry}.cif").read_bytes()
        assert sha256(raw).hexdigest() == digest, entry
        lines = raw.decode().splitlines()
        tags = {}
        for line in lines:
            if line.startswith(("_cell_", "_diffrn_ambient_", "_chemical_formula_sum",
                                "_space_group_IT_number", "_journal_paper_doi")):
                fields = shlex.split(line)
                if len(fields) == 2:
                    tags[fields[0]] = fields[1]
        assert tags["_chemical_formula_sum"] == "C22 H16 Cl Cu N3 S16"
        assert tags["_journal_paper_doi"].lower() == "10.1039/c4tc01701c"
        assert tags["_space_group_IT_number"] == "62" and tags["_cell_formula_units_Z"] == "4"
        assert number(tags["_cell_measurement_temperature"]) == temperature
        assert number(tags["_diffrn_ambient_temperature"]) == temperature
        assert "_diffrn_ambient_pressure" not in tags

        header = lines.index("_atom_site_label")
        end_header = header
        while lines[end_header].startswith("_atom_site_"):
            end_header += 1
        occupancy = lines[header:end_header].index("_atom_site_occupancy")
        sites = []
        for line in lines[end_header:]:
            if line == "loop_" or not line.strip():
                break
            sites.append(shlex.split(line))
        partial = [row[0] for row in sites if number(row[occupancy]) < 1]
        print(f"COD {entry}: {temperature} K, Pnma, Z=4, {len(sites)} site rows, "
              f"{len(partial)} partially occupied (pressure unreported in CIF)")


if __name__ == "__main__":
    check_pressure_transcription()
    check_cod()
