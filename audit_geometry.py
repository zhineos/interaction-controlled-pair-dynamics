"""Reproduce the κ-Cl structure audit and geometry-only comparison (requires NumPy).

The simple CIF reader below is for the five hash-pinned COD files only.
No coordinates are interpolated in pressure or temperature.
"""

import csv
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
import re
import shlex

import numpy as np

from validate_structures import COD, OPS, ROOT, check_pressure_transcription, image, number


PROJECT = ROOT.parent
HIR_DOI = "10.1039/C4TC01701C"
# Manuscript crosswalk supplied by the user; the registration DOI and
# IsSupplementTo link for each record were checked independently in DataCite.
DEPOSITS = {
    100: (1016185, "10.5517/cc133f5t"),
    150: (1016186, "10.5517/cc133f6v"),
    200: (1016187, "10.5517/cc133f7w"),
    250: (1016188, "10.5517/cc133f8x"),
    298: (1016189, "10.5517/cc133f9y"),
}
CORE = tuple(f"{el}{i}" for el, n in (("S", 8), ("C", 6)) for i in range(1, n+1))
ENDS = ("C7", "C8", "C9", "C10")
DONOR = CORE + ENDS
EXPECTED_HEAVY = {"C": 88, "Cl": 4, "Cu": 4, "N": 12, "S": 64}
SHIFT_GRID = tuple(product(range(-2, 3), repeat=3))
CENTRAL = (0, (0, 0, 0))


def su(token):
    """CIF/printed crystallographic uncertainty in the last quoted digits."""
    match = re.fullmatch(r"(-?\d+(?:\.\d+)?)(?:\((\d+)\))?", token)
    value, uncertainty = match.groups()
    if uncertainty is None:
        return 0.0
    decimals = len(value.partition(".")[2])
    return float(Fraction(int(uncertainty), 10**decimals))


@dataclass(frozen=True)
class Site:
    label: str
    element: str
    frac: tuple
    occ: str
    flags: tuple
    u_iso: str

    @property
    def position(self):
        return tuple(map(number, self.frac))


@dataclass(frozen=True)
class Record:
    name: str
    source: str
    digest: str
    doi: str
    temperature: str
    cell: tuple
    sites: dict
    cod: int = 0

    @property
    def lengths(self):
        return np.array([float(number(x)) for x in self.cell])


def cif_layout(lines, anchor, prefix):
    start = lines.index(anchor)
    body = start
    while lines[body].startswith(prefix):
        body += 1
    rows = []
    for line in lines[body:]:
        if not line.strip() or line.strip() == "loop_":
            break
        fields = shlex.split(line)
        rows.append(dict(zip(lines[start:body], fields, strict=True)))
    return rows


def cif_op(text):
    parts = re.fullmatch(r"(-?x)([+-]1/2)?,\s*(-?y)([+-]1/2)?,\s*(-?z)([+-]1/2)?", text)
    terms = parts.groups()
    return (tuple(-1 if terms[i][0] == "-" else 1 for i in (0, 2, 4)),
            tuple(int(2 * Fraction(terms[i] or "0")) for i in (1, 3, 5)))


def load_cod(entry, temperature, digest):
    path = ROOT / "hiramatsu_2015_cod" / f"{entry}.cif"
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == digest, path
    lines = raw.decode().splitlines()
    tags = {}
    for line in lines:
        if line.startswith(("_cell_", "_diffrn_ambient_", "_database_", "_chemical_formula_sum",
                            "_space_group_IT_number", "_journal_paper_doi", "_refine_ls_hydrogen")):
            fields = shlex.split(line)
            if len(fields) == 2:
                tags[fields[0]] = fields[1]
    assert tags["_journal_paper_doi"].lower() == HIR_DOI.lower()
    assert tags["_chemical_formula_sum"] == "C22 H16 Cl Cu N3 S16"
    assert tags["_space_group_IT_number"] == "62" and tags["_cell_formula_units_Z"] == "4"
    assert all(number(tags[f"_cell_angle_{axis}"]) == 90 for axis in ("alpha", "beta", "gamma"))
    assert number(tags["_cell_measurement_temperature"]) == temperature
    assert tags["_cell_measurement_temperature"] == tags["_diffrn_ambient_temperature"]
    assert tags["_refine_ls_hydrogen_treatment"] == "constr"
    assert "_diffrn_ambient_pressure" not in tags
    assert not any("ccdc" in key.lower() for key in tags)
    ops = cif_layout(lines, "_symmetry_equiv_pos_as_xyz", "_symmetry_equiv_pos_as_xyz")
    assert {cif_op(row["_symmetry_equiv_pos_as_xyz"]) for row in ops} == set(OPS)
    fields = cif_layout(lines, "_atom_site_label", "_atom_site_")
    sites = {}
    for row in fields:
        def get(name):
            return row[f"_atom_site_{name}"]
        label = get("label")
        flags = tuple(get(f) for f in ("calc_flag", "refinement_flags", "disorder_assembly", "disorder_group"))
        sites[label] = Site(label, get("type_symbol"), tuple(get(f"fract_{a}") for a in "xyz"),
                            get("occupancy"), flags, get("U_iso_or_equiv"))
        if sites[label].element == "H":
            assert flags[0] == "calc" and flags[1] in ("R", "PR")
    assert len(sites) == len(fields)
    assert expanded_formula(sites.values()) == {**EXPECTED_HEAVY, "H": 64}
    groups = Counter(s.flags[3] for s in sites.values() if number(s.occ) < 1)
    assert groups == ({"1": 6, "2": 6} if temperature >= 200 else {})
    if groups:
        assert number(sites["C9A"].occ) + number(sites["C9B"].occ) == 1
        assert all(s.occ == sites["C9A" if s.flags[3] == "1" else "C9B"].occ
                   for s in sites.values() if number(s.occ) < 1)
    lengths = tuple(tags[f"_cell_length_{a}"] for a in "abc")
    return Record(f"COD {entry}", str(path.relative_to(PROJECT)), digest, HIR_DOI,
                  tags["_cell_measurement_temperature"], lengths, sites, entry)


def expanded_formula(sites):
    count = Counter()
    for s in sites:
        multiplicity = len({tuple(a % 1 for a in image(s.position, op)) for op in OPS})
        # Schultz has no occupancy column: count the listed heavy-atom model,
        # without inventing occupancies or hydrogen sites.
        count[s.element] += multiplicity * (number(s.occ) if s.occ else 1)
    return count


def load_schultz():
    path = ROOT / "schultz_1993_298k_029gpa.json"
    source = json.loads(path.read_text())
    scan = PROJECT / "papers/schultz-1993-pressure-diffraction.pdf"
    assert sha256(scan.read_bytes()).hexdigest() == source["scan_sha256"]
    sites = {}
    for label, element, x, y, z, u in source["atom_sites"]:
        key = label.replace("(", "").replace(")", "")
        sites[key] = Site(label, element, (x, y, z), "", ("",)*4, u)
    assert len(sites) == 25
    assert expanded_formula(sites.values()) == EXPECTED_HEAVY
    return Record("Schultz 1993 Table 2", str(path.relative_to(PROJECT)), sha256(path.read_bytes()).hexdigest(),
                  source["doi"], str(source["temperature_k"]), tuple(source["cell_lengths_angstrom_reported"]), sites)


def positions(record, labels):
    return np.array([record.sites[k].position for k in labels], dtype=float)


def donor_graph(record, keys):
    xyz = positions(record, keys) * record.lengths
    graph = {key: set() for key in keys}
    for i, j in combinations(range(len(keys)), 2):
        species = {record.sites[keys[i]].element, record.sites[keys[j]].element}
        distance = np.linalg.norm(xyz[i] - xyz[j])
        if distance < 2 and species != {"S"}:
            assert 1.20 < distance                 # broad covalent-connectivity check
            graph[keys[i]].add(keys[j])
            graph[keys[j]].add(keys[i])
    assert sum(map(len, graph.values())) == 42
    assert all(len(neighbors) == (3 if key in CORE[8:] else 2)
               for key, neighbors in graph.items())  # CSS for the core carbons, CS for each end carbon
    return graph


def isomorphisms(first, second, mapping=None):
    mapping = {} if mapping is None else mapping
    if len(mapping) == len(first):
        yield mapping
        return
    left = max((k for k in first if k not in mapping), key=lambda k: (len(first[k] & mapping.keys()), len(first[k])))
    for right, adj in second.items():
        if left[0] != right[0] or right in mapping.values() or len(adj) != len(first[left]):
            continue
        if all((a in first[left]) == (b in adj) for a, b in mapping.items()):
            yield from isomorphisms(first, second, {**mapping, left: right})


def transform(xyz, image_id):
    i, translation = image_id
    signs, halves = OPS[i]
    return xyz * signs + np.array(halves)/2 + translation


def alignment(reference, schultz):
    """Find a Pnma-compatible origin/axis transformation and donor label map."""
    a = donor_graph(schultz, DONOR)
    b = donor_graph(reference, CORE + ("C7", "C8", "C9A", "C10A"))
    p = positions(schultz, CORE)
    scored = []
    for mapping in isomorphisms(a, b):
        q = positions(reference, [mapping[k] for k in CORE])
        for signs in product((-1, 1), repeat=3):
            for half in product((0, .5), repeat=3):
                delta = p - q * signs - half
                shifts = np.rint(delta)
                # A single image for the entire molecule, never independently wrap atoms.
                if not np.all(shifts == shifts[0]):
                    continue
                score = np.linalg.norm((delta-shifts) * schultz.lengths) / np.sqrt(len(CORE))
                scored.append((score, mapping, np.array(signs), np.array(half)+shifts[0]))
    scored.sort(key=lambda row: row[0])
    best, mapping, signs, shift = scored[0]
    assert best < .2 and scored[1][0] > 1                 # reject ambiguous or unmatched donors
    for op_signs, half in OPS:
        conjugate = np.array(half)*signs/2 + shift*(1-np.array(op_signs))
        assert any(s == op_signs and np.allclose((conjugate-np.array(t)/2) % 1, 0) for s, t in OPS)

    # Independent anion setting check: each expected element matches a unique
    # asymmetric label in the periodic COD anion lattice, not a donor carbon.
    labels = ("Cu", "Cl", "N0", "N1", "N2", "C11", "C12")
    anion = ("Cu1", "Cl1", "N2", "N1", "N3", "C11", "C12")
    xyz = positions(reference, anion) * signs + shift
    matches = []
    for key, p in zip(labels, positions(schultz, labels), strict=True):
        candidates = []
        for i, q in enumerate(xyz):
            if schultz.sites[key].element != reference.sites[anion[i]].element:
                continue
            for op in range(len(OPS)):
                delta = p - transform(q, (op, (0, 0, 0)))
                d = np.linalg.norm((delta-np.rint(delta)) * schultz.lengths)
                candidates.append((d, i))
        d, i = min(candidates)
        matches.append((key, anion[i], d))
    assert tuple(right for _, right, _ in matches) == anion and max(d for _, _, d in matches) < .2
    print(f"Core mapping RMS {best:.5f} Å; runner-up {scored[1][0]:.3f} Å")
    print(f"COD to Schultz: signs={signs.tolist()}, shift={shift.tolist()}, atom map={mapping}")
    print(f"Anion setting check: {[(a, b, round(d, 4)) for a, b, d in matches]}")
    return mapping, signs, shift


def images():
    return [(i, shift) for i in range(len(OPS)) for shift in SHIFT_GRID if (i, shift) != CENTRAL]


def check_schultz_contacts(record):
    # Table 4, p. 284, measured-pressure column. Match the row labeled S1--S4
    # twice to *distinct* periodic images, not to the same pair twice.
    printed = [(1, 8, 3.57), (1, 4, 3.70), (1, 2, 3.71), (1, 4, 3.70), (2, 5, 3.58),
               (2, 3, 3.70), (2, 7, 3.73), (3, 5, 3.52), (3, 8, 3.73), (3, 4, 3.82),
               (4, 5, 3.96), (5, 7, 3.44), (5, 8, 3.68)]
    s = positions(record, CORE[:8])
    used = set()
    for a, b, expected in printed:
        residual, image_id = min(
            (abs(norm((transform(s[b-1], i)-s[a-1])*record.lengths)-expected), i)
            for i in images() if (a, b, i) not in used
        )
        assert residual < .01, (a, b, expected, residual)
        used.add((a, b, image_id))
    print("Schultz: all 13 Table 4 pressure S···S contacts reproduced to <0.01 Å")


def check_schultz_anion(record):
    # Check the labels and coordination of the dicyanamide chain in Fig. 5.
    # N2 of the adjacent periodic repeat bonds to Cu.
    labels = ("Cu", "Cl", "N0", "N1", "N2", "C11", "C12")
    expected = {"Cu": {"Cl", "N1", "N2"}, "Cl": {"Cu"}, "N0": {"C11", "C12"},
                "N1": {"C11", "Cu"}, "N2": {"C12", "Cu"}, "C11": {"N0", "N1"},
                "C12": {"N0", "N2"}}
    xyz = positions(record, labels)
    for label, left in zip(labels, xyz, strict=True):
        neighbors = []
        for image_id in (CENTRAL, *images()):
            for other, displacement in zip(labels, transform(xyz, image_id)-left, strict=True):
                length = norm(displacement*record.lengths)
                if 0 < length < 1e-7:
                    continue       # coincident mirror-plane special position
                lower, upper = (1.8, 2.22) if "Cu" in (label, other) else (1.04, 1.40)
                if lower < length < upper:
                    neighbors.append((other, round(length, 6)))
        assert len(set(neighbors)) == len(expected[label])
        assert {k for k, _ in neighbors} == expected[label]


def check_donor(record, keys):
    graph = donor_graph(record, keys)
    seen = set()
    stack = [keys[0]]
    while stack:
        key = stack.pop()
        if key not in seen:
            seen.add(key)
            stack.extend(graph[key] - seen)
    assert seen == set(keys)
    xyz = positions(record, keys)
    # Images of the unwrapped whole molecule must not introduce extra C/S bonds.
    for image_id in images():
        d = (transform(xyz, image_id)[None, :, :] - xyz[:, None, :]) * record.lengths
        assert np.linalg.norm(d, axis=2).min() > 2
    bonds = [(key, other, np.linalg.norm((xyz[i]-xyz[keys.index(other)]) * record.lengths))
             for i, key in enumerate(keys) for other in sorted(graph[key]) if key < other]
    if record.cod:
        hydrogens = [k for k, s in record.sites.items() if s.element == "H" and
                     (s.flags[3] != ("1" if "C9B" in keys else "2"))]
        # At 150 K the ordered end retains a group-1 flag with occupancy 1.
        assert len(hydrogens) == 8
        closest = np.linalg.norm((positions(record, hydrogens)[:, None, :] - xyz[None, :, :])
                                 * record.lengths, axis=2)
        # The least precise split-site carbon is printed to 0.001 fractional z.
        assert np.allclose(closest.min(axis=1), 1.0, atol=.006)
        assert Counter(keys[i] for i in closest.argmin(axis=1)) == {key: 2 for key in keys[-4:]}
    return bonds


def axis_values(record, frame=None, branch="A"):
    if frame is None:
        keys, signs, shift = DONOR, 1, 0
    else:
        mapping, signs, shift = frame
        keys = tuple(mapping[key] for key in DONOR)
        if branch == "B":
            keys = tuple(k.replace("9A", "9B").replace("10A", "10B") for k in keys)
    xyz = positions(record, keys) * signs + shift
    errors = [[su(val) for val in record.sites[key].frac] for key in keys]
    return np.r_[record.lengths, xyz.ravel()], np.r_[[su(x) for x in record.cell], np.ravel(errors)]


def state(values):
    return values[:3], values[3:].reshape(-1, 3)


def norm(x):
    return float(np.linalg.norm(x))


def torsion(xyz):
    a, b, c = np.diff(xyz, axis=0)
    n, m = np.cross(a, b), np.cross(b, c)
    return np.degrees(np.arctan2(np.dot(np.cross(n, m), b/norm(b)), np.dot(n, m)))


def rect_angle(a, b):
    return np.degrees(np.arctan2(norm(np.cross(a, b)), abs(np.dot(a, b))))


def metric_functions(reference):
    cell, p = state(reference)
    ncore = len(CORE)
    center = p[:ncore].mean(axis=0)
    candidates = images()
    def nearest_dimer(lengths, centroid):
        return min(candidates, key=lambda i: norm((transform(centroid, i)-centroid)*lengths))

    dimer = nearest_dimer(cell, center)
    # The closest neighbor is inversion-related, in the same conducting sheet.
    assert dimer == (4, (0, 1, 0))
    assert sorted(norm((transform(center, i)-center)*cell) for i in candidates)[1] > 5
    s = p[:8]
    intra = [i for i in candidates if abs(transform(center, i)[1]-center[1]) < .25]
    inter = [i for i in candidates if .25 < abs(transform(center, i)[1]-center[1]) < .75]

    def identify(lefts, rights, neighbors):
        def distance(candidate):
            l, r, i = candidate
            return norm((transform(s[r], i)-s[l])*cell)
        # Round at 10^-10 Å only to choose stably between symmetry-equivalent contacts.
        return min(product(lefts, rights, neighbors), key=lambda c: (round(distance(c), 10), c))

    contacts = {
        "dimer_S_contact": identify(range(8), range(8), [dimer]),
        "other_intralayer_S_contact": identify(range(8), range(8), [i for i in intra if i != dimer]),
        "interlayer_S_contact": identify(range(8), range(8), inter),
    }
    for a, b in ((5, 7), (3, 5), (1, 8)):
        contacts[f"S{a}_S{b}_contact"] = identify([a-1], [b-1], candidates)

    def coords(v):
        lengths, f = state(v)
        x = f*lengths
        core = x[:ncore]
        normal = np.linalg.svd(core-core.mean(axis=0), full_matrices=False)[2][-1]
        if normal[2] < 0:
            normal = -normal
        centroid = f[:ncore].mean(axis=0)
        along = (transform(centroid, dimer)-centroid)*lengths
        gap = abs(along @ normal)
        slip = norm(along-along.dot(normal)*normal)
        return lengths, f, x, normal, along, gap, slip

    labels = [
        ("a", "Å", "cell axis a"), ("b", "Å", "cell axis b"), ("c", "Å", "cell axis c"),
        ("ac", "Å²", "conducting-plane cell area"),
        ("layer_spacing", "Å", "b/2; two symmetry-related donor layers"),
        ("dimer_centroid_distance", "Å", "14-core-site centroid; inversion mate + (0,1,0)"),
        ("dimer_plane_spacing", "Å", "centroid displacement projected onto fitted core plane normal"),
        ("dimer_plane_slip", "Å", "centroid displacement projected into fitted core plane"),
        ("donor_plane_tilt", "deg", "acute fitted core-plane normal angle to b"),
        ("donor_plane_azimuth", "deg", "projection of c-positive fitted core normal, a toward c"),
        ("donor_long_axis_tilt", "deg", "angle to b of vector between outer S-pair midpoints"),
        ("ethylene_7_8_torsion", "deg", "S5-C7-C8-S6 signed; split end in warm COD structures"),
        ("ethylene_9_10_torsion", "deg", "S7-C9-C10-S8 signed"),
        ("ethylene_7_8_CC", "Å", "C7-C8; split end in warm COD structures"),
        ("ethylene_9_10_CC", "Å", "C9-C10"),
    ]
    for name, (i, j, (op, shift)) in contacts.items():
        labels.append((name, "Å", f"S{i+1} to S{j+1}; image op {op+1}, translation {shift}; selected at COD 298 K"))

    def metrics(v):
        lengths, f, x, normal, along, gap, slip = coords(v)
        a, b, c = lengths
        long_axis = x[[6, 7]].mean(axis=0)-x[[4, 5]].mean(axis=0)
        values = [a, b, c, a*c, b/2, norm(along), gap, slip,
                  rect_angle(normal, [0, 1, 0]), np.degrees(np.arctan2(normal[2], normal[0])),
                  rect_angle(long_axis, [0, 1, 0]), torsion(x[[4, 14, 15, 5]]),
                  torsion(x[[6, 16, 17, 7]]), norm(x[14]-x[15]), norm(x[16]-x[17])]
        values.extend(norm((transform(f[j], op)-f[i])*lengths) for i, j, op in contacts.values())
        return np.array(values)

    def check_dimer(values):
        lengths, f = state(values)
        assert nearest_dimer(lengths, f[:ncore].mean(axis=0)) == dimer

    return labels, metrics, check_dimer


def comparison(reference, other, frame, labels, evaluate, base_branch="A", target_branch="A"):
    p, sp = axis_values(reference, frame, base_branch)
    q, sq = axis_values(other, frame if other.cod else None, target_branch)
    def diffs(left, right):
        source = evaluate(left)
        target = evaluate(right)
        affine = evaluate(np.r_[right[:3], left[3:]])
        rows = np.stack((source, target, affine, target-source, affine-source, target-affine))
        # Shortest signed angular difference; current nominal differences are
        # well inside ±180°, away from the discontinuity of this convention.
        angular = [i for i, (_, unit, _) in enumerate(labels) if unit == "deg"]
        rows[3:, angular] = (rows[3:, angular]+180) % 360-180
        return rows

    central = diffs(p, q)
    derivatives = []
    # Each original independent site/cell parameter is perturbed once.
    # Reuse it for every symmetry mate and in both terms of target−affine.
    for i, uncertainty in enumerate(np.r_[sp, sq]):
        if uncertainty == 0:
            continue
        step = np.zeros(p.size + q.size)
        step[i] = uncertainty/10
        hi = diffs(p+step[:p.size], q+step[p.size:])
        lo = diffs(p-step[:p.size], q-step[p.size:])
        derivatives.append((hi-lo)*5)
    jac = np.array(derivatives)
    diagonal = np.sqrt((jac**2).sum(axis=0))
    l1 = abs(jac).sum(axis=0)

    def branch(rec, name):
        if not rec.cod:
            return "table2_single_site_model"
        k = "C9"+name
        return f"{name}:{rec.sites[k].occ}"

    for i, (metric, units, definition) in enumerate(labels):
        # Compare the alternate conformer only for its own terminal metrics.
        if "B" in (base_branch, target_branch) and not metric.startswith("ethylene_7_8_"):
            continue
        values = dict(zip(("reference", "target", "affine_target", "delta", "affine_delta", "nonaffine_delta"),
                          (f"{value:.8g}" for value in central[:, i]), strict=True))
        yield {"reference_source": reference.source, "target_source": other.source,
               "reference_branch": branch(reference, base_branch), "target_branch": branch(other, target_branch),
               "branch_status": ("alternate-reference sensitivity; not a tracked B site"
                                 if base_branch == "B" and target_branch != "B" else
                                 "fixed reported branches; Schultz has no occupancy model"
                                 if not other.cod else "matched refined branch"),
               "contrast": "cooling" if other.cod else "warm_pressure_cross_study",
               "metric": metric, "unit": units, "definition": definition, **values,
               "delta_diag_su": f"{diagonal[3, i]:.6g}", "delta_l1_sensitivity": f"{l1[3, i]:.6g}",
               "nonaffine_diag_su": f"{diagonal[5, i]:.6g}", "nonaffine_l1_sensitivity": f"{l1[5, i]:.6g}"}


def manifest(record):
    ccdc, doi = DEPOSITS[int(number(record.temperature))] if record.cod else ("", "")
    count = expanded_formula(record.sites.values())
    sites = list(record.sites.values())
    return {
        "record": record.name, "source": record.source, "sha256": record.digest, "publication_doi": record.doi,
        "cod_id": record.cod or "", "ccdc_id": ccdc, "ccdc_doi": doi,
        "crosswalk": "publication+temperature; CIF has no CCDC ID; original not compared" if record.cod else "not an author CIF",
        "nominal_formula": "C22 H16 Cl Cu N3 S16", "isotope_status": (
            "H labels, no D sites; H geometrically constrained" if record.cod else "nominal ET; H not tabulated"),
        "temperature_k_reported": record.temperature, "pressure_gpa_reported": "" if record.cod else "0.29(5)",
        "pressure_context": "ambient per publication crosswalk; not tagged in CIF" if record.cod else "mineral oil; ruby; 2 crystals",
        **{f"{k}_angstrom_reported": v for k, v in zip("abc", record.cell, strict=True)},
        "alpha_deg": 90, "beta_deg": 90, "gamma_deg": 90, "space_group": "Pnma", "it_number": 62,
        "z_reconstructed": 4, "asymmetric_site_rows": len(sites),
        "expanded_occupancy_counts": " ".join(f"{k}:{int(v)}" for k, v in sorted(count.items())),
        "partial_site_rows": sum(bool(s.occ) and number(s.occ) < 1 for s in sites) if record.cod else "",
        "disorder_groups": " ".join(sorted({s.flags[3] for s in sites if s.flags[3] not in ("", ".")})),
        "split_end_A_occupancy": record.sites["C9A"].occ if record.cod else "",
        "split_end_B_occupancy": record.sites["C9B"].occ if "C9B" in record.sites else "",
    }


def site_rows(record):
    for site in record.sites.values():
        calc, refine, assembly, group = site.flags
        yield {"record": record.name, "source": record.source, "label": site.label, "element": site.element,
               **{f"fractional_{k}_reported": x for k, x in zip("xyz", site.frac, strict=True)},
               "u_iso_or_equiv_angstrom2_reported": site.u_iso, "occupancy_reported": site.occ,
               "calc_flag": calc, "refinement_flags": refine, "disorder_assembly": assembly, "disorder_group": group}


def write_csv(path, rows):
    rows = list(rows)
    path.parent.mkdir(exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    check_pressure_transcription()
    cod = {t: load_cod(key, t, digest) for key, (t, digest) in COD.items()}
    schultz = load_schultz()
    check_schultz_contacts(schultz)
    check_schultz_anion(schultz)
    bonds = check_donor(schultz, DONOR)
    for classes in ("CC", "CS"):
        values = [d for a, b, d in bonds if "".join(sorted([a[0], b[0]])) == classes]
        print(f"Schultz donor {classes}: {len(values)} bonds, {min(values):.4f}–{max(values):.4f} Å")
    for rec in cod.values():
        for branch in "AB" if "C9B" in rec.sites else "A":
            check_donor(rec, CORE + ("C7", "C8", "C9"+branch, "C10"+branch))
    frame = alignment(cod[298], schultz)
    labels, evaluate, check_dimer = metric_functions(axis_values(cod[298], frame)[0])
    rows = []
    for other in [cod[100], cod[150], cod[200], cod[250], schultz]:
        check_dimer(axis_values(other, frame if other.cod else None)[0])
        rows.extend(comparison(cod[298], other, frame, labels, evaluate))
        target_branch = "B" if "C9B" in other.sites else "A"
        rows.extend(comparison(cod[298], other, frame, labels, evaluate, "B", target_branch))
    records = [*cod.values(), schultz]
    write_csv(ROOT / "structures_manifest.csv", map(manifest, records))
    write_csv(ROOT / "structure_sites.csv", (row for rec in records for row in site_rows(rec)))
    write_csv(PROJECT / "results/geometry_comparison.csv", rows)


if __name__ == "__main__":
    main()
