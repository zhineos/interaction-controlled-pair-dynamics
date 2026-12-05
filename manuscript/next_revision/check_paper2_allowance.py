"""Check the Paper II printed allowance and signed bound with exact rational arithmetic."""

from fractions import Fraction as Q
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
REPORT = ROOT / "reports/molecular_pair_spectral_robustness/retained_sign_reduction_20261201.json"


def main():
    u, b, c = map(Q, ("2.36119564", ".672047", "8.4161"))
    lo, hi, delta = map(Q, ("1e-7", "1e-6", "6e-5"))
    sq_lo, sq_hi, sq_delta = map(Q, (".00031623", ".001", ".007746"))
    if not (sq_lo**2 >= lo and sq_hi**2 >= hi and sq_delta**2 >= delta):
        raise ValueError("Nonconservative root bound")
    native_crossed_lower = lo + (sq_lo + sq_delta)**2
    native_crossed_upper = hi + (sq_hi + sq_delta)**2
    allowance = 500*c*((u+4*b)*native_crossed_lower + 2*b*native_crossed_upper)
    if not allowance < Q("1.821537937") < Q("1.822"):
        raise ValueError("Unexpected excursion allowance")
    report = json.loads(REPORT.read_text())
    pole = Q(report["pole_contrast_upper_meV_A"])
    bounds = report["contrast_upper_meV_A"]
    if not (pole <= Q("-2.0989713") and set(bounds) == {"nominal", "raw"}
            and all(Q(value) == pole + Q("1.822") <= Q("-0.2769713") < 0
                    for value in bounds.values())):
        raise ValueError("Printed bound is inconsistent with the exact report")
    print(f"Allowance before registered rounding: {allowance} meV Å")
    print("Both exact retained upper endpoints agree with the unchanged report.")


if __name__ == "__main__":
    main()
