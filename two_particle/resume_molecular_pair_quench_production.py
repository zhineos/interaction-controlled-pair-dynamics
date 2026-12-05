"""Normalize fresh stage returns to the archived NumPy schema before scoring."""

import json
from unittest.mock import patch

from two_particle import run_molecular_pair_quench_production as production


RECOVERY = production.run.ROOT/"two_particle"/"molecular_pair_quench_production_recovery.sha256"
INTERRUPTED = production.OUT.with_name("quench_production_startup_interruption")
original_stage = production.stage


def read_back(path, calculate):
    # Fresh calculations can return lists. Load the same checked array
    # schema for fresh and cached stages, without modifying the solver,
    # numerical values, scorer, or its locked registration.
    original_stage(path,calculate)
    production.matched.verify_checked(path)
    arrays = production.read_arrays(path)
    return arrays,json.loads(arrays.pop("scores_json").item())


def main():
    production.run.verify_manifest(production.run.ROOT,RECOVERY)
    production.run.verify_manifest(INTERRUPTED,INTERRUPTED/"SHA256SUMS")
    with patch.object(production,"stage",read_back):
        production.main()


if __name__=="__main__":
    main()
