"""Read-back adapter for the crossed pilot's preserved startup type error."""

from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from two_particle import run_molecular_pair_common_preparation as pilot


def main():
    lock = Path(__file__).with_name("molecular_pair_common_preparation_recovery.sha256")
    pilot.run.verify_manifest(pilot.run.ROOT,lock)
    reduced = pilot.free.reduced
    with TemporaryDirectory(dir=pilot.run.PREFERRED_TEMP) as name:
        path = Path(name)/"readback.npz"

        def readback(*args):
            arrays, scores = reduced(*args)
            np.savez(path,**arrays)
            return pilot.free.read_arrays(path),scores

        pilot.free.reduced = readback
        try:
            pilot.main()
        finally:
            pilot.free.reduced = reduced


if __name__=="__main__":
    main()
