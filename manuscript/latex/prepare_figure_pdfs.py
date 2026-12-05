"""Render vector LaTeX assets from the verified manuscript extract, without propagation."""

import json
from pathlib import Path

import numpy as np

from two_particle.plot_molecular_pair_manuscript import (
    digest, mechanism, plt, prediction, quench, spectra, style,
)


HERE = Path(__file__).resolve().parent


def main():
    meta = json.loads((HERE.parent/"figure_data.json").read_text())
    source = HERE.parent/"figure_data.npz"
    if meta["schema"] != 1 or digest(source) != meta["data_sha256"]:
        raise ValueError("Invalid manuscript figure extract.")
    with np.load(source, allow_pickle=False) as z:
        arrays = {key:z[key] for key in z.files}
    style()
    plt.rcParams.update({"pdf.fonttype":42})
    destination = HERE/"figures"
    destination.mkdir(exist_ok=True)
    for name, draw, data in (
        ("fig1_signed_loops", mechanism, meta),
        ("fig2_pair_spectra", spectra, arrays),
        ("fig3_forecast_and_dynamics", prediction, arrays),
        ("fig4_interaction_control", quench, arrays),
    ):
        figure = draw(data)
        figure.savefig(destination/(name+".pdf"), metadata={"CreationDate":None,"ModDate":None})
        plt.close(figure)


if __name__ == "__main__":
    main()
