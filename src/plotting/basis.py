import argparse
from pathlib import Path

parser = argparse.ArgumentParser(description="Plot basis values and derivatives from an NPZ file.")
parser.add_argument("path", type=Path, help="Path to the basis .npz file")
args = parser.parse_args()
if not args.path.is_file():
    parser.error(f"file not found: {args.path}")

import numpy as np
import matplotlib.pyplot as plt

with np.load(args.path) as data:
    positions = data["positions"]
    basis = data["basis_values"]
    derivatives = data["d_basis_values"]
    knots = data["knots"]

for title, values, ylabel in [
    ("B-spline basis", basis, "Basis value"),
    ("B-spline derivatives", derivatives, "Derivative value"),
]:
    fig, ax = plt.subplots()
    real_lines = ax.plot(positions, values.real, color="k")
    imag_lines = ax.plot(positions, values.imag, color="brown")
    ax.set_title(title)
    ax.set_xlabel("Position / Re(knot)")
    ax.set_ylabel(ylabel)

    knot_ax = ax.twinx()
    knot_line, = knot_ax.plot(
        knots.real, knots.imag, "o", color="tab:blue", markersize=3
    )

    # Preserve the basis limits and align zero on both y-axes.
    ymin, ymax = ax.get_ylim()
    scale = max(
        max(float(knots.imag.max()), 0.0) / ymax if ymax > 0 else 0.0,
        min(float(knots.imag.min()), 0.0) / ymin if ymin < 0 else 0.0,
    )
    scale = 1.05 * scale if scale > 0 else 1.0
    knot_ax.set_ylim(ymin * scale, ymax * scale)
    knot_ax.set_ylabel("Im(knot)", color="tab:blue")
    knot_ax.tick_params(axis="y", labelcolor="tab:blue")

    ax.legend(
        [real_lines[0], imag_lines[0], knot_line],
        ["Real part", "Imaginary part", "Knots"],
    )
    fig.tight_layout()

plt.show()
