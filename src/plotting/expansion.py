"""Plot expansion coefficients against a sampled target using a separate basis dump."""

import argparse
from pathlib import Path


def load_expansion(expansion_path, basis_path):
    import numpy as np

    with np.load(expansion_path, allow_pickle=False) as data:
        coefficients = data["coefficients"]
        positions = data["positions"]
        target = data["target_values"]
    with np.load(basis_path, allow_pickle=False) as data:
        basis_positions = data["positions"]
        basis_values = data["basis_values"]

    if positions.ndim != 1 or target.shape != positions.shape:
        raise ValueError("target_values and positions must be matching one-dimensional arrays")
    if positions.size < 2:
        raise ValueError("at least two sample positions are required")
    if coefficients.ndim != 1 or basis_values.ndim != 2:
        raise ValueError("coefficients must be one-dimensional and basis_values two-dimensional")
    if basis_values.shape != (positions.size, coefficients.size):
        raise ValueError("basis dimensions do not match the sample and coefficient counts")
    if not np.array_equal(positions, basis_positions):
        raise ValueError("basis and target sample positions differ; dump both on the same grid")
    if not all(np.isfinite(a).all() for a in (positions, target, coefficients, basis_values)):
        raise ValueError("input arrays contain non-finite values")
    return positions, target, basis_values @ coefficients


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("expansion", type=Path, help="Expansion .npz file")
    parser.add_argument("--basis", type=Path, required=True, help="Existing basis .npz file")
    args = parser.parse_args()
    for path in (args.expansion, args.basis):
        if not path.is_file():
            parser.error(f"file not found: {path}")
    try:
        positions, target, reconstructed = load_expansion(args.expansion, args.basis)
    except (OSError, ValueError, KeyError) as error:
        parser.error(str(error))

    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(2, 1, sharex=True)
    for ax, component, label in zip(axes, ("real", "imag"), ("Real part", "Imaginary part")):
        ax.plot(positions, getattr(target, component), label="Target")
        ax.plot(positions, getattr(reconstructed, component), "--", label="Reconstruction")
        ax.set_ylabel(label)
        ax.legend()
    axes[-1].set_xlabel("Position (original domain)")
    fig.suptitle("B-spline expansion")
    fig.tight_layout()
    plt.show()


if __name__ == "__main__":
    main()
