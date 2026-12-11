import argparse
import json
import math
from pathlib import Path

import numpy as np
import uproot


COLUMNS = ("cos theta*", "DCA", "cos pointing angle", "cos pointing angle xy")
BRANCHES = (
    "fCosThetaStarD0", "fCpaD0", "fCpaXYD0", "fPhiD0",
    "fPosX", "fPosY", "fXSecondaryVertexD0", "fYSecondaryVertexD0",
    "fM", "fMD0", "fFlagMcMatchRec", "fCandidateSelFlag",
)


def read_export(path, passed):
    features, labels = [], []
    with uproot.open(path) as root_file:
        for key, classname in root_file.classnames(cycle=False).items():
            if classname not in ("TTree", "ROOT::RNTuple"):
                continue
            tree = root_file[key]
            if not {"fFlagMcMatchRec", "fPtSoftPi", "fXSecondaryVertexD0"} <= set(tree.keys()):
                continue
            missing = set(BRANCHES) - set(tree.keys())
            if missing:
                raise ValueError(f"{path}:{key} is missing {', '.join(sorted(missing))}")
            data = tree.arrays(BRANCHES, library="np")
            if not np.all(data["fCandidateSelFlag"].astype(bool) == passed):
                raise ValueError(f"{path}:{key} has unexpected selector flags")

            dx = data["fXSecondaryVertexD0"] - data["fPosX"]
            dy = data["fYSecondaryVertexD0"] - data["fPosY"]
            phi = data["fPhiD0"]
            dca = np.abs(dx * np.sin(phi) - dy * np.cos(phi))
            delta_mass = data["fM"] - data["fMD0"]
            # Negate CPA and CPAxy so every scan condition is an upper bound.
            features.append(np.column_stack((
                np.abs(data["fCosThetaStarD0"]), dca,
                -data["fCpaD0"], -data["fCpaXYD0"], delta_mass,
            )))
            labels.append(np.abs(data["fFlagMcMatchRec"].astype(np.int16)))

    if not features:
        raise ValueError(f"No full Dstar candidate table found in {path}")
    return np.concatenate(features), np.concatenate(labels)


def load_split(runs, split, mass_window):
    samples = [
        read_export(runs / f"{split}-{name}" / "AnalysisResults_trees.root", passed)
        for name, passed in (("passed", True), ("rejected", False))
    ]
    features = np.concatenate([sample[0] for sample in samples])
    labels = np.concatenate([sample[1] for sample in samples])
    baseline = np.arange(len(labels)) < len(samples[0][1])
    low, high = mass_window
    valid = (
        np.isfinite(features).all(axis=1) & (labels <= 1)
        & (features[:, 4] >= low) & (features[:, 4] <= high)
    )
    print(f"{split}: {valid.sum():,} of {len(labels):,} rows in the comparison")
    return features[valid, :4], labels[valid] == 1, baseline[valid]


def grid_counts(features, signal, grid):
    # Each candidate enters at the first threshold that accepts it.
    indices = [
        np.searchsorted(edges, features[:, column], side="left")
        for column, edges in enumerate(grid)
    ]
    shape = tuple(len(edges) for edges in grid)
    fits = np.logical_and.reduce([index < size for index, size in zip(indices, shape)])
    counts = []
    for label in (signal, ~signal):
        histogram = np.zeros(shape, dtype=np.int64)
        np.add.at(histogram, tuple(index[fits & label] for index in indices), 1)
        for axis in range(len(grid)):
            histogram = histogram.cumsum(axis=axis)
        counts.append(histogram)
    return counts


def yields(selection, signal):
    return int(np.count_nonzero(selection & signal)), int(np.count_nonzero(selection & ~signal))


def main():
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description="Scan four explicit Dstar daughter cuts")
    parser.add_argument("--runs", type=Path, default=here / "runs")
    parser.add_argument("--config", type=Path, default=here / "config_dstar_training_export.json")
    parser.add_argument("--output", type=Path, default=here / "config_dstar_joint_cuts.json")
    parser.add_argument(
        "--background-factor", type=float, default=1.0,
        help="Maximum tuning-background yield relative to the original selector",
    )
    parser.add_argument(
        "--delta-m", nargs=2, type=float, default=(0.143, 0.148),
        metavar=("LOW", "HIGH"),
    )
    args = parser.parse_args()
    if not math.isfinite(args.background_factor) or args.background_factor <= 0:
        parser.error("--background-factor must be positive and finite")
    if not all(map(math.isfinite, args.delta_m)) or args.delta_m[0] >= args.delta_m[1]:
        parser.error("--delta-m requires two increasing finite bounds")
    if args.config.resolve() == args.output.resolve():
        parser.error("Choose a separate output JSON")

    config = json.loads(args.config.read_text())
    table = config["hf-candidate-selector-dstar-to-d0-pi"]["cutsD0"]
    columns = [table["labels_cols"].index(name) for name in COLUMNS]
    if not table["values"] or any(len(row) != len(table["labels_cols"]) for row in table["values"]):
        raise ValueError("Invalid cutsD0 table dimensions")

    train_x, train_sig, _ = load_split(args.runs, "train", args.delta_m)
    tune_x, tune_sig, tune_baseline = load_split(args.runs, "tune", args.delta_m)
    if not train_sig.any() or not tune_sig.any() or tune_sig.all():
        raise ValueError("Need matched candidates in train and both classes in tune")

    quantiles = np.linspace(0.1, 1.0, 10)
    open_bounds = (1.0, 1e6, 1.0, 1.0)
    grid = [
        np.unique(np.r_[np.quantile(train_x[train_sig, i], quantiles), bound])
        for i, bound in enumerate(open_bounds)
    ]

    sig_count, bkg_count = grid_counts(tune_x, tune_sig, grid)
    _, baseline_bkg = yields(tune_baseline, tune_sig)
    budget = math.floor(args.background_factor * baseline_bkg)
    allowed = (bkg_count <= budget) & (sig_count > 0)

    if not allowed.any():
        raise ValueError(
            f"No grid point keeps signal within the tuning background budget of {budget}"
        )

    best_signal = sig_count[allowed].max()
    finalists = allowed & (sig_count == best_signal)
    best_background = bkg_count[finalists].min()
    best_index = tuple(np.argwhere(finalists & (bkg_count == best_background))[0])
    limits = np.array([edges[i] for edges, i in zip(grid, best_index)])

    test_x, test_sig, test_baseline = load_split(args.runs, "test", args.delta_m)
    thresholds = (limits[0], limits[1], -limits[2], -limits[3])

    for row in table["values"]:
        for column, value in zip(columns, thresholds):
            row[column] = str(float(value))

    print(f"Delta M window: {args.delta_m[0]} to {args.delta_m[1]} GeV/c^2")
    print(f"Tuning background budget: {budget}")
    for name, value in zip(COLUMNS, thresholds):
        print(f"  {name}: {value:.8g}")

    for name, x, signal, baseline in (
        ("tune", tune_x, tune_sig, tune_baseline),
        ("test", test_x, test_sig, test_baseline),
    ):
        base_s, base_b = yields(baseline, signal)
        scan_s, scan_b = yields((x <= limits).all(axis=1), signal)
        print(f"{name}: original S={base_s}, B={base_b} | four-cut scan S={scan_s}, B={scan_b}")

    args.output.write_text(json.dumps(config, indent=2) + "\n")
    print(f"Wrote {args.output}")


if __name__ == "__main__":
    main()