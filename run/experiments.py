"""Run the compiled Fortran model and generate figures and run summaries."""

import argparse
import csv
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.ticker import MaxNLocator, PercentFormatter
import numpy as np


SEEDS = range(12001, 12031)
BASELINE = dict(width=30, height=30, agents=900, initial_sick=6, contagion=0.08,
                recovery=0.01, vaccinated_fraction=0.0, steps=750, snapshot_every=750)
SWEEPS = (
    ("agents", (225, 900, 1800), ("0.25 per cell", "1.00 per cell", "2.00 per cell"), "Density"),
    ("contagion", (0.01, 0.08, 0.15), ("0.01", "0.08", "0.15"), "Contagion probability"),
    ("vaccinated_fraction", (0.0, 0.5, 0.9), ("0%", "50%", "90%"), "Initially vaccinated"),
)
COLORS = ("#2166ac", "#c64c28", "#29704b")


def run_case(executable, settings, seed):
    """Run one parameter set. Return a counts array with named CSV fields."""
    with TemporaryDirectory() as folder:
        folder = Path(folder)
        parameters = ",\n".join(f"  {key} = {value}" for key, value in settings.items())
        (folder / "input.nml").write_text(f"&simulation\n{parameters},\n  seed = {seed}\n/\n")
        subprocess.run(
            [str(executable), "input.nml", "counts.csv", "snapshot.csv"],
            cwd=folder, check=True,
        )
        return np.genfromtxt(folder / "counts.csv", delimiter=",", names=True, dtype=int)


def baseline_figures(counts_path, snapshot_path, output):
    """Read the recorded sample CSVs and write baseline.pdf and grid.pdf."""
    counts = np.genfromtxt(counts_path, delimiter=",", names=True, dtype=int)
    snapshots = np.genfromtxt(snapshot_path, delimiter=",", names=True, dtype=int)
    figure, axes = plt.subplots(2, 1, figsize=(7, 4.1), sharex=True, layout="constrained")
    for axis, field, color in zip(axes, ("sick", "immune"), (COLORS[1], COLORS[0])):
        axis.plot(counts["step"], counts[field], color=color, linewidth=1.5)
        axis.set_ylabel(f"{field.capitalize()} walkers")
        axis.set_ylim(bottom=0)
        axis.grid(axis="y", alpha=0.2)
    axes[-1].set_xlabel("Time step")
    figure.savefig(output / "baseline.pdf")
    plt.close(figure)

    # Round the peak to a saved frame so all plotted positions come from the sample.
    available_steps = np.unique(snapshots["step"])
    peak_step = counts["step"][np.argmax(counts["sick"])]
    nearest_step = available_steps[np.argmin(abs(available_steps - peak_step))]
    times = (0, nearest_step, available_steps[-1])
    width, height = BASELINE["width"], BASELINE["height"]
    states = ((1, "Healthy"), (2, "Sick"), (3, "Immune"))
    figure, axes = plt.subplots(3, 3, figsize=(6.8, 6), sharex=True, sharey=True,
                                layout="constrained")
    grids = []
    for state, _ in states:
        for step in times:
            frame = snapshots[(snapshots["step"] == step) & (snapshots["state"] == state)]
            grid = np.zeros((height, width), dtype=int)
            np.add.at(grid, (frame["y"], frame["x"]), 1)
            grids.append(grid)
    normalizer = Normalize(vmin=0, vmax=max(grid.max() for grid in grids))
    for axis, grid in zip(axes.flat, grids):
        panel = axis.imshow(grid, origin="lower", interpolation="nearest",
                            norm=normalizer, cmap="Blues")
        axis.set_xticks([0, 10, 20, 29])
        axis.set_yticks([0, 10, 20, 29])
    for column, step in enumerate(times):
        axes[0, column].set_title(f"Step {step}")
        axes[-1, column].set_xlabel("Grid x")
    for row, (_, label) in enumerate(states):
        axes[row, 0].set_ylabel(f"{label}\nGrid y")
    figure.colorbar(panel, ax=axes, label="Walkers per site", ticks=MaxNLocator(integer=True))
    figure.savefig(output / "grid.pdf")
    plt.close(figure)
    return int(peak_step), int(counts["sick"].max()), int(nearest_step)


def sweep_figures(executable, output):
    """Run the specified sweeps, write per-seed outcomes and draw their time profiles."""
    figure, axes = plt.subplots(3, 1, figsize=(7, 6.7), sharex=True, layout="constrained")
    run_rows = []
    summary_rows = []
    cache = {}
    for axis, (key, values, labels, title) in zip(axes, SWEEPS):
        for value, label, color in zip(values, labels, COLORS):
            settings = BASELINE | {key: value}
            cache_key = tuple(settings.items())
            if cache_key not in cache:
                cache[cache_key] = [run_case(executable, settings, seed) for seed in SEEDS]
            runs = cache[cache_key]
            sick = np.stack([run["sick"] for run in runs]) / settings["agents"]
            peak = sick.max(axis=1)
            reached = peak >= 0.05
            attack = np.array([
                (run["healthy"][0] - run["healthy"][-1]) / run["healthy"][0]
                for run in runs
            ])
            active = sick[:, -1] > 0
            low, high = np.quantile(sick, (0.1, 0.9), axis=0)
            axis.plot(runs[0]["step"], sick.mean(axis=0), color=color, label=label)
            axis.fill_between(runs[0]["step"], low, high, color=color, alpha=0.13)
            for i, seed in enumerate(SEEDS):
                run_rows.append((key, value, seed, peak[i], attack[i],
                                 int(reached[i]), int(active[i])))
            summary_rows.append((key, value, peak.mean(), attack.mean(),
                                 int(reached.sum()), int(active.sum())))
        axis.set_title(title, loc="left")
        axis.set_ylabel("Sick fraction")
        axis.yaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))
        axis.set_ylim(bottom=0)
        axis.legend(frameon=False, loc="upper right")
        axis.grid(axis="y", alpha=0.2)
    axes[-1].set_xlabel("Time step")
    figure.savefig(output / "sweeps.pdf")
    plt.close(figure)

    for name, headers, rows in (
        ("runs.csv", ("factor", "value", "seed", "peak_sick_fraction",
                      "infected_share_of_initial_healthy", "reached_5pct", "active_at_end"), run_rows),
        ("summary.csv", ("factor", "value", "mean_peak_sick_fraction",
                         "mean_infected_share_of_initial_healthy",
                         "runs_reaching_5pct", "runs_active_at_end"), summary_rows),
    ):
        with (output / name).open("w", newline="") as file:
            writer = csv.writer(file)
            writer.writerow(headers)
            writer.writerows(rows)


def main():
    """Parse paths, render the baseline plots and run the complete sweep."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("counts", type=Path)
    parser.add_argument("snapshots", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    peak_step, peak, frame = baseline_figures(args.counts, args.snapshots, args.output)
    print(f"Sample peak: {peak} sick at step {peak_step}. Plotted frame: {frame}.")
    sweep_figures(args.executable.resolve(strict=True), args.output)


if __name__ == "__main__":
    main()
