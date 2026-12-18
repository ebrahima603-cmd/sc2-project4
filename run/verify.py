"""Check the executable on small simulations with known outcomes."""

import argparse
from collections import Counter
import csv
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory


def read_rows(path):
    """Read an integer CSV as a list of dictionaries keyed by column name."""
    with path.open(newline="") as file:
        return [{key: int(value) for key, value in row.items()} for row in csv.DictReader(file)]


def simulate(executable, **settings):
    """Return one run's counts and snapshots from a fresh temporary directory."""
    with TemporaryDirectory() as working_directory:
        folder = Path(working_directory)
        fields = ", ".join(f"{key}={value}" for key, value in settings.items())
        (folder / "test.nml").write_text(f"&simulation\n{fields}\n/\n")
        subprocess.run(
            [str(executable), "test.nml", "counts.csv", "snapshots.csv"],
            cwd=folder, check=True,
        )
        return read_rows(folder / "counts.csv"), read_rows(folder / "snapshots.csv")


def check_movement(executable):
    """Check all five moves and both directions of wraparound on each axis."""
    width, height, agents = 7, 9, 10000
    _, frames = simulate(executable, width=width, height=height, agents=agents,
                         steps=1, initial_sick=0, seed=10)
    moves = Counter()
    wraps = set()
    for before, after in zip(frames[:agents], frames[agents:], strict=True):
        x1, y1 = before["x"], before["y"]
        x2, y2 = after["x"], after["y"]
        assert 0 <= x2 < width and 0 <= y2 < height
        dx = (x2 - x1 + 1) % width - 1
        dy = (y2 - y1 + 1) % height - 1
        moves[dx, dy] += 1
        if abs(x2 - x1) > 1 or abs(y2 - y1) > 1:
            wraps.add((dx, dy))

    assert set(moves) == {(0, 0), (1, 0), (-1, 0), (0, 1), (0, -1)}
    assert all(1800 <= count <= 2200 for count in moves.values())
    assert wraps == {(1, 0), (-1, 0), (0, 1), (0, -1)}


def check_health_updates(executable):
    """Use one-cell runs to check no spread, full contagion and full recovery."""
    base = dict(width=1, height=1, agents=10, steps=3, vaccinated_fraction=0.3)
    counts, _ = simulate(executable, **base, initial_sick=0, contagion=1, recovery=0)
    assert all(row["sick"] == 0 and row["immune"] == 3 for row in counts)

    counts, _ = simulate(executable, **base, initial_sick=2, contagion=0, recovery=1)
    assert (counts[0]["healthy"], counts[0]["sick"], counts[0]["immune"]) == (5, 2, 3)
    assert (counts[1]["healthy"], counts[1]["sick"], counts[1]["immune"]) == (5, 0, 5)

    counts, _ = simulate(executable, **base, initial_sick=2, contagion=1, recovery=0)
    assert (counts[1]["healthy"], counts[1]["sick"], counts[1]["immune"]) == (0, 7, 3)

    counts, _ = simulate(executable, **base, initial_sick=2, contagion=1, recovery=1)
    assert (counts[1]["healthy"], counts[1]["sick"], counts[1]["immune"]) == (0, 0, 10)


def check_run(executable):
    """Check population conservation, repeatability and the final snapshot."""
    settings = dict(agents=100, steps=21, snapshot_every=10, seed=12001)
    counts, frames = simulate(executable, **settings)
    assert (counts, frames) == simulate(executable, **settings)
    assert [row["step"] for row in counts] == list(range(22))
    assert {row["step"] for row in frames} == {0, 10, 20, 21}
    assert all(row["healthy"] + row["sick"] + row["immune"] == 100 for row in counts)
    immune = [row["immune"] for row in counts]
    assert immune == sorted(immune)


def check_invalid_input(executable):
    """Confirm invalid parameters produce a failed run and a diagnostic."""
    with TemporaryDirectory() as working_directory:
        folder = Path(working_directory)
        (folder / "test.nml").write_text("&simulation\ncontagion=1.5\n/\n")
        run = subprocess.run(
            [str(executable), "test.nml", "counts.csv", "snapshots.csv"],
            cwd=folder, capture_output=True, text=True,
        )
        assert run.returncode != 0 and "must be in [0, 1]" in run.stderr
        assert not (folder / "counts.csv").exists()


def main():
    """Run all checks against the supplied Fortran executable."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    executable = parser.parse_args().executable.resolve(strict=True)
    check_movement(executable)
    check_health_updates(executable)
    check_run(executable)
    check_invalid_input(executable)
    print("All checks passed.")


if __name__ == "__main__":
    main()
