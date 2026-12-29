"""Repeat or summarize the case 7 matched-accuracy experiment. Standard library only."""

import argparse
import csv
import math
import random
import statistics
import subprocess
from pathlib import Path


# Each triple is (WoS, WoP, ST-WoP). The first two are the pilot's
# animation and final-frame choices. The outer points bracket both.
BUDGETS = {
    "spot": [(128, 154, 62), (0, 126, 56), (0, 96, 40), (0, 200, 84)],
    "cube": [(128, 188, 21), (0, 168, 28), (0, 128, 15), (0, 240, 36)],
}
METHODS = ("wos", "wop", "stwop")
SEEDS = range(1, 13)


def measure(binary, output, threads, frames):
    # Rotate the budgets across blocks. The C++ driver also rotates the
    # three methods across seeds within each block.
    with output.open("x", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        header = None
        for block, start in enumerate(SEEDS[::3]):
            for j in range(4):
                for mesh, trials in BUDGETS.items():
                    walks = trials[(j + block) % len(trials)]
                    command = [binary, mesh, 80, frames, start, 3, threads, *walks]
                    print(*command, flush=True)
                    data = subprocess.check_output(list(map(str, command)), text=True)
                    rows = csv.reader(data.splitlines())
                    columns = next(rows)
                    if header is None:
                        header = columns
                        writer.writerow(header)
                    if columns != header:
                        raise ValueError("Benchmark CSV columns changed")
                    writer.writerows(rows)
                    file.flush()


def read(path):
    groups = {mesh: {} for mesh in BUDGETS}
    with path.open(newline="") as file:
        for row in csv.DictReader(file):
            key = row["method"], int(row["walks"])
            seed = int(row["seed"])
            samples = groups[row["mesh"]].setdefault(key, {})
            if seed in samples:
                raise ValueError(f"Duplicate result at {key}, seed {seed}")
            for name in ("rmse", "final_rmse", "seconds"):
                value = float(row[name])
                if not math.isfinite(value) or value < 0:
                    raise ValueError(f"Invalid {name} at {key}, seed {seed}")
            if key[0] == "stwop":
                total = float(row["trace_s"]) + float(row["replay_s"])
                if not math.isclose(total, float(row["seconds"]), rel_tol=1e-8):
                    raise ValueError(f"Inconsistent trace and replay times at {key}, seed {seed}")
            samples[seed] = row
    for mesh, trials in BUDGETS.items():
        groups_here = groups[mesh]
        expected = {(m, n) for counts in trials for m, n in zip(METHODS, counts) if n}
        if groups_here.keys() != expected or any(s.keys() != set(SEEDS) for s in groups_here.values()):
            raise ValueError(f"Unexpected walk counts or missing trials on {mesh}")
        settings = {(r["size"], r["queries"], r["frames"], r["threads"])
                    for rows in groups_here.values() for r in rows.values()}
        if len(settings) != 1:
            raise ValueError(f"Inconsistent benchmark settings on {mesh}")
    return groups


def aggregate(rows, seeds, metric):
    # Same number of samples per seed. Pool squared errors before taking
    # the square root. Charge one table initialization to every cold solve.
    mse = sum(float(rows[s][metric]) ** 2 for s in seeds) / len(seeds)
    cold = statistics.median(float(rows[s]["seconds"]) + float(rows[s]["setup_s"] or 0) for s in seeds)
    return mse, cold


def interpolate(curve, target):
    # Local interpolation in reciprocal launches for MSE and in launches
    # for wall time. Require two measured points spanning the target.
    for (n0, e0, t0), (n1, e1, t1) in zip(curve, curve[1:]):
        if e0 >= target >= e1 and e0 > e1:
            f = (e0 - target) / (e0 - e1)
            n = 1 / ((1 - f) / n0 + f / n1)
            return n, t0 + (n - n0) / (n1 - n0) * (t1 - t0)
    raise ValueError("Target outside measured errors. Collect a wider range of budgets.")


def match(groups, seeds, metric):
    target, wos = aggregate(groups["wos", 128], seeds, metric)
    fitted = []
    for method in ("wop", "stwop"):
        curve = sorted((n, *aggregate(rows, seeds, metric))
                       for (m, n), rows in groups.items() if m == method)
        fitted.append(interpolate(curve, target))
    (nw, wop), (ns, stwop) = fitted
    return math.sqrt(target), wos, nw, wop, ns, stwop, wos / stwop, wop / stwop


def report(mesh, groups):
    settings = groups["wos", 128][1]
    print(f"\n{mesh}, {settings['frames']} frames, {settings['threads']} threads, {len(SEEDS)} seeds")
    print("Method   walks    pooled RMSE    final RMSE    cold s    replay s    cache MB")
    for (method, n), rows in sorted(groups.items()):
        mse, cold = aggregate(rows, SEEDS, "rmse")
        final, _ = aggregate(rows, SEEDS, "final_rmse")
        replay = cache = "-"
        if method == "stwop":
            replay = f"{statistics.median(float(r['replay_s']) for r in rows.values()):.3f}"
            cache = f"{statistics.median(int(r['cache_bytes']) for r in rows.values()) / 1e6:.2f}"
        print(f"{method:6} {n:7}    {math.sqrt(mse):.7f}      {math.sqrt(final):.7f}"
              f"    {cold:6.3f}    {replay:>8}    {cache:>8}")
    metrics = ("final_rmse",) if settings["frames"] == "2" else ("rmse", "final_rmse")
    for metric in metrics:
        target, wos, nw, wop, ns, stwop, a, b = match(groups, SEEDS, metric)
        print(f"At {metric} {target:.7f}, WoS 128 / {wos:.3f}s, WoP ~{nw:.1f} / {wop:.3f}s,"
              f" ST-WoP ~{ns:.1f} / {stwop:.3f}s")
        # Resample whole seed blocks together across budgets and methods.
        rng = random.Random(147)
        trials = [match(groups, rng.choices(SEEDS, k=len(SEEDS)), metric) for _ in range(2000)]
        for label, ratio, index in (("WoS", a, -2), ("WoP", b, -1)):
            samples = sorted(t[index] for t in trials)
            print(f"  {label} / ST-WoP  {ratio:.2f}x  (95% bootstrap {samples[49]:.2f}–{samples[1949]:.2f})")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", type=Path, help="read existing data or create a new file with --run")
    parser.add_argument("--run", type=Path, metavar="GaussianBenchmark", help="run the full sweep first")
    parser.add_argument("--threads", default=8, type=int, help="workers for --run")
    parser.add_argument("--frames", default=61, type=int, choices=(2, 61), help="snapshot or animation for --run")
    args = parser.parse_args()
    if args.run and (not args.run.is_file() or not 1 <= args.threads <= 256):
        parser.error("Pass the GaussianBenchmark executable and a worker count from 1 to 256")
    try:
        if args.run:
            measure(args.run.resolve(), args.csv, args.threads, args.frames)
        for mesh, groups in read(args.csv).items():
            report(mesh, groups)
    except (OSError, ValueError, KeyError, subprocess.CalledProcessError) as error:
        parser.error(str(error))
