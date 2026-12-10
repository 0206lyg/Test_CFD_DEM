#!/usr/bin/env python3
"""Cumulative TCC lifetime distributions and correlations from one simulation.

Inside a case directory:
    python3 analyze_tcc_lifetime_events.py --until 9 --plot
    python3 analyze_tcc_lifetime_events.py --until 3 6 9
    python3 analyze_tcc_lifetime_events.py --every 0.15 --end 9

Each cutoff includes every recorded internal breakup with death_s <= cutoff.
The default uses the whole event file. All completed episodes contribute to
the distribution. Correlations use only episodes with a full-lifetime C_M
mean; blank coefficients indicate a constant variable or fewer than two pairs.
Both statistics use lifetimes rounded to 1 ns so numerically equal durations
retain their ties. Raw, full-precision times remain in the input CSV.
"""

import argparse
import csv
import math
import os
import sys
import tempfile
from array import array
from collections import Counter
from contextlib import ExitStack
from decimal import Decimal, InvalidOperation
from itertools import groupby
from pathlib import Path


MOTIFS = ("4A", "5A", "6Z", "6A", "7A")
GROUPS = (*MOTIFS, "ALL")
CM = "CM_mean_mN_per_grain"
REQUIRED = {"motif", "birth_s", "death_s", "lifetime_s", CM}


def strictly_after(a, b):
    # Use the same timestamp tolerance as the solver checkpoint comparison.
    return a - b > 128 * sys.float_info.epsilon * max(1.0, abs(a), abs(b))


def time_arg(text):
    try:
        number = Decimal(text)
        if (number.is_finite() and number >= 0 and math.isfinite(float(number))
                and (number == 0 or float(number) > 0)):
            return number
    except (ValueError, InvalidOperation, OverflowError):
        pass
    raise argparse.ArgumentTypeError("expected a finite, nonnegative time in seconds")


def read_events(stream):
    rows = csv.DictReader(stream, strict=True)
    missing = REQUIRED.difference(rows.fieldnames or ())
    if missing:
        raise ValueError("missing event columns: " + ", ".join(sorted(missing)))
    previous = 0.0
    for row in rows:
        try:
            if None in row or None in row.values():
                raise ValueError("incomplete or extra CSV fields")
            motif = row["motif"]
            if motif not in MOTIFS:
                raise ValueError("unknown motif " + repr(motif))
            birth, death, duration = (float(row[key]) for key in ("birth_s", "death_s", "lifetime_s"))
            cm = float(row[CM]) if row[CM].strip() else None
            if (not all(math.isfinite(t) for t in (birth, death, duration))
                    or not 0 <= birth <= death or duration < 0 or death < previous):
                raise ValueError("invalid times or decreasing death time")
            if cm is not None and not math.isfinite(cm):
                raise ValueError("nonfinite full-lifetime compression")
        except ValueError as err:
            raise ValueError(f"line {rows.line_num}: {err}") from err
        previous = death
        yield death, motif, duration, cm


def mean_ranks(values):
    """One-based midranks, including ties as in Spearman's coefficient."""
    ranks = [0.0] * len(values)
    ordered = sorted(range(len(values)), key=values.__getitem__)
    offset = 0
    for _, tied in groupby(ordered, key=values.__getitem__):
        indices = list(tied)
        rank = offset + (len(indices) + 1) / 2
        for index in indices:
            ranks[index] = rank
        offset += len(indices)
    return ranks


def pearson(xs, ys):
    n = len(xs)
    if n < 2:
        return None
    mx, my = math.fsum(xs) / n, math.fsum(ys) / n
    sx = math.sqrt(math.fsum((x - mx) ** 2 for x in xs))
    sy = math.sqrt(math.fsum((y - my) ** 2 for y in ys))
    if sx == 0 or sy == 0 or min(xs) == max(xs) or min(ys) == max(ys):
        return None
    cov = math.fsum((x - mx) * (y - my) for x, y in zip(xs, ys))
    return max(-1.0, min(1.0, (cov / sx) / sy))


class Sample:
    def __init__(self):
        self.hist = Counter()
        self.count = 0
        self.times = array("d")
        self.compression = array("d")

    def add(self, lifetime, cm):
        ns = math.floor(lifetime * 1e9 + 0.5)
        self.hist[ns] += 1
        self.count += 1
        if cm is not None:
            self.times.append(ns / 1e9)
            self.compression.append(cm)

    def write(self, cutoff, motif, distributions, correlations):
        n = self.count
        cumulative = 0
        for ns, freq in sorted(self.hist.items()):
            cumulative += freq
            distributions.writerow((cutoff, motif, n, ns, ns / 1e9, freq, freq / n,
                                    cumulative / n, (n - cumulative) / n))
        x, y = self.times, self.compression
        r = pearson(x, y)
        rho = pearson(mean_ranks(x), mean_ranks(y)) if r is not None else None
        correlations.writerow((cutoff, motif, n, len(x), n - len(x), r, rho))


def cutoff_times(requested, every, end):
    if every is None:
        yield from sorted(set(requested))
        return
    # Decimal arithmetic keeps a cutoff such as 60 * 0.15 exactly at 9.
    k = 0
    while end is None or k * every <= end:
        yield k * every
        k += 1
    if (k - 1) * every != end:
        yield end


def plot_samples(path, samples, cutoff):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, (dist, scatter) = plt.subplots(1, 2, figsize=(9, 3.8), constrained_layout=True)
    for i, motif in enumerate(MOTIFS):
        sample = samples[motif]
        if not sample.count:
            continue
        vals, cdf = [0.0], [0.0]
        total = 0
        for ns, freq in sorted(sample.hist.items()):
            total += freq
            vals.append(ns / 1e9)
            cdf.append(total / sample.count)
        color = f"C{i}"
        dist.step(vals, cdf, where="post", color=color, label=f"{motif} (n={sample.count})")
        scatter.scatter(sample.times, sample.compression, color=color, s=6, alpha=0.45,
                        linewidths=0, rasterized=True)
    dist.set(xlabel="Lifetime (s)", ylabel="Empirical cumulative probability", ylim=(0, 1.02))
    if samples["ALL"].count:
        dist.legend(fontsize="small")
    scatter.set(xlabel="Lifetime (s)", ylabel=r"Mean $C_M$ (mN/grain)")
    fig.suptitle("Completed TCC episodes" + (f" through {cutoff} s" if cutoff != "all" else ""))
    fig.savefig(path, dpi=200)
    plt.close(fig)


def analyze(args):
    source = args.case / args.input
    target = args.case / args.output_dir
    end = args.end
    if args.every is not None and args.until:
        if len(args.until) != 1 or end is not None:
            raise ValueError("with --every, select one end time using --until or --end")
        end = args.until[0]
    if args.every is not None and args.every <= 0:
        raise ValueError("--every must be positive")
    if args.every is None and end is not None:
        raise ValueError("--end requires --every; use --until for individual cutoffs")
    times = iter(cutoff_times(args.until, args.every, end))
    pending = next(times, None)
    samples = {m: Sample() for m in GROUPS}
    tables = ("lifetime_distribution.csv", "lifetime_CM_correlation.csv")
    outputs = tables + (("lifetime_CM.png",) if args.plot else ())
    if any((target / name).resolve() == source.resolve() for name in outputs):
        raise ValueError("input event file would be overwritten by an output")
    target.mkdir(parents=True, exist_ok=True)
    with source.open(newline="", encoding="utf-8-sig") as stream, ExitStack() as stack:
        # A malformed row should never overwrite a prior successful analysis.
        stage = Path(stack.enter_context(tempfile.TemporaryDirectory(dir=target)))
        output_files = [stack.enter_context((stage / name).open("w", newline="")) for name in tables]
        dist, corr = (csv.writer(handle) for handle in output_files)
        dist.writerow(("until_s", "motif", "n_completed", "lifetime_ns", "lifetime_s", "count",
                       "probability", "cdf_le", "ccdf_gt"))
        corr.writerow(("until_s", "motif", "n_completed", "n_full_CM", "n_without_full_CM",
                       "pearson_r", "spearman_rho"))

        def emit(label):
            for motif in GROUPS:
                samples[motif].write(label, motif, dist, corr)

        label = None
        last_death = 0.0
        for death, motif, duration, cm in read_events(stream):
            last_death = death
            while pending is not None and strictly_after(death, float(pending)):
                label = str(pending)
                emit(label)
                pending = next(times, None)
            if pending is None and (args.until or end is not None):
                break
            samples[motif].add(duration, cm)
            samples["ALL"].add(duration, cm)

        # Grids without an explicit horizon stop at the final observed breakup.
        while pending is not None and (args.every is None or end is not None
                                       or not strictly_after(float(pending), last_death)):
            label = str(pending)
            emit(label)
            pending = next(times, None)
        if not args.until and end is None:
            label = "all"
            emit(label)
        for handle in output_files:
            handle.close()
        if args.plot:
            plot_samples(stage / "lifetime_CM.png", samples, label)
        for name in outputs:
            os.replace(stage / name, target / name)
    print(f"Completed episodes at {label}: {samples['ALL'].count}. Outputs: {target}")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--case", type=Path, default=Path("."))
    parser.add_argument("--input", type=Path, default=Path("postProcessing/tccLifetimeEvents.csv"),
                        help="event CSV, relative to case or absolute")
    parser.add_argument("--output-dir", type=Path, default=Path("postProcessing/tccLifetimeAnalysis"),
                        help="CSV and optional plot directory")
    parser.add_argument("--until", nargs="+", type=time_arg, default=[], metavar="SECONDS",
                        help="one or more inclusive cumulative cutoffs")
    parser.add_argument("--every", "--interval", type=time_arg, metavar="SECONDS",
                        help="regular cumulative grid starting at zero")
    parser.add_argument("--end", type=time_arg, metavar="SECONDS",
                        help="end of grid, included even if off-grid")
    parser.add_argument("--plot", action="store_true", help="save a PNG at the last cutoff (requires matplotlib)")
    args = parser.parse_args(argv)
    try:
        analyze(args)
    except (ImportError, ValueError, OSError, csv.Error) as err:
        parser.exit(2, f"Error: {err}\n")


if __name__ == "__main__":
    main()
