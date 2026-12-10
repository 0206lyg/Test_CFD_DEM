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
At each matching saved snapshot, whole-system Kaplan–Meier survival uses
internal breakups as events, with member exits and active known-birth episodes
as right censors. The survival table includes S(age) and the estimated
cumulative lifetime distribution 1-S(age). Equal-age breakups precede censors. This needs
bodiesInfo/<time>/tccLifetime/checkpoint.dat and an exit log covering the run.
Survival uses the exact journal positions committed with the snapshot. A
same-time breakup recorded after that save enters the time-filtered breakup
tables immediately and the survival sample at the next save.
The default survival horizon is the latest snapshot. Off-grid or legacy
cutoffs have an explicit status and no survival estimate. For packed snapshots,
the existing compress_bodiesInfo.py reader reads just the two TCC files.
Each matched poreRisk.csv is already cumulative. pore_loss_rate.csv stacks
those tables by cutoff, and --plot shows the latest selected saved rates
by motif, age at interval start and signed C_M (mN/grain).
All age statistics use lifetimes rounded to 1 ns so numerically equal durations
retain their ties. Raw, full-precision times remain in the input CSV.
"""

import argparse
import csv
import math
import os
import sys
import tempfile
from array import array
from collections import Counter, namedtuple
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


Checkpoint = namedtuple("Checkpoint", (
    "path label version time breakup_offset exit_offset active_count complete_since"
))
SURVIVAL_TABLES = ("lifetime_survival.csv", "lifetime_survival_counts.csv")


def checkpoint_catalog(paths):
    saved = []
    for path in paths:
        try:
            label = Decimal(path.parents[1].name)
            if not label.is_finite() or label < 0:
                continue
        except InvalidOperation:
            continue
        try:
            with path.open() as checkpoint:
                tag = checkpoint.readline().split()
                if tag not in (["TCC_EVENTS", "2"], ["TCC_EVENTS", "3"]):
                    raise ValueError("unsupported checkpoint version")
                version = int(tag[1])
                fields = checkpoint.readline().split()
                if len(fields) < (8 if version == 3 else 6):
                    raise ValueError("truncated checkpoint header")
                time, offset, count = float(fields[1]), int(fields[4]), int(fields[5])
                exit_offset = int(fields[6]) if version == 3 else None
                since = float(fields[7]) if version == 3 else None
                if (not math.isfinite(time) or time < 0 or min(offset, count) < 0 or
                        (version == 3 and (exit_offset < 0 or not math.isfinite(since)
                                           or not 0 <= since <= time))):
                    raise ValueError("invalid checkpoint metadata")
                saved.append(Checkpoint(path, label, version, time, offset, exit_offset, count, since))
        except ValueError as exc:
            raise ValueError(f"{path}: {exc}") from exc
    return sorted(saved, key=lambda c: c.time)


def lookup_checkpoint(saved, label):
    if not saved:
        return None
    if label == "all":
        return saved[-1]
    t = Decimal(label)
    matches = [c for c in saved if c.label == t or
               (not strictly_after(c.time, float(t)) and not strictly_after(float(t), c.time))]
    if len(matches) > 1:
        raise ValueError(f"more than one checkpoint matches {label} seconds")
    return matches[0] if matches else None


def blank_hist():
    return {motif: Counter() for motif in GROUPS}


def count_age(hist, motif, duration):
    age = math.floor(duration * 1e9 + 0.5)
    hist[motif][age] += 1
    hist["ALL"][age] += 1


def active_ages(checkpoint):
    hist, unknown = blank_hist(), Counter()
    with checkpoint.path.open() as stream:
        stream.readline()
        stream.readline()
        for _ in range(checkpoint.active_count):
            fields = stream.readline().split()
            if not fields or fields[0] not in ("0", "1", "2", "3", "4"):
                raise ValueError(f"{checkpoint.path}: invalid active motif type")
            motif = MOTIFS[int(fields[0])]
            # kind, particle IDs, birth time, known birth, and force/pore state.
            start = 1 + int(motif[0])
            if len(fields) < start + 9 or fields[start + 1] not in ("0", "1"):
                raise ValueError(f"{checkpoint.path}: truncated or invalid active motif")
            birth = float(fields[start])
            if not math.isfinite(birth) or not 0 <= birth <= checkpoint.time:
                raise ValueError(f"{checkpoint.path}: invalid active motif birth")
            if fields[start + 1] == "1":
                count_age(hist, motif, checkpoint.time - birth)
            else:
                unknown[motif] += 1
                unknown["ALL"] += 1
        last = ""
        for line in stream:
            if line.strip():
                last = line.strip()
        if last != "END":
            raise ValueError(f"{checkpoint.path}: incomplete checkpoint")
    return hist, unknown


class Terminations:
    """Read a journal once, up to each successive snapshot's committed byte offset."""

    def __init__(self, stack, path, end_field):
        self.path = path
        self.stream = stack.enter_context(path.open("rb"))
        self.hist = blank_hist()
        self.previous = 0.0
        header = next(csv.reader([self.stream.readline().decode("utf-8-sig")]), [])
        try:
            self.columns = [header.index(key) for key in ("motif", "birth_s", end_field, "lifetime_s")]
        except ValueError as exc:
            raise ValueError(f"{path}: missing termination columns") from exc
        self.width = len(header)

    def through(self, limit, observation):
        stream = self.stream
        if limit < stream.tell():
            raise ValueError(f"{self.path}: decreasing or incompatible checkpoint offset")
        while stream.tell() < limit:
            line = stream.readline()
            if not line.endswith(b"\n") or stream.tell() > limit:
                raise ValueError(f"{self.path}: checkpoint offset is not a complete journal-row boundary")
            row = next(csv.reader([line.decode("utf-8")], strict=True))
            if len(row) != self.width:
                raise ValueError(f"{self.path}: incomplete termination row")
            motif, birth, finish, age = (row[i] for i in self.columns)
            birth, finish, age = map(float, (birth, finish, age))
            if (motif not in MOTIFS or not all(map(math.isfinite, (birth, finish, age)))
                    or not 0 <= birth <= finish or age < 0 or self.previous > finish
                    or strictly_after(finish, observation)):
                raise ValueError(f"{self.path}: invalid termination for checkpoint at {observation} s")
            self.previous = finish
            count_age(self.hist, motif, age)
        return self.hist


def km_rows(deaths, exits, active):
    """Events precede removals at tied ages. Every episode enters at age zero."""
    total = sum(deaths.values()) + sum(exits.values()) + sum(active.values())
    risk, survival = total, 1.0
    for age in sorted(deaths.keys() | exits.keys() | active.keys()):
        d, x, a = deaths[age], exits[age], active[age]
        survival *= (risk - d) / risk
        yield age, risk, d, x, a, survival
        risk -= d + x + a


def plot_survival(path, label, status, curves):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(5.2, 3.8), constrained_layout=True)
    for motif, (ages, survival, size) in curves.items():
        if size:
            ax.step(ages, survival, where="post", label=f"{motif} (n={size})")
    if any(size for _, _, size in curves.values()):
        ax.legend(fontsize="small")
    else:
        message = "No known-birth episodes" if status == "ok" else status.replace("_", " ")
        ax.text(0.5, 0.5, message, transform=ax.transAxes, ha="center")
    ax.set(xlabel="Motif age (s)", ylabel="Kaplan–Meier survival", ylim=(-0.02, 1.03),
           title=f"Whole system through {label}" + (" s" if label != "all" else ""))
    fig.savefig(path, dpi=200)
    plt.close(fig)


def write_survival(labels, saved, source, exit_path, stage, make_plot):
    """Emit compatible snapshot estimates and explicit status for all other cutoffs."""
    selected, seen = [], set()
    with ExitStack() as stack:
        curves, counts = [
            csv.writer(stack.enter_context((stage / name).open("w", newline="")))
            for name in SURVIVAL_TABLES
        ]
        curves.writerow(("until_s", "motif", "age_ns", "age_s", "n_at_risk", "n_breakups",
                         "n_exit_censored", "n_active_censored", "survival", "cdf_breakup",
                         "observation_time_s"))
        counts.writerow(("until_s", "motif", "n_completed", "n_exit_censored", "n_active_censored",
                         "n_total", "n_unknown_birth_active", "status", "observation_time_s"))
        deaths = exits = None
        last_saved_plot = None
        for label in labels:
            state = lookup_checkpoint(saved, label)
            if state:
                if state.path in seen:
                    if label == "all" and last_saved_plot is not None:
                        plot_label, plot_status, plot_curves = last_saved_plot
                    continue
                seen.add(state.path)
                if label == "all":
                    label = str(state.label)
                selected.append((label, state))
            status = ("missing_snapshot" if state is None else
                      "legacy_checkpoint" if state.version < 3 else
                      "incomplete_exit_history" if strictly_after(state.complete_since, 0) else
                      "missing_exit_log" if not exit_path.is_file() else "ok")
            plot_data = {}
            if status != "ok":
                for motif in GROUPS:
                    counts.writerow((label, motif, None, None, None, None, None, status,
                                     state.time if state else None))
                print(f"Whole-system survival at {label}: {status}.", file=sys.stderr)
            else:
                if deaths is None:
                    deaths = Terminations(stack, source, "death_s")
                    exits = Terminations(stack, exit_path, "exit_s")
                ended = deaths.through(state.breakup_offset, state.time)
                departed = exits.through(state.exit_offset, state.time)
                live, unknown = active_ages(state)
                for motif in GROUPS:
                    d, x, a = ended[motif], departed[motif], live[motif]
                    nd, nx, na = sum(d.values()), sum(x.values()), sum(a.values())
                    counts.writerow((label, motif, nd, nx, na, nd + nx + na, unknown[motif], "ok", state.time))
                    ages, surv = [0.0], [1.0]
                    for ns, risk, fails, c_exit, c_active, prob in km_rows(d, x, a):
                        curves.writerow((label, motif, ns, ns / 1e9, risk, fails, c_exit, c_active,
                                         prob, 1.0 - prob, state.time))
                        if make_plot:
                            ages.append(ns / 1e9)
                            surv.append(prob)
                    if make_plot:
                        plot_data[motif] = (ages, surv, nd + nx + na)
            plot_label, plot_status, plot_curves = label, status, plot_data
            if make_plot and state is not None:
                last_saved_plot = (plot_label, plot_status, plot_curves)
        if make_plot:
            plot_survival(stage / "lifetime_survival.png", plot_label, plot_status, plot_curves)
    return selected



def snapshot_paths(case, resources, requested, every, end):
    """Find solver checkpoints, including the original files retained in particleData."""
    paths = list((case / "bodiesInfo").glob("*/tccLifetime/checkpoint.dat"))
    def numeric_time(name):
        try:
            value = Decimal(name)
        except InvalidOperation:
            return None
        return value if value.is_finite() and value >= 0 else None

    available = {numeric_time(path.parents[1].name) for path in paths}
    archives = []
    for archive in (case / "particleData").glob("*.bin"):
        at = numeric_time(archive.stem)
        if at is None or at in available:
            continue
        if every is None and requested and at not in requested:
            continue
        if every is not None and end is not None and at > end:
            continue
        archives.append((at, archive))
    if not archives:
        return paths

    latest_only = not requested and every is None
    newest_dir = max((t for t in available if t is not None), default=Decimal(-1))
    if latest_only:
        archives = [(at, f) for at, f in archives if at > newest_dir]
    if not archives:
        return paths
    try:
        from compress_bodiesInfo import ConversionError, ParticleDataFile
    except ImportError as exc:
        raise ValueError("Reading particleData/*.bin requires the case's compress_bodiesInfo.py "
                         "beside this script. Alternatively run its decompress command.") from exc
    import hashlib
    cache = Path(resources.enter_context(tempfile.TemporaryDirectory(prefix="tcc-snapshots-")))
    for at, archive in sorted(archives, reverse=True):
        if at in available:
            raise ValueError(f"duplicate packed snapshot time: {archive}")
        try:
            with ParticleDataFile(archive) as reader:
                if reader.time_name != archive.stem:
                    raise ValueError(f"snapshot name mismatch in {archive}")
                if "tccLifetime/checkpoint.dat" not in reader.original_files:
                    continue
                target = cache / archive.stem / "tccLifetime"
                target.mkdir(parents=True)
                for name in ("checkpoint.dat", "poreRisk.csv"):
                    rel = "tccLifetime/" + name
                    if rel not in reader.original_files:
                        continue
                    digest = hashlib.sha256()
                    with (target / name).open("wb") as out:
                        for chunk in reader.original_chunks(rel):
                            digest.update(chunk)
                            out.write(chunk)
                    if digest.hexdigest() != reader.original_files[rel]["sha256"]:
                        raise ValueError(f"{archive}: checksum mismatch in {rel}")
                paths.append(target / "checkpoint.dat")
                available.add(at)
        except ConversionError as exc:
            raise ValueError(f"{archive}: {exc}") from exc
        if latest_only:
            break
    return paths


def pore_bin_label(lower, upper):
    if not lower and not upper:
        return "All measured values"
    if not lower:
        return f"< {float(upper):g}"
    if not upper:
        return f"≥ {float(lower):g}"
    return f"[{float(lower):g}, {float(upper):g})"


def plot_pore_rates(path, cutoff, rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    # The CSV retains missing-CM and unknown-age exposure. Only measured
    # C_M at known ages has a numeric location on this display.
    cells = [r for r in rows if int(r["age_bin"]) >= 0 and int(r["CM_bin"]) >= 0
             and r["breakup_rate_per_s"]]
    if not cells:
        fig = plt.figure(figsize=(7.5, 2.1), constrained_layout=True)
        note = ("No saved pore-risk table at the selected times" if cutoff is None else
                f"No pore exposure with measured compression and known age through {cutoff} s")
        fig.text(0.5, 0.5, note, ha="center", va="center")
    else:
        ages = {int(r["age_bin"]): pore_bin_label(r["age_lower_s"], r["age_upper_s"])
                for r in cells}
        cm = {int(r["CM_bin"]): pore_bin_label(r["CM_lower_mN_per_grain"],
                                               r["CM_upper_mN_per_grain"]) for r in cells}
        ticks = sorted(cm)
        xpos = {bin_id: i for i, bin_id in enumerate(ticks)}
        order = sorted(ages)
        colors = {bin_id: plt.get_cmap("viridis")((i + 0.5) / len(order))
                  for i, bin_id in enumerate(order)}
        labels = [m for m in MOTIFS if any(r["motif"] == m for r in cells)]
        cols = min(2, len(labels))
        nrows = (len(labels) + cols - 1) // cols
        fig, axes = plt.subplots(nrows, cols, squeeze=False, figsize=(5.5*cols, 3.5*nrows + 0.6),
                                 constrained_layout=True)
        for axis, motif in zip(axes.flat, labels):
            for i, age in enumerate(order):
                series = [r for r in cells if r["motif"] == motif and int(r["age_bin"]) == age]
                shift = 0.64 * ((i + 0.5)/len(order) - 0.5)
                axis.scatter([xpos[int(r["CM_bin"])] + shift for r in series],
                             [float(r["breakup_rate_per_s"]) for r in series],
                             s=22, color=colors[age])
            axis.set_title(motif)
            axis.set_xticks(range(len(ticks)))
            axis.set_xticklabels([cm[k] for k in ticks], rotation=30, ha="right")
            axis.set_ylim(bottom=0, top=None if any(float(r["breakup_rate_per_s"]) > 0
                          for r in cells if r["motif"] == motif) else 1)
            axis.set_ylabel("TCC loss rate (1/s)")
            axis.set_xlabel("Interval-start $C_M$ bin (mN/grain)")
        for axis in list(axes.flat)[len(labels):]:
            axis.remove()
        handles = [Line2D([], [], marker="o", lw=0, color=colors[a], label=ages[a]) for a in order]
        axes.flat[0].legend(handles=handles, title="Age at interval start (s)", fontsize="small")
        fig.suptitle(f"Pore TCC loss rate through {cutoff} s")
    fig.savefig(path, dpi=200)
    plt.close(fig)


def write_pore_risk(selected_snapshots, stage, make_plot):
    """Stack already-cumulative tables. Summing these over time would count exposure twice."""
    fields = ("motif", "age_bin", "age_lower_s", "age_upper_s", "CM_bin",
              "CM_lower_mN_per_grain", "CM_upper_mN_per_grain", "at_risk_steps",
              "at_risk_s", "breakups", "exits", "breakup_rate_per_s")
    name = "pore_loss_rate.csv"
    plot_rows, plot_label = [], None
    with (stage / name).open("w", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(("until_s", "complete_since_s", *fields))
        for label, snap in selected_snapshots:
            raw = snap.path.parent / "poreRisk.csv"
            if not raw.is_file():
                continue
            with raw.open(newline="", encoding="utf-8-sig") as handle:
                reader = csv.DictReader(handle, strict=True)
                if not reader.fieldnames or any(k not in reader.fieldnames for k in fields):
                    raise ValueError(f"{raw}: unrecognized pore-risk header")
                current = []
                for row in reader:
                    if None in row or None in row.values() or row["motif"] not in MOTIFS:
                        raise ValueError(f"{raw}:{reader.line_num}: invalid pore-risk row")
                    writer.writerow((label, snap.complete_since, *(row[k] for k in fields)))
                    if make_plot:
                        current.append(row)
                plot_label, plot_rows = label, current
    if plot_label is None:
        print("No pore-risk table found at the selected snapshot times.", file=sys.stderr)
    if make_plot:
        plot_pore_rates(stage / "pore_loss_rate.png", plot_label, plot_rows)


def analyze(args):
    with ExitStack() as resources:
        return analyze_case(args, resources)


def analyze_case(args, resources):
    source = args.case / args.input
    exit_path = (args.case / args.exits if args.exits is not None
                 else source.with_name("tccLifetimeExits.csv"))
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
    paths = snapshot_paths(args.case, resources, set(args.until), args.every, end)
    saved = checkpoint_catalog(paths)
    times = iter(cutoff_times(args.until, args.every, end))
    pending = next(times, None)
    samples = {m: Sample() for m in GROUPS}
    tables = ("lifetime_distribution.csv", "lifetime_CM_correlation.csv")
    outputs = tables + SURVIVAL_TABLES + ("pore_loss_rate.csv",)
    if args.plot:
        outputs += ("lifetime_CM.png", "lifetime_survival.png", "pore_loss_rate.png")
    inputs = {source.resolve(), exit_path.resolve()} | {c.path.resolve() for c in saved}
    if any((target / name).resolve() in inputs for name in outputs):
        raise ValueError("an input file would be overwritten by an output")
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

        labels = []

        def emit(label):
            labels.append(label)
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

        # In an event-free tail, saved observations still define useful grid cutoffs.
        grid_end = max(last_death, saved[-1].time if saved else 0)
        while pending is not None and (args.every is None or end is not None
                                       or not strictly_after(float(pending), grid_end)):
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
        selected_snapshots = write_survival(labels, saved, source, exit_path, stage, args.plot)
        write_pore_risk(selected_snapshots, stage, args.plot)
        for name in outputs:
            os.replace(stage / name, target / name)
    print(f"Completed episodes at {label}: {samples['ALL'].count}. Outputs: {target}")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--case", type=Path, default=Path("."))
    parser.add_argument("--input", type=Path, default=Path("postProcessing/tccLifetimeEvents.csv"),
                        help="event CSV, relative to case or absolute")
    parser.add_argument("--exits", type=Path, help="member-exit CSV, default: tccLifetimeExits.csv beside input")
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
