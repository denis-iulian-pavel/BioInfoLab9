#!/usr/bin/env python3
"""
PWM motif scanner (Lab 9 pipeline), extended version of the starter script.

Pipeline:
  1. motif examples -> count matrix          (A/C/G/T counts per position)
  2. counts         -> relative frequency    (count / number of motifs; zero counts
                                              are replaced by --pseudocount, default 1e-9)
  3. frequency      -> log-likelihood        ln(p / background), background = 0.25
  4. slide a window of motif length over every sequence;
     window score = sum of one log-likelihood cell per position
  5. report best windows / windows above a threshold, write a CSV, draw a chart

Examples:
  python3 pwm_motif_scanner.py                              # lab sequence S, built-in motifs
  python3 pwm_motif_scanner.py --motifs motifs.txt --seq AGTCAATGGCTAAGCCATTA
  python3 pwm_motif_scanner.py --fasta genome.fa --both-strands --top 20
  python3 pwm_motif_scanner.py --fasta genome.fa.gz -t 5 --show
"""
import argparse
import csv
import gzip
import math
import os
import sys

import numpy as np

BASES = "ACGT"
CODE = {b: i for i, b in enumerate(BASES)}  # N, R, Y, ... -> 4 (unknown)

LAB_MOTIFS = [
    "ATTCCGAAGTG", "TACGCAATCGA", "CGTGCTTACAG", "GTAATCTGAGC",
    "TGATCAGGCTA", "GACCTAAGGAT", "TCGATATGCCG",
]
LAB_S = "AGTCAATGGCTAAGCCATTA"


# ----------------------------------------------------------------------------- input
def read_motifs(path):
    """One motif per line; '#' and '>' lines are ignored (so a FASTA of motifs works)."""
    with open(path) as fh:
        motifs = [ln.strip().upper() for ln in fh
                  if ln.strip() and not ln.lstrip().startswith(("#", ">"))]
    if not motifs:
        sys.exit(f"error: no motifs found in {path}")
    lengths = {len(m) for m in motifs}
    if len(lengths) != 1:
        sys.exit(f"error: motifs have different lengths: {sorted(lengths)}")
    bad = [m for m in motifs if set(m) - set(BASES)]
    if bad:
        sys.exit(f"error: motifs may only contain A/C/G/T, got: {bad}")
    return motifs


def read_fasta(path):
    """List of (header, sequence). Handles multi-record files and .gz."""
    opener = gzip.open if path.endswith(".gz") else open
    records, name, parts = [], None, []
    with opener(path, "rt") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(parts).upper()))
                name, parts = line[1:].strip() or f"record{len(records) + 1}", []
            elif name is not None:
                parts.append(line)
    if name is not None:
        records.append((name, "".join(parts).upper()))
    if not records:
        sys.exit(f"error: no FASTA records found in {path}")
    return records


def short_names(headers):
    """Short, unique labels: first word of the header, else the gene label before ';'."""
    for pick in (lambda h: h.split()[0] if h.strip() else "record",
                 lambda h: h.split(";")[0].split()[-1] if h.strip() else "record"):
        names = [pick(h) for h in headers]
        if len(set(names)) == len(names):
            return names
    return [f"{n}#{i + 1}" for i, n in enumerate(names)]


# ----------------------------------------------------------------------------- matrices
def count_matrix(motifs):
    """4 x L matrix; rows = A,C,G,T; columns = motif positions."""
    counts = np.zeros((4, len(motifs[0])))
    for m in motifs:
        for i, b in enumerate(m):
            counts[CODE[b], i] += 1
    return counts


def frequency_matrix(counts, n_motifs, pseudocount):
    """count / N, with zero counts replaced by `pseudocount` so ln() stays finite."""
    return np.where(counts == 0, pseudocount, counts) / n_motifs


def log_likelihood_matrix(freq, background):
    """ln(p / q): positive where a base is more likely in the motif than by chance."""
    return np.log(freq / np.asarray(background, dtype=float).reshape(4, 1))


def reverse_complement_pwm(ll):
    """PWM of the opposite strand: reverse the columns, swap A<->T and C<->G."""
    return ll[::-1, ::-1]


def print_matrix(title, m, fmt="{:9.4f}"):
    print(f"\n{title}")
    print("     " + "".join(f"{i + 1:>9}" for i in range(m.shape[1])))
    for r, b in enumerate(BASES):
        print(f"  {b}  " + "".join(fmt.format(v) for v in m[r]))


# ----------------------------------------------------------------------------- scanning
def encode(seq):
    """Sequence -> uint8 codes (A,C,G,T = 0..3, anything else = 4)."""
    lut = np.full(256, 4, dtype=np.uint8)
    for b, i in CODE.items():
        lut[ord(b)] = i
        lut[ord(b.lower())] = i
    return lut[np.frombuffer(seq.encode("ascii", "replace"), dtype=np.uint8)]


def scan(seq, ll):
    """Score of every window start (0-based). Windows that touch an N/ambiguous base -> NaN.

    Vectorised: loop over the L motif positions and add one column of scores at a time,
    instead of looping over millions of windows."""
    L = ll.shape[1]
    n = len(seq) - L + 1
    if n <= 0:
        return np.array([])
    padded = np.vstack([ll, np.full((1, L), np.nan)])  # row 4 = unknown base
    codes = encode(seq)
    scores = np.zeros(n)
    for i in range(L):
        scores += padded[codes[i:i + n], i]
    return scores


def collect_hits(records, results, L, top, threshold):
    """Best windows over all records/strands as (score, record, 1-based pos, strand, window).
    With a threshold and no --top, every window >= threshold is returned."""
    limit = None if (threshold is not None and top is None) else (top or 10)
    hits = []
    for (name, seq), per_strand in zip(records, results):
        for strand, scores in per_strand.items():
            s = np.where(np.isnan(scores), -np.inf, scores)
            idx = np.nonzero(s >= threshold)[0] if threshold is not None else np.arange(len(s))
            if limit is not None and len(idx) > limit:
                idx = idx[np.argpartition(-s[idx], limit - 1)[:limit]]
            hits += [(float(s[k]), name, int(k) + 1, strand, seq[k:k + L])
                     for k in idx if np.isfinite(s[k])]
    hits.sort(key=lambda h: -h[0])
    return hits if limit is None else hits[:limit]


def excel_formula(window, first_row=12):
    """Spreadsheet-style formula for one window, e.g. =B12+C14+... (one cell per position).
    Assumes the log-likelihood matrix starts at column B with rows A,C,G,T from first_row."""
    rows = {b: first_row + i for i, b in enumerate(BASES)}
    cols = [chr(ord("B") + i) for i in range(len(window))]
    return "=" + "+".join(f"{c}{rows[b]}" for c, b in zip(cols, window))


# ----------------------------------------------------------------------------- output
def write_csv(path, records, results, L):
    with open(path, "w", newline="") as fh:
        wr = csv.writer(fh)
        wr.writerow(["record", "strand", "position", "window", "score"])
        for (name, seq), per in zip(records, results):
            for st, scores in per.items():
                for k, sc in enumerate(scores):
                    wr.writerow([name, st, k + 1, seq[k:k + L],
                                 "" if np.isnan(sc) else f"{sc:.6f}"])
    print(f"all scores saved -> {path}")


def plot(records, results, L, hits, out_png, show, title, threshold=None, bins=3000):
    """Short input (<=150 bp): one chart, every DNA letter on the x axis, every score labelled.
    Long input: top panel = whole genome (max score per bin, top hits marked),
    bottom panel = zoom on the best hit with the DNA letters under the line."""
    import matplotlib
    if not show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FixedLocator, FuncFormatter, MaxNLocator

    full = "".join(seq for _, seq in records)
    offsets = np.cumsum([0] + [len(seq) for _, seq in records])[:-1]
    rec_off = {name: int(o) for (name, _), o in zip(records, offsets)}
    strands = [st for st in "+-" if st in results[0]]
    color = {"+": "#1f6fb4", "-": "#d9822b"}
    gx = {st: np.concatenate([o + np.arange(1, len(r[st]) + 1) for o, r in zip(offsets, results)])
          for st in strands}
    gy = {st: np.concatenate([r[st] for r in results]) for st in strands}
    short = len(full) <= 150

    def letters(ax):
        """One DNA letter per tick when zoomed in, plain numbers otherwise."""
        lo, hi = ax.get_xlim()
        if hi - lo <= 150:
            ax.xaxis.set_major_locator(FixedLocator(np.arange(max(1, math.ceil(lo)),
                                                              math.floor(hi) + 1)))
            ax.xaxis.set_major_formatter(FuncFormatter(
                lambda x, _: full[int(round(x)) - 1] if 1 <= round(x) <= len(full) else ""))
            ax.tick_params(axis="x", labelsize=7 if hi - lo > 80 else 10)
        else:
            ax.xaxis.set_major_locator(MaxNLocator(10, integer=True))

    def envelope(x, y):
        """Max score per bin so peaks stay visible at genome scale."""
        if len(y) <= bins * 2:
            return x, y
        b = math.ceil(len(y) / bins)
        m = len(y) // b * b
        yy = np.where(np.isnan(y[:m]), -np.inf, y[:m]).reshape(-1, b).max(axis=1)
        yy[~np.isfinite(yy)] = np.nan
        return x[:m].reshape(-1, b)[:, 0], yy

    hx = lambda h: rec_off[h[1]] + h[2]

    fig, axes = plt.subplots(1 if short else 2, 1, figsize=(14, 4.8 if short else 8.5),
                             squeeze=False)
    axes = axes[:, 0]
    fig.suptitle(title)

    ax = axes[0]
    shown = []
    for st in strands:
        x, y = envelope(gx[st], gy[st])
        shown.append(y)
        ax.plot(x, y, lw=1.6 if short else 0.7, color=color[st], marker="o" if short else None,
                ms=5, label=f"strand {st}")
        if short:
            for xi, yi in zip(gx[st], gy[st]):
                ax.annotate(f"{yi:.2f}", (xi, yi), fontsize=7, xytext=(0, 7),
                            textcoords="offset points", ha="center", color=color[st])
    if hits:
        b = hits[0]
        if short:
            ax.axvspan(hx(b) - 0.5, hx(b) + L - 0.5, color="gold", alpha=0.3,
                       label=f"best window {b[4]}")
        else:
            top = hits[:10]
            ax.scatter([hx(h) for h in top], [h[0] for h in top], marker="v", s=40,
                       color="crimson", zorder=5, label="top hits")
    if len(records) > 1:
        for o in offsets[1:]:
            ax.axvline(o + 0.5, color="grey", ls=":", lw=0.7)
        if len(records) <= 30:
            for (name, seq), o in zip(records, offsets):
                ax.text(o + len(seq) / 2, 1.01, name[:16], transform=ax.get_xaxis_transform(),
                        ha="center", va="bottom", fontsize=7, color="grey")
    if threshold is not None:
        ax.axhline(threshold, color="crimson", ls="--", lw=0.8, label=f"threshold {threshold}")
    ax.set_ylabel("ln-likelihood score")
    ax.set_xlabel("position (each point = window starting at this base)" if short
                  else "genome position (max score per bin)")
    ax.grid(alpha=0.3)
    ax.legend(loc="lower right", fontsize=8)
    if short:
        ax.set_xlim(0.5, len(full) + 0.5)
    ymin = min(np.nanmin(y) for y in shown)
    ymax = max(np.nanmax(y) for y in shown)
    ax.set_ylim(ymin - 2, ymax + (ymax - ymin) * 0.18 + 1)
    letters(ax)
    ax.callbacks.connect("xlim_changed", letters)

    if not short and hits:
        ax2 = axes[1]
        b = hits[0]
        lo, hi = max(1, hx(b) - 45), min(len(full), hx(b) + L + 45)
        for st in strands:
            i0, i1 = np.searchsorted(gx[st], [lo, hi + 1])
            ax2.plot(gx[st][i0:i1], gy[st][i0:i1], color=color[st], marker="o", ms=3, lw=1.1,
                     label=f"strand {st}")
        ax2.axvspan(hx(b) - 0.5, hx(b) + L - 0.5, color="gold", alpha=0.3,
                    label=f"best hit {b[4]} = {b[0]:.2f} ({b[3]})")
        ax2.set_xlim(lo - 0.5, hi + 0.5)
        ax2.set_title(f"Zoom on best hit: {b[1]} position {b[2]} (strand {b[3]})", fontsize=10)
        ax2.set_ylabel("score")
        ax2.grid(alpha=0.3)
        ax2.legend(fontsize=8, loc="lower right")
        letters(ax2)
        ax2.callbacks.connect("xlim_changed", letters)

    fig.tight_layout()
    if out_png:
        fig.savefig(out_png, dpi=150)
        print(f"chart saved -> {out_png}")
    if show:
        plt.show()


# ----------------------------------------------------------------------------- main
def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    src = p.add_mutually_exclusive_group()
    src.add_argument("-f", "--fasta", help="FASTA file to scan (.gz ok, multi-record ok)")
    src.add_argument("-s", "--seq", help="sequence typed on the command line")
    p.add_argument("-m", "--motifs", help="file with motif examples (default: the 7 lab motifs)")
    p.add_argument("--pseudocount", type=float, default=1e-9,
                   help="value used instead of a zero count (lab: 1e-9; try 0.5 or 1 for real data)")
    p.add_argument("--background", type=float, nargs=4, metavar=("A", "C", "G", "T"),
                   default=[0.25] * 4, help="background probabilities (default 0.25 each)")
    p.add_argument("--genome-background", action="store_true",
                   help="use the base composition of the scanned sequence as background")
    p.add_argument("--both-strands", action="store_true", help="also scan the reverse complement")
    p.add_argument("-t", "--threshold", type=float, help="report every window with score >= T")
    p.add_argument("-n", "--top", type=int, help="number of best hits to report (default 10)")
    p.add_argument("-o", "--out", default="output", help="output folder (default ./output)")
    p.add_argument("--excel-row", type=int, default=12,
                   help="spreadsheet row of the 'A' line of the log-likelihood matrix (default 12)")
    p.add_argument("--show", action="store_true", help="open an interactive chart window")
    p.add_argument("--no-plot", action="store_true", help="skip the chart")
    p.add_argument("--csv", action="store_true", help="write the per-window CSV even for > 2 Mb")
    a = p.parse_args(argv)

    motifs = read_motifs(a.motifs) if a.motifs else LAB_MOTIFS
    if a.fasta:
        raw = read_fasta(a.fasta)
        records = list(zip(short_names([h for h, _ in raw]), [s for _, s in raw]))
        label = os.path.basename(a.fasta)
    else:
        records = [("S", (a.seq or LAB_S).upper())]
        label = "S"
    N, L = len(motifs), len(motifs[0])

    bg = np.array(a.background, dtype=float)
    if a.genome_background:
        allc = np.bincount(np.concatenate([encode(s) for _, s in records]), minlength=5)[:4]
        bg = allc / allc.sum()
    bg = bg / bg.sum()

    counts = count_matrix(motifs)
    freq = frequency_matrix(counts, N, a.pseudocount)
    ll = log_likelihood_matrix(freq, bg)

    print(f"{N} motif examples of length {L}; background A,C,G,T = "
          + ", ".join(f"{v:.3f}" for v in bg))
    print_matrix("Count matrix (zeros shown as pseudocount)",
                 np.where(counts == 0, a.pseudocount, counts), "{:9.3g}")
    print_matrix(f"Relative frequency matrix (count / {N})", freq)
    print_matrix("Log-likelihood matrix  ln(p / background)", ll)

    pwms = {"+": ll}
    if a.both_strands:
        pwms["-"] = reverse_complement_pwm(ll)
    results = [{st: scan(seq, m) for st, m in pwms.items()} for _, seq in records]

    total = sum(len(s) for _, s in records)
    print(f"\nScanned {len(records)} record(s), {total:,} bp, "
          f"{sum(len(r['+']) for r in results):,} windows per strand")

    if total <= 200:  # short sequence: every window, like S1, S2, ... in a spreadsheet
        seq = records[0][1]
        print("\nAll windows (+ strand):")
        for k, sc in enumerate(results[0]["+"]):
            w = seq[k:k + L]
            print(f"  S{k + 1:<3}= {w}   score = {sc:10.4f}    excel: {excel_formula(w, a.excel_row)}")

    hits = collect_hits(records, results, L, a.top, a.threshold)
    head = f"windows with score >= {a.threshold}" if a.threshold is not None else "best windows"
    print(f"\nTop {head} ({len(hits)} found):")
    print(f"  {'score':>9}  {'strand':^6}  {'pos':>9}  {'window':<{L}}  record")
    for sc, name, pos, st, w in hits[:50]:
        print(f"  {sc:9.4f}  {st:^6}  {pos:>9}  {w}  {name}")
    if len(hits) > 50:
        print(f"  ... {len(hits) - 50} more (use --top or the CSV)")

    os.makedirs(a.out, exist_ok=True)
    base = os.path.splitext(label.replace(".gz", ""))[0]
    if total > 2_000_000 and not a.csv:
        print("\n(genome > 2 Mb: per-window CSV skipped, add --csv to write it anyway)")
    else:
        print()
        write_csv(os.path.join(a.out, f"{base}_scores.csv"), records, results, L)

    if not a.no_plot:
        plot(records, results, L, hits, os.path.join(a.out, f"{base}_scores.png"), a.show,
             f"PWM scan of {label} ({N} motifs, length {L})", a.threshold)


if __name__ == "__main__":
    main()