#!/usr/bin/env python3
"""
Recapitate SLiM tree sequences, add neutral mutations, and plot TMRCA along the
sequence for Figure 2 of the Quantitative Plant Biology review.

By default, the script looks for tree sequences matching:
    Self_off*.trees

For each run, it:
1. loads the SLiM tree sequence,
2. recapitates with msprime,
3. adds neutral mutations,
4. chooses two haploid samples from two distinct diploid individuals,
5. computes the TMRCA of those two lineages along the genome,
6. writes one PNG and one PDF plot.

The y-axis is shown on a log scale to match the manuscript figure.
"""

from __future__ import annotations

import argparse
import glob
import pathlib
import random
import re
from typing import Tuple

import matplotlib.pyplot as plt
import msprime
import numpy as np
import pyslim
import tskit
from matplotlib.ticker import LogFormatterMathtext, LogLocator

FONT_BASE = 12
TITLE_SIZE = FONT_BASE + 1
LABEL_SIZE = FONT_BASE
TICK_SIZE = FONT_BASE - 1
LINE_W = 1.4
SPINE_W = 1.0
TICK_LEN = 4.0
FIG_W, FIG_H = 9.5, 3.3

plt.rcParams.update({
    "font.size": FONT_BASE,
    "axes.titlesize": TITLE_SIZE,
    "axes.labelsize": LABEL_SIZE,
    "xtick.labelsize": TICK_SIZE,
    "ytick.labelsize": TICK_SIZE,
    "lines.linewidth": LINE_W,
    "axes.linewidth": SPINE_W,
    "xtick.major.size": TICK_LEN,
    "ytick.major.size": TICK_LEN,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "axes.unicode_minus": True,
    "savefig.dpi": 400,
})

LOG_Y = True
Y_BOTTOM = 800
Y_TOP = None

NE_RECAP = 10_000
MUT_RATE = 1e-8
SEED_BASE = 43
WITHIN_INDIVIDUAL = False

FNPAT = re.compile(
    r".*Self_off(?P<off>\d+)_self(?P<s1>[0-9\.]+)-(?P<s2>[0-9\.]+)"
    r"_r(?P<rec>[0-9eE\.\-]+)_N(?P<N>\d+)_rep(?P<rep>\d+)\.trees$"
)


def parse_meta(path: str) -> Tuple[int, float, int, float, float, int]:
    match = FNPAT.match(path)
    if not match:
        raise ValueError(f"Unrecognized filename: {path}")
    return (
        int(match.group("off")),
        float(match.group("rec")),
        int(match.group("N")),
        float(match.group("s1")),
        float(match.group("s2")),
        int(match.group("rep")),
    )


def add_neutral_mutations(ts: tskit.TreeSequence, rate: float, seed: int) -> tskit.TreeSequence:
    """Add neutral mutations with a SLiM-compatible mutation model when available."""
    if hasattr(msprime, "sim_mutations"):
        if hasattr(msprime, "SLiMMutationModel"):
            model = msprime.SLiMMutationModel(type=1)  # SLiM mutation type m1 has id=1
            return msprime.sim_mutations(ts, rate=rate, random_seed=seed, model=model, keep=True)
        return msprime.sim_mutations(ts, rate=rate, random_seed=seed, keep=True)
    return msprime.mutate(ts, rate=rate, random_seed=seed, keep=True)


def pick_two_nodes(ts: tskit.TreeSequence, within_individual: bool) -> Tuple[int, int]:
    """
    Return two sample node IDs.

    If within_individual is False (the manuscript setting), select one haploid node
    from each of two distinct diploid individuals.
    """
    samples = ts.samples()
    individuals = {}
    for node_id in samples:
        ind_id = ts.node(node_id).individual
        if ind_id != tskit.NULL:
            individuals.setdefault(ind_id, []).append(node_id)

    ind_ids = [ind_id for ind_id, nodes in individuals.items() if len(nodes) >= 1]
    if len(ind_ids) < (1 if within_individual else 2):
        raise RuntimeError("Not enough sample individuals in the tree sequence.")

    rng = random.Random(SEED_BASE)
    if within_individual:
        ind_id = rng.choice(ind_ids)
        nodes = individuals[ind_id]
        if len(nodes) < 2:
            a = rng.choice(nodes)
            b = rng.choice(nodes)
        else:
            a, b = rng.sample(nodes, 2)
        return a, b

    ind1, ind2 = rng.sample(ind_ids, 2)
    a = rng.choice(individuals[ind1])
    b = rng.choice(individuals[ind2])
    return a, b


def process_one(ts_path: pathlib.Path, seed_offset: int, recomb_rate: float, within_individual: bool):
    """Load one SLiM .trees file and return genomic positions and pairwise TMRCA."""
    ts = tskit.load(str(ts_path))
    ts = pyslim.recapitate(
        ts,
        ancestral_Ne=NE_RECAP,
        recombination_rate=recomb_rate,
        random_seed=SEED_BASE + seed_offset,
    ).simplify()
    ts = add_neutral_mutations(ts, rate=MUT_RATE, seed=SEED_BASE + 10_000 + seed_offset)

    a, b = pick_two_nodes(ts, within_individual=within_individual)

    lefts = [0.0]
    tmrca = []
    last_left = 0.0
    for tree in ts.trees(tracked_samples=[a, b]):
        if tree.interval.left != last_left:
            lefts.append(tree.interval.left)
        tmrca.append(tree.tmrca(a, b))
        last_left = tree.interval.left

    lefts.append(ts.sequence_length)
    tmrca.append(tmrca[-1] if tmrca else 0.0)
    return np.array(lefts), np.array(tmrca)


def fmt_rec(rate: float) -> str:
    return f"{rate:.0e}"


def plot_one(path: str) -> None:
    off, rec, N, s1, s2, _rep = parse_meta(path)
    pos, tmrca = process_one(
        pathlib.Path(path),
        seed_offset=off,
        recomb_rate=rec,
        within_individual=WITHIN_INDIVIDUAL,
    )

    if len(tmrca) > 1:
        print(
            f"{path}: TMRCA min/median/max = "
            f"{np.min(tmrca):.1f} / {np.median(tmrca):.1f} / {np.max(tmrca):.1f}"
        )
    else:
        print(f"{path}: single-segment TMRCA = {tmrca[0]:.1f}")

    fig, ax = plt.subplots(figsize=(FIG_W, FIG_H), constrained_layout=True)

    if LOG_Y:
        tmrca_plot = np.where(tmrca > 0, tmrca, np.nan)
        ax.step(pos, tmrca_plot, where="post", linewidth=LINE_W)
        if off > 0:
            ax.axhline(off, linestyle="--", color="red", linewidth=LINE_W * 0.9)
        ax.set_yscale("log")

        bottom_auto = float(np.nanmin(tmrca_plot))
        bottom = Y_BOTTOM if Y_BOTTOM is not None else max(1.0, bottom_auto * 0.9)
        top_auto = float(np.nanmax(tmrca_plot))
        top = (top_auto * 1.05) if Y_TOP is None else Y_TOP
        ax.set_ylim(bottom=bottom, top=top)
        ax.yaxis.set_major_locator(LogLocator(base=10.0, numticks=10))
        ax.yaxis.set_major_formatter(LogFormatterMathtext(base=10.0))
        ax.yaxis.set_minor_locator(LogLocator(base=10.0, subs=np.arange(2, 10) * 0.1, numticks=12))
    else:
        ax.step(pos, tmrca, where="post", linewidth=LINE_W)
        if off > 0:
            ax.axhline(off, linestyle="--", color="red", linewidth=LINE_W * 0.9)
        ax.set_ylim(bottom=0)

    ax.set_xlabel("Genomic position (bp)", labelpad=2)
    ax.set_ylabel("TMRCA (generations; log scale)" if LOG_Y else "TMRCA (generations)", labelpad=2)
    ax.margins(x=0)
    ax.tick_params(width=SPINE_W, length=TICK_LEN)
    for spine in ax.spines.values():
        spine.set_linewidth(SPINE_W)

    who = "two haploid samples from two diploid individuals"
    if off == 0:
        title = f"Constant outcrossing-like regime (s={s1}), r={rec:.1e}, N={N}; {who}"
    else:
        title = (
            f"Recent selfing transition ({s1}->{s2}), {off:,} generations before sampling, "
            f"r={rec:.1e}, N={N}; {who}"
        )
    ax.set_title(title, pad=8)

    base = f"tmrca_self_{s1}_{s2}_off{off}_r{fmt_rec(rec)}_N{N}"
    fig.savefig(f"{base}.png")
    fig.savefig(f"{base}.pdf")
    plt.close(fig)
    print(f"Wrote {base}.png and {base}.pdf")


def main() -> None:
    parser = argparse.ArgumentParser(description="Plot TMRCA along the genome for the Figure 2 review scenarios.")
    parser.add_argument(
        "--pattern",
        default="Self_off*.trees",
        help="Glob pattern for input tree-sequence files (default: Self_off*.trees)",
    )
    args = parser.parse_args()

    trees = sorted(glob.glob(args.pattern))
    if not trees:
        raise SystemExit(f"No tree sequences found for pattern: {args.pattern}")

    for path in trees:
        plot_one(path)


if __name__ == "__main__":
    main()
