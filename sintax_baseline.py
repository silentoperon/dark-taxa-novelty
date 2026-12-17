"""The bar to clear: SINTAX, the classifier a practitioner actually runs.

`baseline.py` is a FLOOR. It asks whether a model has learned anything that
counting four-letter words does not already carry. This file is a BAR. SINTAX
(Edgar 2016) is in daily use for exactly this decision -- its bootstrap
confidence is the field's standard signal for "this read is not in the
database" -- and it reads the same reference group labels the 4-mer centroid
reads. Clearing the floor is not the same as being useful; clearing the bar is.

    python sintax_baseline.py                 # on the sequences as they are
    python sintax_baseline.py --crop 300      # every sequence cut to 300 bases

WHY ONE RANK AND NOT A FULL LINEAGE
This set has one level: the reference group. SINTAX is given exactly that, so
it has the same knowledge as the 4-mer centroid and no more. A deeper taxonomy
would give it information no other method here receives.

WHY A QUERY WITH NO RESULT SCORES ZERO
Unplaceable is the most novel thing there is, so an empty answer is the lowest
confidence rather than a missing value. On these files every query gets one, so
the choice does not move the number; it is stated because it would on sparser
data.

WHAT THE SEED COSTS
SINTAX bootstraps, so its answer has a seed. On these files, seeds 1 to 5 give
0.8957, 0.8916, 0.8926, 0.8929 and 0.8947 on the whole sequence: a span of
0.0041 around a mean of 0.8935. Any run is bit-stable -- the same seed gives the
same number, and `--threads` does not change it -- but a difference under 0.004
between two methods measured here is not a difference. The published row uses
seed 1, which is the default.

The intervals come from `baseline.py`'s own `interval`, so they are computed
the same way as the floor's and the two can be read side by side.

Needs numpy, and vsearch on the PATH (`brew install vsearch`, or see
https://github.com/torognes/vsearch). Tested with vsearch 2.32.0.
"""
from __future__ import annotations

import argparse
import json
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

from baseline import auc, groep_van, interval, lees

VEILIG = re.compile(r"[^A-Za-z0-9_.-]")


def schrijf_db(pad: Path, ref, groepen, knip) -> None:
    """Reference FASTA with the group in the header, the way SINTAX wants it."""
    with open(pad, "w") as f:
        for i, ((_, seq), groep) in enumerate(zip(ref, groepen)):
            f.write(f">r{i};tax=d:Life,g:{VEILIG.sub('_', groep)};\n"
                    f"{knip(seq)}\n")


def schrijf_vragen(pad: Path, rijen, knip) -> None:
    with open(pad, "w") as f:
        for i, (_, seq) in enumerate(rijen):
            f.write(f">q{i}\n{knip(seq)}\n")


def vertrouwen(tsv: Path, n: int) -> np.ndarray:
    """Bootstrap confidence at the one rank; no result scores zero."""
    uit = np.zeros(n, dtype=np.float64)
    for lijn in open(tsv):
        kol = lijn.rstrip("\n").split("\t")
        i = int(kol[0][1:])
        beste = 0.0
        for stuk in (kol[1] if len(kol) > 1 else "").split(","):
            if stuk.startswith("g:") and "(" in stuk:
                try:
                    beste = float(stuk[stuk.index("(") + 1:stuk.index(")")])
                except ValueError:
                    pass
        uit[i] = beste
    return uit


def main() -> int:
    p = argparse.ArgumentParser()
    p.add_argument("--crop", type=int, default=0,
                   help="cut every sequence to this many bases (0 = leave it)")
    p.add_argument("--dir", default=".",
                   help="the directory holding the set (rRNA is in the root)")
    p.add_argument("--depth", type=int, default=0,
                   help="at most this many reference rows per group "
                        "(0 = all); the CO1 set carries 40")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--randseed", type=int, default=1,
                   help="vsearch's bootstrap seed; see the note below")
    a = p.parse_args()

    if shutil.which("vsearch") is None:
        print("vsearch is not on the PATH; see the module docstring",
              file=sys.stderr)
        return 1

    knip = (lambda s: s[:a.crop]) if a.crop else (lambda s: s)
    hier = Path(a.dir)
    ref = lees(str(hier / "reference.fasta"))
    groepen = [l.strip() for l in open(hier / "reference.groups")]
    if len(groepen) != len(ref):
        print("reference.groups does not fit reference.fasta", file=sys.stderr)
        return 1

    if a.depth:
        # The depth axis: the first N rows of each group, in file order, so
        # everybody gets the same subset without sharing a seed.
        gezien, houd = {}, []
        for i, g in enumerate(groepen):
            gezien[g] = gezien.get(g, 0) + 1
            if gezien[g] <= a.depth:
                houd.append(i)
        ref = [ref[i] for i in houd]
        groepen = [groepen[i] for i in houd]

    werk = Path(tempfile.mkdtemp(prefix="sintax-bar-"))
    schrijf_db(werk / "db.fasta", ref, groepen, knip)

    def scoor(pad):
        rijen = lees(pad)
        schrijf_vragen(werk / "q.fasta", rijen, knip)
        subprocess.run(
            ["vsearch", "--sintax", str(werk / "q.fasta"),
             "--db", str(werk / "db.fasta"), "--sintax_cutoff", "0.0",
             "--threads", str(a.threads), "--randseed", str(a.randseed),
             "--quiet", "--tabbedout", str(werk / "out.tsv")], check=True)
        return (vertrouwen(werk / "out.tsv", len(rijen)),
                np.array([groep_van(k) for k, _ in rijen]))

    sk, tk = scoor(str(hier / "known.fasta"))
    sn, tn = scoor(str(hier / "novel.fasta"))

    lengte = f"{a.crop} bases" if a.crop else "whole sequence"
    diep = f", {a.depth} per group" if a.depth else ""
    try:
        versie = json.load(open(hier / "benchmark.json"))["version"]
    except (OSError, KeyError, ValueError):
        versie = "?"
    print(f"\n  dark-taxa-novelty v{versie}   SINTAX bootstrap, {lengte}{diep}")
    print(f"  {len(sk)} known against {len(sn)} novel, {len(ref)} reference "
          f"rows in {len(set(groepen))} groups")
    print(f"\n  AUC                      {auc(sk, sn):.4f}")
    for eenheid in ("rijen", "taxa"):
        lo, hi = interval(sk, sn, tk, tn, eenheid)
        label = "rows" if eenheid == "rijen" else "taxa"
        print(f"  95% over {label:<16}[{lo:.4f}, {hi:.4f}]")
    print(f"  guessing                 0.5000\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
