#!/usr/bin/env python3
"""Score primer-trimmer plate outputs against simulate.py ground truth.

Pairs `truth/sample_NNN.tsv` with trimmed `sample_NNN.*` files in an output directory and aligns
each kept positive read (edlib, infix) to its source construct to measure signed 5'/3' boundary
offsets, orientation, and exact F1 at 0, +-2, and +-5 bp tolerances.
"""

from __future__ import annotations

import argparse
import csv
import json
import statistics
import sys
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

import edlib

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import iter_fastx, revcomp, sample_stem  # noqa: E402

POSITIVE = ("full", "trunc5", "trunc3")
NEGATIVE = ("no_fwd", "no_rev", "no_primers", "random")

_SEQS: dict[str, str] = {}  # construct sequences, shared with forked workers


def resolve_pairs(ds_dir: Path, trimmed_dir: Path, max_samples: int | None) -> list[tuple[Path, Path]]:
    truth_files = sorted((ds_dir / "truth").glob("*.tsv"))
    if not truth_files:
        raise FileNotFoundError(f"No truth/*.tsv files found in {ds_dir}")
    if max_samples and max_samples > 0:
        truth_files = truth_files[:max_samples]
    trimmed_by_stem = {sample_stem(p): p for p in trimmed_dir.iterdir() if p.is_file()}
    pairs = []
    for tf in truth_files:
        stem = sample_stem(tf)
        if stem not in trimmed_by_stem:
            raise FileNotFoundError(f"Missing trimmed output for {stem} in {trimmed_dir}")
        pairs.append((tf, trimmed_by_stem[stem]))
    return pairs


def align(job: tuple[str, str, str, int, int]) -> tuple[str, int, int, bool]:
    rid, seq, cid, ins_start, ins_end = job
    target = _SEQS[cid]
    if not seq:
        return rid, len(target), len(target), False
    fw = edlib.align(seq, target, mode="HW", task="locations")
    rc = edlib.align(revcomp(seq), target, mode="HW", task="locations")
    forward = fw["editDistance"] <= rc["editDistance"]
    start, end = (fw if forward else rc)["locations"][0]
    return rid, start - ins_start, ins_end - (end + 1), forward


def score(ds_dir: Path, trimmed_dir: Path, *, tolerance: int = 2, threads: int = 8,
          max_samples: int | None = None, per_read: Path | None = None) -> dict[str, float | int]:
    with (ds_dir / "constructs.tsv").open() as fh:
        constructs = {r["construct_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
    pairs = resolve_pairs(ds_dir, trimmed_dir, max_samples)
    r2c: dict[str, str] = {}
    for tf, _ in pairs:
        with tf.open() as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                r2c[r["read_id"]] = r["construct_id"]

    _SEQS.clear()
    _SEQS.update((h.split()[0], s) for h, s, _ in iter_fastx(ds_dir / "constructs.fasta"))
    n_class = Counter(constructs[c]["class"] for c in r2c.values())

    kept_class: Counter[str] = Counter()
    jobs: list[tuple[str, str, str, int, int]] = []
    seen: set[str] = set()
    for _, tr_file in pairs:
        for header, seq, _ in iter_fastx(tr_file):
            rid = header.split()[0]
            if rid not in r2c:
                raise ValueError(f"Read {rid!r} in {tr_file} is not in truth TSV")
            if rid in seen:
                raise ValueError(f"Read {rid!r} output more than once in {tr_file}")
            seen.add(rid)
            c = constructs[r2c[rid]]
            kept_class[c["class"]] += 1
            if c["class"] in POSITIVE:
                jobs.append((rid, seq, c["construct_id"], int(c["ins_start"]), int(c["ins_end"])))

    if threads <= 1 or len(jobs) < 512:
        results = [align(j) for j in jobs]
    else:
        with Pool(threads) as pool:
            results = pool.map(align, jobs, chunksize=256)

    correct_class: Counter[str] = Counter()
    off5, off3, n_exact, n_w2, n_w5, n_rev = [], [], 0, 0, 0, 0
    rows = []
    for rid, o5, o3, fwd in results:
        cls = constructs[r2c[rid]]["class"]
        ok = fwd and abs(o5) <= tolerance and abs(o3) <= tolerance
        correct_class[cls] += ok
        off5.append(o5)
        off3.append(o3)
        n_exact += fwd and o5 == 0 and o3 == 0
        n_w2 += fwd and abs(o5) <= 2 and abs(o3) <= 2
        n_w5 += fwd and abs(o5) <= 5 and abs(o3) <= 5
        n_rev += not fwd
        rows.append((rid, cls, o5, o3, int(fwd), int(ok)))

    n_pos = sum(n_class[c] for c in POSITIVE)
    n_neg = sum(n_class[c] for c in NEGATIVE)
    kept = sum(kept_class.values())
    kept_pos = len(results)
    tp = sum(correct_class.values())
    denom = kept + n_pos
    out: dict[str, float | int] = {
        "scored_samples": len(pairs), "n_reads": len(r2c), "n_positive": n_pos, "n_negative": n_neg,
        "kept": kept, "kept_positive": kept_pos, "kept_negative": kept - kept_pos, "correct": tp,
        "precision": tp / kept if kept else 0.0,
        "recall": tp / n_pos if n_pos else 0.0,
        "f1": 2 * tp / denom if denom else 0.0,
        "f1_tol0": 2 * n_exact / denom if denom else 0.0,
        "f1_tol2": 2 * n_w2 / denom if denom else 0.0,
        "f1_tol5": 2 * n_w5 / denom if denom else 0.0,
        "negative_rejection": 1 - (kept - kept_pos) / n_neg if n_neg else float("nan"),
        "pct_exact": 100 * n_exact / kept_pos if kept_pos else float("nan"),
        "pct_within_2": 100 * n_w2 / kept_pos if kept_pos else float("nan"),
        "pct_within_5": 100 * n_w5 / kept_pos if kept_pos else float("nan"),
        "pct_wrong_orientation": 100 * n_rev / kept_pos if kept_pos else float("nan"),
        "median_offset_5p": statistics.median(off5) if off5 else float("nan"),
        "median_offset_3p": statistics.median(off3) if off3 else float("nan"),
        "mean_abs_offset_5p": statistics.fmean(map(abs, off5)) if off5 else float("nan"),
        "mean_abs_offset_3p": statistics.fmean(map(abs, off3)) if off3 else float("nan"),
    }
    if tolerance not in (0, 2, 5):
        out[f"pct_within_{tolerance}"] = 100 * tp / kept_pos if kept_pos else float("nan")
    for c in POSITIVE:
        out[f"recall_{c}"] = correct_class[c] / n_class[c] if n_class[c] else float("nan")
    for c in NEGATIVE:
        out[f"kept_frac_{c}"] = kept_class[c] / n_class[c] if n_class[c] else float("nan")

    if per_read:
        with per_read.open("w") as fh:
            fh.write("read_id\tclass\toffset_5p\toffset_3p\tforward\tcorrect\n")
            fh.writelines("\t".join(map(str, r)) + "\n" for r in rows)
    return out


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("-d", "--dataset", type=Path, required=True, help="simulate.py profile directory")
    p.add_argument("-i", "--trimmed", type=Path, required=True, help="directory of trimmed sample_NNN outputs")
    p.add_argument("--max-samples", type=int, default=0, help="score first K samples (0 = all)")
    p.add_argument("--tolerance", type=int, default=2, help="max |boundary offset| (bp) counted as correct")
    p.add_argument("--per-read", type=Path, help="optional per-read offsets TSV")
    p.add_argument("-t", "--threads", type=int, default=8)
    args = p.parse_args()
    print(json.dumps(score(args.dataset, args.trimmed, tolerance=args.tolerance, threads=args.threads,
                           max_samples=args.max_samples or None, per_read=args.per_read), indent=2))


if __name__ == "__main__":
    main()
