#!/usr/bin/env python3
"""Run primer trimmers concurrently across 96-sample simulate.py plates; time, score, and plot.

Times all 4 workflows (`primerpincer`, `cutadapt`, `primerpincer_qc`, `cutadapt_chopper`) across
each 96-sample plate, runs `edlib` accuracy/boundary scoring strictly on the pure trimmers
(`primerpincer` and `cutadapt`), and renders main + supplementary figures.
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ALL_TOOLS, AMPLICONS, DEFAULT_ROOT, REPO, build_tool_cmd, run_timed, write_tsv  # noqa: E402
from plot import render_figures  # noqa: E402
from score import score  # noqa: E402

SCORED_TOOLS = {"primerpincer", "cutadapt"}


def discover_default_datasets(root: Path) -> list[Path]:
    return [
        root / amp / prof
        for amp in AMPLICONS
        for prof in ("ont_sup", "hifi")
        if (root / amp / prof / "meta.json").exists()
    ]


def main() -> None:
    cpus = os.cpu_count() or 8
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("-d", "--datasets", type=Path, nargs="+", default=None,
                   help="simulate.py profile dirs (default: auto-discover 16s & operon under ~/projects/primerpincer/datasets)")
    p.add_argument("-o", "--out-dir", type=Path, default=DEFAULT_ROOT / "results")
    p.add_argument("--tools", nargs="+", choices=list(ALL_TOOLS), default=list(ALL_TOOLS))
    p.add_argument("--error-rates", type=float, nargs="+", default=[0.05, 0.10, 0.15, 0.20, 0.25])
    p.add_argument("--overlap", type=int, default=6)
    p.add_argument("--window", type=int, default=100, help="primerpincer -w")
    p.add_argument("--tolerance", type=int, default=2)
    p.add_argument("-j", "--jobs", type=int, default=cpus, help=f"concurrent sample jobs [{cpus}]")
    p.add_argument("-t", "--threads", type=int, default=1, help="threads per sample job [1]")
    p.add_argument("--score-samples", type=int, default=4,
                   help="samples scored with edlib for pure trimmers (4 = 100k reads; 0 = all; -1 = skip scoring)")
    p.add_argument("--keep-outputs", action="store_true", help="keep trimmed .fastq.gz outputs on disk")
    p.add_argument("--primerpincer-bin", default=str(REPO / "target/release/primerpincer"))
    args = p.parse_args()

    datasets = args.datasets or discover_default_datasets(DEFAULT_ROOT / "datasets")
    if not datasets:
        raise SystemExit("No datasets found; run benchmark/simulate.py first or pass -d <dir>...")

    score_threads = max(1, min(cpus, max(args.jobs * args.threads, 8)))
    summary = args.out_dir / "summary.tsv"
    rows: list[dict] = []

    for ds in datasets:
        meta = json.loads((ds / "meta.json").read_text())
        label = f"{meta['amplicon']}_{meta['profile']}"
        inputs = sorted((ds / "reads").glob("*.fastq.gz"))
        if not inputs:
            raise FileNotFoundError(f"No reads/*.fastq.gz found in {ds}")
        total_reads = int(meta["reads"])

        for tool in args.tools:
            for e in args.error_rates:
                point_dir = args.out_dir / label / f"{tool}_e{e:.2f}"
                if point_dir.exists():
                    shutil.rmtree(point_dir)
                point_dir.mkdir(parents=True)

                def run_one(inp: Path, _pdir: Path = point_dir, _tool: str = tool, _e: float = e) -> tuple[float, float]:
                    return run_timed(build_tool_cmd(
                        _tool, reads=inp, out=_pdir / inp.name,
                        fwd=meta["forward"], rev=meta["reverse"],
                        error_rate=_e, overlap=args.overlap, window=args.window,
                        min_len=meta["min_insert"], max_len=meta["max_insert"], min_q=meta["min_q"],
                        threads=args.threads, primerpincer_bin=args.primerpincer_bin,
                    ))

                t0 = time.perf_counter()
                with ThreadPoolExecutor(max_workers=min(args.jobs, len(inputs))) as pool:
                    timings = list(pool.map(run_one, inputs))
                plate_wall = time.perf_counter() - t0

                res = ({} if (args.score_samples < 0 or tool not in SCORED_TOOLS) else score(
                    ds, point_dir, tolerance=args.tolerance, threads=score_threads,
                    max_samples=args.score_samples or None,
                ))
                if not args.keep_outputs:
                    shutil.rmtree(point_dir, ignore_errors=True)

                tps = total_reads / plate_wall if plate_wall > 0 else float("nan")
                rows.append({
                    "dataset": label, "amplicon": meta["amplicon"], "profile": meta["profile"],
                    "n_samples": len(inputs), "total_reads": total_reads, "jobs": min(args.jobs, len(inputs)),
                    "threads": args.threads, "tool": tool, "error_rate": e, "plate_wall_s": plate_wall,
                    "reads_per_s": tps, "sum_sample_s": sum(w for w, _ in timings),
                    "peak_rss_mb": max(r for _, r in timings), **res,
                })
                acc_msg = (f"P={res['precision']:.4f} R={res['recall']:.4f} exact={res['pct_exact']:.1f}%"
                           if res else "timing-only")
                print(f"{label:15s} {tool:16s} e={e:.2f}  {acc_msg:34s}  plate={plate_wall:.2f}s "
                      f"({tps / 1e3:,.0f}k reads/s)", flush=True)
                write_tsv(summary, rows)

    print(f"Wrote {summary}")
    render_figures(summary, args.out_dir)


if __name__ == "__main__":
    main()
