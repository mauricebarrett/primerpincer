#!/usr/bin/env python3
"""Download and benchmark two real raw untrimmed 16S mock-community datasets (no GTDB-Tk needed).

Datasets:
  1. gutmock_ont       — ZymoBIOMICS D6331 GutMock (ONT R10.4.1 Dorado SUP v5.2.0, 4 replicates)
  2. atcc_msa1003_hifi — ATCC MSA-1003 20-Strain Staggered Mix (PacBio Kinnex-16S Revio HiFi, 4 replicates)

Extracts primer-free V1-V9 16S references from official mock assemblies via `seqkit amplicon`,
benchmarks all 4 workflows (`primerpincer`, `cutadapt`, `primerpincer_qc`, `cutadapt_chopper`),
evaluates retention, length distributions, on-target %, orientation %, and reference-level 5'/3'
boundary accuracy via `minimap2`, and writes `real_summary.tsv` + `fig_s3_real_lengths.png`.
"""

from __future__ import annotations

import argparse
import gzip
import os
import shlex
import shutil
import statistics
import subprocess
import sys
import time
import zipfile
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (  # noqa: E402
    ALL_TOOLS,
    DEFAULT_ROOT,
    FWD_PRIMER,
    REPO,
    REV_PRIMER,
    build_tool_cmd,
    download,
    in_silico_pcr,
    iter_fastx,
    open_text,
    run_timed,
    write_tsv,
)
from plot import TRIM_SPECS, init_headless_mpl, plot_theme  # noqa: E402

# 1. ZymoBIOMICS D6331 GutMock (ONT R10.4.1 SUP v5.2.0, SQK-MAB114.24)
D6331_ZIP_URL = "https://s3.amazonaws.com/zymo-files/BioPool/D6331.refseq.zip"
GUTMOCK_BAMS = {
    "rep1": "https://ont-open-data.s3.amazonaws.com/zymo_16s_2025.09/basecalls/GutMock/MAB114/sup/rep1/FBB38036_bam_pass_674d971e_5417eff2_0.bam",
    "rep2": "https://ont-open-data.s3.amazonaws.com/zymo_16s_2025.09/basecalls/GutMock/MAB114/sup/rep2/FBB38036_bam_pass_674d971e_5417eff2_0.bam",
    "rep3": "https://ont-open-data.s3.amazonaws.com/zymo_16s_2025.09/basecalls/GutMock/MAB114/sup/rep3/FBC30060_bam_pass_ca957908_9759ccf5_0.bam",
    "rep4": "https://ont-open-data.s3.amazonaws.com/zymo_16s_2025.09/basecalls/GutMock/MAB114/sup/rep4/FBC30060_bam_pass_ca957908_9759ccf5_0.bam",
}

# 2. ATCC MSA-1003 20-Strain Staggered Mix (PacBio Kinnex-16S Revio HiFi)
_PACBIO_BASE = "https://downloads.pacbcloud.com/public/dataset/Kinnex-16S/DATA-ATCC-MSA1003-96plex-Revio/3-Demux/bcM0001/fastq_files"
ATCC_FASTQS = {
    "rep1": f"{_PACBIO_BASE}/m84028_231022_011753_s3.Kinnex16S_Fwd_01--Kinnex16S_Rev_13.hifi_reads.fastq.gz",
    "rep2": f"{_PACBIO_BASE}/m84028_231022_011753_s3.Kinnex16S_Fwd_01--Kinnex16S_Rev_14.hifi_reads.fastq.gz",
    "rep3": f"{_PACBIO_BASE}/m84028_231022_011753_s3.Kinnex16S_Fwd_01--Kinnex16S_Rev_15.hifi_reads.fastq.gz",
    "rep4": f"{_PACBIO_BASE}/m84028_231022_011753_s3.Kinnex16S_Fwd_01--Kinnex16S_Rev_16.hifi_reads.fastq.gz",
}
ATCC_ASSEMBLIES = [
    ("GCF_000005845.2", "ASM584v2"), ("GCF_000010505.1", "ASM1050v1"),
    ("GCF_000015985.1", "ASM1598v1"), ("GCF_000007645.1", "ASM764v1"),
    ("GCF_000007465.2", "ASM746v2"), ("GCF_000008005.1", "ASM800v1"),
    ("GCF_000016965.1", "ASM1696v1"), ("GCF_001294675.1", "ASM129467v1"),
    ("GCF_000013465.1", "ASM1346v1"), ("GCF_000007265.1", "ASM726v1"),
    ("GCF_004794235.2", "ASM479423v2"), ("GCF_000231215.1", "ASM23121v1"),
    ("GCF_000008525.1", "ASM852v1"), ("GCF_000014425.1", "ASM1442v1"),
    ("GCF_000008805.1", "ASM880v1"), ("GCF_000012825.1", "ASM1282v1"),
    ("GCF_000010425.1", "ASM1042v1"), ("GCF_000008565.1", "ASM856v1"),
    ("GCF_000172575.2", "ASM17257v2"), ("GCF_000154225.1", "ASM15422v1"),
]

REAL_LABELS = {
    "gutmock_ont": "Zymo D6331 GutMock\nONT R10.4.1 SUP",
    "atcc_msa1003_hifi": "ATCC MSA-1003\nPacBio Kinnex-16S HiFi",
}


def stream_fastq_subset(stream_cmd: str, dest: Path, max_reads: int) -> None:
    """Stream raw FASTQ lines from `stream_cmd` into `dest` (.fastq.gz), stopping cleanly at `max_reads`."""
    if dest.exists() and dest.stat().st_size > 0:
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_suffix(dest.suffix + ".part")
    proc = subprocess.Popen(["bash", "-c", stream_cmd], stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    assert proc.stdout is not None
    written = 0
    try:
        with gzip.open(part, "wt", compresslevel=1) as out:
            while (max_reads <= 0 or written < max_reads) and (h := proc.stdout.readline()):
                seq, plus, qual = proc.stdout.readline(), proc.stdout.readline(), proc.stdout.readline()
                if not qual:
                    break
                out.write(h + seq + plus + qual)
                written += 1
    finally:
        if proc.poll() is None:
            proc.terminate()
        rc = proc.wait()
    if written == 0 or (max_reads <= 0 and rc != 0):
        part.unlink(missing_ok=True)
        raise RuntimeError(f"Failed streaming {dest.name} (rc={rc}, wrote={written})")
    part.replace(dest)
    print(f"  -> cached {dest.name}: {written:,} raw reads", flush=True)


def build_primer_free_references(genomes_fasta: Path, out_fasta: Path, *, threads: int) -> int:
    """Extract deduplicated primer-free V1-V9 16S references via `seqkit amplicon -r 21:-20`."""
    raw_pcr = out_fasta.with_suffix(".raw_pcr.fna")
    in_silico_pcr(genomes_fasta, raw_pcr, fwd=FWD_PRIMER, rev=REV_PRIMER, threads=threads)
    seen_seqs: set[str] = set()
    records: list[tuple[str, str]] = []
    for hdr, seq, _ in iter_fastx(raw_pcr):
        s = seq.upper()
        if 1200 <= len(s) <= 1700 and s not in seen_seqs:
            seen_seqs.add(s)
            records.append((f"ref_{len(records) + 1:03d}_{hdr.split()[0]}", s))
    raw_pcr.unlink(missing_ok=True)
    if not records:
        raise RuntimeError(f"No 27F/1492R amplicons extracted from {genomes_fasta}")
    with out_fasta.open("w") as fh:
        for rid, s in records:
            fh.write(f">{rid}\n{s}\n")
    return len(records)


def prepare_gutmock_ont(root: Path, *, max_reads: int, threads: int) -> Path:
    ds = root / "gutmock_ont"
    ref_fa = ds / "ref/true_amplicons.fasta"
    if not ref_fa.exists():
        print("\n=== Preparing Zymo D6331 GutMock reference 16S amplicons ===", flush=True)
        zpath = download(D6331_ZIP_URL, ds / "ref/D6331.refseq.zip")
        concat_fa = ds / "ref/_all_genomes.fna"
        with zipfile.ZipFile(zpath) as zf, concat_fa.open("wb") as out:
            for member in sorted(zf.namelist()):
                if "/genomes/" in f"/{member}" and member.endswith((".fasta", ".fa", ".fna")):
                    shutil.copyfileobj(zf.open(member), out)
                    out.write(b"\n")
        n_refs = build_primer_free_references(concat_fa, ref_fa, threads=threads)
        concat_fa.unlink(missing_ok=True)
        print(f"  -> extracted {n_refs} unique V1-V9 16S reference amplicons", flush=True)
    for rep, url in GUTMOCK_BAMS.items():
        stream_fastq_subset(
            f"curl -fsSL {shlex.quote(url)} | samtools fastq -@ 4 -",
            ds / f"reads/{rep}.fastq.gz",
            max_reads,
        )
    return ds


def prepare_atcc_msa1003_hifi(root: Path, *, max_reads: int, threads: int) -> Path:
    ds = root / "atcc_msa1003_hifi"
    ref_fa = ds / "ref/true_amplicons.fasta"
    if not ref_fa.exists():
        print("\n=== Preparing ATCC MSA-1003 reference 16S amplicons ===", flush=True)
        concat_fa = ds / "ref/_all_genomes.fna"
        concat_fa.parent.mkdir(parents=True, exist_ok=True)
        with concat_fa.open("w") as out:
            for gcf, asm in ATCC_ASSEMBLIES:
                digits = gcf.split("_", 1)[1].split(".", 1)[0]
                url = (f"https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/{digits[0:3]}/{digits[3:6]}/{digits[6:9]}/"
                       f"{gcf}_{asm}/{gcf}_{asm}_genomic.fna.gz")
                gz = download(url, ds / f"ref/genomes/{gcf}.fna.gz")
                with open_text(gz) as src:
                    shutil.copyfileobj(src, out)
                    out.write("\n")
        n_refs = build_primer_free_references(concat_fa, ref_fa, threads=threads)
        concat_fa.unlink(missing_ok=True)
        print(f"  -> extracted {n_refs} unique V1-V9 16S reference amplicons", flush=True)
    for rep, url in ATCC_FASTQS.items():
        stream_fastq_subset(
            f"curl -fsSL {shlex.quote(url)} | gzip -dc",
            ds / f"reads/{rep}.fastq.gz",
            max_reads,
        )
    return ds


def paf_boundary_offsets(qlen: int, qstart: int, qend: int, tlen: int, tstart: int, tend: int) -> tuple[int, int]:
    """Signed 5' and 3' boundary offsets vs primer-free reference (>0 over-trimmed; <0 primer left)."""
    return tstart - qstart, (tlen - tend) - (qlen - qend)


def evaluate_paf(paf_path: Path, kept_reads: int) -> dict[str, float | int]:
    best_by_read: dict[str, tuple[int, str, int, int, int, int, int, int]] = {}
    with paf_path.open() as fh:
        for line in fh:
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 12:
                continue
            qname = cols[0]
            qlen, qstart, qend, strand = int(cols[1]), int(cols[2]), int(cols[3]), cols[4]
            tlen, tstart, tend, matches = int(cols[6]), int(cols[7]), int(cols[8]), int(cols[9])
            if (tend - tstart) < 0.5 * tlen:
                continue
            prev = best_by_read.get(qname)
            if prev is None or matches > prev[0]:
                best_by_read[qname] = (matches, strand, qlen, qstart, qend, tlen, tstart, tend)

    mapped = len(best_by_read)
    off5, off3, n_plus, n_w2, n_w5 = [], [], 0, 0, 0
    for _, strand, qlen, qstart, qend, tlen, tstart, tend in best_by_read.values():
        if strand == "+":
            n_plus += 1
            o5, o3 = paf_boundary_offsets(qlen, qstart, qend, tlen, tstart, tend)
            off5.append(o5)
            off3.append(o3)
            n_w2 += abs(o5) <= 2 and abs(o3) <= 2
            n_w5 += abs(o5) <= 5 and abs(o3) <= 5

    return {
        "mapped_reads": mapped,
        "pct_on_target": 100.0 * mapped / kept_reads if kept_reads else 0.0,
        "pct_forward_strand": 100.0 * n_plus / mapped if mapped else float("nan"),
        "pct_within_2": 100.0 * n_w2 / n_plus if n_plus else float("nan"),
        "pct_within_5": 100.0 * n_w5 / n_plus if n_plus else float("nan"),
        "mean_abs_offset_5p": statistics.fmean(map(abs, off5)) if off5 else float("nan"),
        "mean_abs_offset_3p": statistics.fmean(map(abs, off3)) if off5 else float("nan"),
    }


LEN_MIN, LEN_MAX = 1360, 1530


def render_real_length_figure(length_counts: list[dict], out_path: Path) -> None:
    if not length_counts:
        return
    init_headless_mpl()
    import pandas as pd
    from plotnine import (
        aes,
        expand_limits,
        facet_grid,
        geom_area,
        geom_line,
        ggplot,
        labs,
        scale_color_manual,
        scale_fill_manual,
        theme,
    )

    df = pd.DataFrame(length_counts)
    df = df[df["tool"].isin(TRIM_SPECS)].copy()
    if df.empty:
        return

    ds_cats = [REAL_LABELS.get(d, d) for d in dict.fromkeys(df["dataset"])]
    present_tools = [k for k in TRIM_SPECS if k in set(df["tool"])]
    tool_cats = [TRIM_SPECS[k][0] for k in present_tools]
    colors = {TRIM_SPECS[k][0]: TRIM_SPECS[k][1] for k in present_tools}

    df["ds_lbl"] = pd.Categorical(df["dataset"].map(lambda d: REAL_LABELS.get(d, d)), categories=ds_cats, ordered=True)
    df["tool_lbl"] = pd.Categorical(df["tool"].map(lambda k: TRIM_SPECS[k][0]), categories=tool_cats, ordered=True)

    p = ggplot(df, aes("length_bp", "count", color="tool_lbl", fill="tool_lbl"))

    fig_w = 4.5 * max(1, len(tool_cats)) + 1.4
    fig_h = 2.9 * max(1, len(ds_cats)) + 1.0
    p = (
        p
        + geom_area(alpha=0.22, size=0)
        + geom_line(size=0.8)
        + facet_grid("ds_lbl ~ tool_lbl", scales="free_y")
        + expand_limits(y=0)
        + scale_color_manual(values=colors)
        + scale_fill_manual(values=colors)
        + labs(
            x="Trimmed read length (bp)",
            y="Read count",
            title="Trimmed V1-V9 16S read lengths on real mock communities",
        )
        + plot_theme(fig_w, fig_h)
        + theme(legend_position="none")
    )
    out_path.parent.mkdir(parents=True, exist_ok=True)
    p.save(str(out_path), dpi=300, verbose=False)
    print(f"Wrote {out_path}", flush=True)


def benchmark_real_dataset(ds: Path, out_dir: Path, args) -> tuple[list[dict], list[dict]]:
    ref_fa = ds / "ref/true_amplicons.fasta"
    inputs = sorted((ds / "reads").glob("*.fastq.gz"))
    if not inputs or not ref_fa.exists():
        raise FileNotFoundError(f"Expected ref/true_amplicons.fasta and reads/*.fastq.gz in {ds}")

    raw_reads = sum(1 for inp in inputs for _ in iter_fastx(inp))
    mm_preset = "map-hifi" if "hifi" in ds.name else "map-ont"
    eval_threads = max(1, min(os.cpu_count() or 8, max(args.jobs * args.threads, 8)))

    rows: list[dict] = []
    hists: list[dict] = []
    for tool in args.tools:
        tdir = out_dir / "real_work" / ds.name / tool
        if tdir.exists():
            shutil.rmtree(tdir)
        tdir.mkdir(parents=True)

        def run_one(inp: Path, _tdir: Path = tdir, _tool: str = tool) -> tuple[float, float]:
            return run_timed(build_tool_cmd(
                _tool, reads=inp, out=_tdir / inp.name, fwd=FWD_PRIMER, rev=REV_PRIMER,
                error_rate=args.error_rate, overlap=args.overlap, window=args.window,
                min_len=args.min_length, max_len=args.max_length, min_q=args.min_q,
                threads=args.threads, primerpincer_bin=args.primerpincer_bin,
            ))

        t0 = time.perf_counter()
        with ThreadPoolExecutor(max_workers=min(args.jobs, len(inputs))) as pool:
            timings = list(pool.map(run_one, inputs))
        wall = time.perf_counter() - t0

        trimmed_files = sorted(tdir.glob("*.fastq.gz"))
        lengths = [len(seq) for tf in trimmed_files for _, seq, _ in iter_fastx(tf)]
        kept = len(lengths)
        if lengths:
            q25, q50, q75 = (statistics.quantiles(lengths, n=4) if len(lengths) >= 4
                             else (lengths[0], statistics.median(lengths), lengths[-1]))
            if tool in TRIM_SPECS:
                counts = Counter(lengths)
                for bp in range(LEN_MIN, LEN_MAX + 1):
                    hists.append({"dataset": ds.name, "tool": tool, "length_bp": bp, "count": counts[bp]})
        else:
            q50, q75, q25 = float("nan"), float("nan"), float("nan")

        paf = tdir / "aln.paf"
        with paf.open("w") as pfh:
            if kept > 0:
                subprocess.run(
                    ["minimap2", "-x", mm_preset, "--secondary=no", "-t", str(eval_threads),
                     str(ref_fa), *(str(f) for f in trimmed_files)],
                    check=True, stdout=pfh, stderr=subprocess.DEVNULL,
                )
        paf_stats = evaluate_paf(paf, kept)
        if not args.keep_outputs:
            shutil.rmtree(tdir, ignore_errors=True)

        row = {
            "dataset": ds.name, "n_replicates": len(inputs), "tool": tool,
            "wall_s": wall, "reads_per_s": raw_reads / wall if wall > 0 else float("nan"),
            "peak_rss_mb": max(r for _, r in timings), "raw_reads": raw_reads, "kept_reads": kept,
            "pct_retained": 100.0 * kept / raw_reads if raw_reads else 0.0,
            "median_len_bp": q50, "iqr_len_bp": q75 - q25, **paf_stats,
        }
        rows.append(row)
        print(f"{ds.name:18s} {tool:16s}  kept={row['pct_retained']:5.1f}%  med={q50:6.0f}bp  "
              f"on_target={paf_stats['pct_on_target']:5.1f}%  within2={paf_stats['pct_within_2']:5.1f}%  "
              f"{wall:.2f}s", flush=True)
    return rows, hists


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--datasets", nargs="+", choices=["gutmock_ont", "atcc_msa1003_hifi"],
                   default=["gutmock_ont", "atcc_msa1003_hifi"])
    p.add_argument("--dataset-dirs", type=Path, nargs="+", default=None,
                   help="benchmark pre-staged real dataset dir(s) directly (skips downloads)")
    p.add_argument("--data-dir", type=Path, default=DEFAULT_ROOT / "real_datasets")
    p.add_argument("-o", "--out-dir", type=Path, default=DEFAULT_ROOT / "results")
    p.add_argument("--tools", nargs="+", choices=list(ALL_TOOLS), default=list(ALL_TOOLS))
    p.add_argument("--max-reads-per-rep", type=int, default=100_000, help="raw reads cached per replicate (0 = all)")
    p.add_argument("--error-rate", type=float, default=0.15)
    p.add_argument("--overlap", type=int, default=6)
    p.add_argument("--window", type=int, default=200, help="primerpincer -w on raw unclipped reads [200]")
    p.add_argument("--min-length", type=int, default=1200)
    p.add_argument("--max-length", type=int, default=1700)
    p.add_argument("--min-q", type=float, default=15.0)
    p.add_argument("-j", "--jobs", type=int, default=4, help="concurrent replicate jobs [4]")
    p.add_argument("-t", "--threads", type=int, default=4, help="threads per replicate job [4]")
    p.add_argument("--keep-outputs", action="store_true")
    p.add_argument("--primerpincer-bin", default=str(REPO / "target/release/primerpincer"))
    args = p.parse_args()

    if args.dataset_dirs:
        ds_dirs = args.dataset_dirs
    else:
        prep = {"gutmock_ont": prepare_gutmock_ont, "atcc_msa1003_hifi": prepare_atcc_msa1003_hifi}
        ds_dirs = [prep[name](args.data_dir, max_reads=args.max_reads_per_rep, threads=args.jobs * args.threads)
                   for name in args.datasets]

    summary = args.out_dir / "real_summary.tsv"
    all_rows, all_hists = [], []
    for ds in ds_dirs:
        rows, hists = benchmark_real_dataset(ds, args.out_dir, args)
        all_rows.extend(rows)
        all_hists.extend(hists)
        write_tsv(summary, all_rows)
    if not args.keep_outputs:
        shutil.rmtree(args.out_dir / "real_work", ignore_errors=True)
    write_tsv(args.out_dir / "real_lengths.tsv", all_hists)
    print(f"Wrote {summary}", flush=True)
    render_real_length_figure(all_hists, args.out_dir / "fig_s3_real_lengths.png")


if __name__ == "__main__":
    main()
