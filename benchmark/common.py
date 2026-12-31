"""Shared presets and helpers for the primerpincer accuracy & throughput benchmark."""

from __future__ import annotations

import csv
import gzip
import math
import shlex
import shutil
import subprocess
import tempfile
import time
from pathlib import Path
from typing import Iterator

REPO = Path(__file__).resolve().parent.parent
DEFAULT_ROOT = Path.home() / "projects/primerpincer"

FWD_PRIMER = "AGRGTTYGATYMTGGCTCAG"      # 27F (20 nt)
REV_PRIMER = "RGYTACCTTGTTACGACTT"       # 1492R (19 nt)
REV_PRIMER_2241R = "ACCRCCCCAGTHRAACT"   # 2241R (17 nt, MIrROR 23S reverse)

ALL_TOOLS = ("primerpincer", "cutadapt", "primerpincer_qc", "cutadapt_chopper")

AMPLICONS: dict[str, dict] = {
    "16s": {
        "forward": FWD_PRIMER,
        "reverse": REV_PRIMER,
        "min_insert": 1200,
        "max_insert": 1700,
        "min_q": 15.0,
    },
    "operon": {
        "forward": FWD_PRIMER,
        "reverse": REV_PRIMER_2241R,
        "min_insert": 3500,
        "max_insert": 5200,
        "min_q": 15.0,
    },
}

IUPAC = {
    "A": "A", "C": "C", "G": "G", "T": "T",
    "R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC",
    "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT",
}
_RC = str.maketrans("ACGTRYSWKMBDHVNacgtryswkmbdhvn", "TGCAYRSWMKVHDBNtgcayrswmkvhdbn")


def revcomp(seq: str) -> str:
    return seq.translate(_RC)[::-1]


def open_text(path: Path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def sample_stem(path: Path) -> str:
    name = path.name
    for suf in (".fastq.gz", ".fq.gz", ".fasta.gz", ".fa.gz", ".fastq", ".fq", ".fasta", ".fa", ".tsv"):
        if name.endswith(suf):
            return name[: -len(suf)]
    return path.stem


def iter_fastx(path: Path) -> Iterator[tuple[str, str, str]]:
    """Yield (full_header, seq, qual) from FASTA/FASTQ (qual is '' for FASTA); multi-line FASTA ok."""
    with open_text(path) as fh:
        first = fh.read(1)
        if not first:
            return
        if first == "@":
            header = first + fh.readline()
            while header:
                seq, _, qual = fh.readline(), fh.readline(), fh.readline()
                yield header[1:].rstrip("\n"), seq.rstrip("\n"), qual.rstrip("\n")
                header = fh.readline()
        else:
            header, chunks = (first + fh.readline())[1:].rstrip("\n"), []
            for line in fh:
                if line.startswith(">"):
                    yield header, "".join(chunks), ""
                    header, chunks = line[1:].rstrip("\n"), []
                else:
                    chunks.append(line.strip())
            yield header, "".join(chunks), ""


def download(url: str, dest: Path) -> Path:
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    part = dest.with_suffix(dest.suffix + ".part")
    print(f"Downloading {url} -> {dest}", flush=True)
    subprocess.run(["curl", "-fSL", "--retry", "5", "-C", "-", "-o", str(part), url], check=True)
    part.replace(dest)
    return dest


def in_silico_pcr(templates: Path, out: Path, *, fwd: str, rev: str, threads: int) -> None:
    """seqkit amplicon -r len(F)+1:-(len(R)+1) returns the product with both primers cut off.

    shortcut: exact IUPAC primer-site match only (seqkit -m rejects degenerate primers); templates with
    primer-site mismatches are left out.
    """
    region = f"{len(fwd) + 1}:-{len(rev) + 1}"
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w") as fh:
        subprocess.run(
            ["seqkit", "amplicon", "-j", str(threads), "-F", fwd, "-R", rev, "-r", region, str(templates)],
            check=True, stdout=fh,
        )


def build_tool_cmd(
    tool: str,
    *,
    reads: Path,
    out: Path,
    fwd: str,
    rev: str,
    error_rate: float,
    overlap: int,
    window: int,
    min_len: int,
    max_len: int,
    min_q: float,
    threads: int,
    primerpincer_bin: str,
) -> list[str] | str:
    if tool == "primerpincer":
        return [primerpincer_bin, "-i", str(reads), "-o", str(out), "-f", fwd, "-r", rev,
                "-e", str(error_rate), "-O", str(overlap), "-w", str(window), "-t", str(threads), "-Q"]
    if tool == "cutadapt":
        return ["cutadapt", "--quiet", "-j", str(threads), "-g", f"{fwd}...{revcomp(rev)}", "--revcomp",
                "-e", str(error_rate), "-O", str(overlap), "--discard-untrimmed", "-o", str(out), str(reads)]
    if tool == "primerpincer_qc":
        return [primerpincer_bin, "-i", str(reads), "-o", str(out), "-f", fwd, "-r", rev,
                "-e", str(error_rate), "-O", str(overlap), "-w", str(window),
                "-m", str(min_len), "-M", str(max_len), "-q", str(min_q), "-t", str(threads), "-Q"]
    if tool == "cutadapt_chopper":
        adapter = shlex.quote(f"{fwd}...{revcomp(rev)}")
        return (
            f"cutadapt --quiet -j {threads} -g {adapter} --revcomp -e {error_rate} -O {overlap} "
            f"--discard-untrimmed {shlex.quote(str(reads))} "
            f"| chopper -q {min_q} -l {min_len} --maxlength {max_len} -t {threads} 2>/dev/null "
            f"| pigz -1 -p {threads} > {shlex.quote(str(out))}"
        )
    raise ValueError(f"Unknown tool {tool!r}")


def run_timed(cmd: list[str] | str) -> tuple[float, float]:
    """Run argv list or bash pipeline string under GNU time; return (wall_sec, peak_rss_mb)."""
    argv = ["bash", "-c", f"set -euo pipefail; {cmd}"] if isinstance(cmd, str) else cmd
    time_bin = shutil.which("/usr/bin/time") or shutil.which("gtime")
    if not time_bin:
        t0 = time.perf_counter()
        subprocess.run(argv, check=True)
        return time.perf_counter() - t0, float("nan")
    with tempfile.NamedTemporaryFile(suffix=".time", delete=False) as tf:
        tpath = Path(tf.name)
    try:
        subprocess.run([time_bin, "-f", "%e\t%M", "-o", str(tpath), *argv], check=True)
        wall, rss_kb = tpath.read_text().strip().splitlines()[-1].split("\t")
        return float(wall), float(rss_kb) / 1024.0
    finally:
        tpath.unlink(missing_ok=True)


def write_tsv(path: Path, rows: list[dict]) -> None:
    if not rows:
        return
    fieldnames = list(dict.fromkeys(k for r in rows for k in r))
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow({
                k: ("NA" if (v := r.get(k)) is None or (isinstance(v, float) and math.isnan(v))
                    else (f"{v:.5g}" if isinstance(v, float) else v))
                for k in fieldnames
            })
