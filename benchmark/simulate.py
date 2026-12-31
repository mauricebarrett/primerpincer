#!/usr/bin/env python3
"""Simulate 96-sample 16S (GTDB) and 16S-ITS-23S operon (MIrROR) amplicon plates with ground truth.

Pipeline: Reference FASTA headers (no metadata TSV needed) -> phylum/genus round-robin selection
(capped at 1-2 genomes/species) -> `seqkit amplicon` (tool-independent in-silico PCR, primers stripped)
-> 7 positive & decoy construct classes -> parallel Badread across N barcoded samples (default 96).
"""

from __future__ import annotations

import argparse
import gzip
import json
import random
import shutil
import subprocess
import sys
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import (  # noqa: E402
    AMPLICONS,
    DEFAULT_ROOT,
    IUPAC,
    download,
    in_silico_pcr,
    iter_fastx,
    open_text,
    revcomp,
)

GTDB_SSU_URL = "https://data.ace.uq.edu.au/public/gtdb/data/releases/release{r}/{r}.0/genomic_files_all/ssu_all_r{r}.fna.gz"
MIRROR_FA_URL = "https://zenodo.org/records/17639192/files/MIrROR_r02.fa"

PROFILES = {
    "ont_sup": ("nanopore2023", "20,2"),
    "hifi": ("pacbio2021", "27,2"),
}

CLASS_FRACS = {
    "full": 0.75,        # flank + F + insert + rc(R) + flank
    "trunc5": 0.05,      # F primer truncated at the read's 5' end (>= --min-overlap nt left)
    "trunc3": 0.05,      # rc(R) primer truncated at the read's 3' end
    "no_fwd": 0.04,      # forward primer missing
    "no_rev": 0.04,      # reverse primer missing
    "no_primers": 0.03,  # insert only
    "random": 0.04,      # random sequence
}
POSITIVE = {"full", "trunc5", "trunc3"}


def parse_taxonomy_header(header: str) -> tuple[str, str, str] | None:
    """Extract (genome_id, diversity_group, species) from GTDB, MIrROR, or custom FASTA headers."""
    seq_id, _, rest = header.partition(" ")
    if "d__" in rest:
        lineage = rest.split("[", 1)[0]
        ranks = dict(tok.strip().split("__", 1) for tok in lineage.split(";") if "__" in tok)
        if ranks.get("d") != "Bacteria" or not ranks.get("p") or not ranks.get("s"):
            return None
        return seq_id.split("~", 1)[0], ranks["p"], ranks["s"]
    parts = seq_id.split("|")
    if len(parts) >= 4 and parts[0] and "_" in parts[3]:
        species = parts[3]
        return parts[0], species.split("_", 1)[0], species
    gid = seq_id.split("~", 1)[0]
    return (gid, gid, gid) if gid else None


def select_genomes_from_fasta(
    fasta: Path, *, n_genomes: int, max_per_species: int, rng: random.Random
) -> set[str]:
    """Select up to `n_genomes` round-robin across phyla/genera, capped at `max_per_species` genomes/species."""
    by_species: dict[str, tuple[str, set[str]]] = {}
    with open_text(fasta) as fh:
        for line in fh:
            if line.startswith(">"):
                parsed = parse_taxonomy_header(line[1:].strip())
                if parsed:
                    gid, group, species = parsed
                    if species not in by_species:
                        by_species[species] = (group, set())
                    by_species[species][1].add(gid)

    pass1: dict[str, list[str]] = defaultdict(list)
    pass2: dict[str, list[str]] = defaultdict(list)
    for species in sorted(by_species):
        group, gids = by_species[species]
        refseq = sorted(g for g in gids if g.startswith(("RS_", "GCF_")))
        other = sorted(g for g in gids if not g.startswith(("RS_", "GCF_")))
        rng.shuffle(refseq)
        rng.shuffle(other)
        capped = (refseq + other)[:max_per_species]
        pass1[group].append(capped[0])
        pass2[group].extend(capped[1:])

    chosen: list[str] = []
    for tier in (pass1, pass2):
        pools = [rng.sample(tier[g], len(tier[g])) for g in sorted(tier) if tier[g]]
        while len(chosen) < n_genomes and any(pools):
            for pool in pools:
                if pool and len(chosen) < n_genomes:
                    chosen.append(pool.pop())
    print(f"Selected {len(chosen)} genomes across {len(pass1)} taxonomic groups "
          f"(from {len(by_species)} species, max {max_per_species}/species)", flush=True)
    return set(chosen)


def extract_templates(fasta: Path, genomes: set[str], max_per_genome: int, out: Path) -> int:
    counts: dict[str, int] = defaultdict(int)
    n = 0
    with out.open("w") as dst:
        for header, seq, _ in iter_fastx(fasta):
            parsed = parse_taxonomy_header(header)
            if not parsed or parsed[0] not in genomes or counts[parsed[0]] >= max_per_genome:
                continue
            counts[parsed[0]] += 1
            n += 1
            dst.write(f">{header.split()[0]}\n{seq.upper()}\n")
    return n


def resolve(primer: str, rng: random.Random) -> str:
    return "".join(rng.choice(IUPAC[b]) for b in primer.upper())


def rand_seq(n: int, rng: random.Random) -> str:
    return "".join(rng.choices("ACGT", k=n))


def build_constructs(inserts: list[tuple[str, str]], *, fwd: str, rev: str, per_insert: int,
                     max_flank: int, min_overlap: int, rng: random.Random) -> list[dict]:
    """Return construct dicts with exact insert coordinates (0-based, end-exclusive)."""
    out: list[dict] = []
    for ins_id, ins in inserts:
        for cls in CLASS_FRACS:
            for _ in range(per_insert):
                left, right = rand_seq(rng.randint(0, max_flank), rng), rand_seq(rng.randint(0, max_flank), rng)
                f, r = resolve(fwd, rng), revcomp(resolve(rev, rng))
                trunc = 0
                if cls == "trunc5":
                    trunc = rng.randint(1, len(f) - min_overlap)
                    left, f = "", f[trunc:]
                elif cls == "trunc3":
                    trunc = rng.randint(1, len(r) - min_overlap)
                    right, r = "", r[: len(r) - trunc]
                elif cls == "no_fwd":
                    f = ""
                elif cls == "no_rev":
                    r = ""
                elif cls in ("no_primers", "random"):
                    f = r = ""
                body = rand_seq(len(ins), rng) if cls == "random" else ins
                seq = left + f + body + r + right
                start = len(left) + len(f)
                out.append({
                    "construct_id": f"c{len(out):07d}", "class": cls, "insert_id": ins_id,
                    "ins_start": start if cls in POSITIVE else -1,
                    "ins_end": start + len(body) if cls in POSITIVE else -1,
                    "length": len(seq), "trunc": trunc, "seq": seq,
                })
    return out


def write_constructs(constructs: list[dict], ds_dir: Path) -> None:
    per_class = defaultdict(int)
    for c in constructs:
        per_class[c["class"]] += 1
    with (ds_dir / "constructs.fasta").open("w") as fa, (ds_dir / "constructs.tsv").open("w") as tsv:
        cols = ["construct_id", "class", "insert_id", "ins_start", "ins_end", "length", "trunc"]
        tsv.write("\t".join(cols) + "\n")
        for c in constructs:
            # Badread samples linear contigs proportionally to length*depth, so depth = weight/length.
            depth = CLASS_FRACS[c["class"]] / per_class[c["class"]] / c["length"]
            fa.write(f">{c['construct_id']} depth={depth * 1e9:.6f}\n{c['seq']}\n")
            tsv.write("\t".join(str(c[k]) for k in cols) + "\n")


def _simulate_sample(
    ds_dir: Path, sample_idx: int, *, profile: str, n_reads: int, mean_len: float, seed: int
) -> None:
    model, identity = PROFILES[profile]
    fq_out = ds_dir / "reads" / f"sample_{sample_idx:03d}.fastq.gz"
    tr_out = ds_dir / "truth" / f"sample_{sample_idx:03d}.tsv"
    qty = int(n_reads * 1.15 * mean_len) + int(mean_len * 20)

    proc = subprocess.Popen(
        [
            "badread", "simulate", "--reference", str(ds_dir / "constructs.fasta"),
            "--quantity", str(qty), "--length", "100000,0", "--identity", identity,
            "--error_model", model, "--qscore_model", model, "--start_adapter", "0,0",
            "--end_adapter", "0,0", "--junk_reads", "0", "--random_reads", "0",
            "--chimeras", "0", "--glitches", "0,0,0", "--seed", str(seed),
        ],
        stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True,
    )
    assert proc.stdout is not None
    written = 0
    try:
        with gzip.open(fq_out, "wt", compresslevel=1) as fq, tr_out.open("w") as tr:
            tr.write("read_id\tconstruct_id\tstrand\n")
            while written < n_reads and (header := proc.stdout.readline()):
                seq, _, qual = proc.stdout.readline(), proc.stdout.readline(), proc.stdout.readline()
                rid, info = header[1:].split()[:2]
                cid, strand = info.split(",")[:2]
                fq.write(f"@{rid}\n{seq}+\n{qual}")
                tr.write(f"{rid}\t{cid}\t{strand[0]}\n")
                written += 1
    finally:
        if proc.poll() is None:
            proc.terminate()
        rc = proc.wait()
    if written < n_reads:
        raise RuntimeError(f"badread failed on sample {sample_idx} (rc={rc}, wrote={written}/{n_reads})")


def run_badread_plate(
    ds_dir: Path, *, profile: str, n_samples: int, reads_per_sample: int, mean_len: float, seed: int, threads: int
) -> None:
    for d in (ds_dir / "reads", ds_dir / "truth"):
        if d.exists():
            shutil.rmtree(d)
        d.mkdir(parents=True)

    with ThreadPoolExecutor(max_workers=max(1, min(threads, n_samples))) as pool:
        futures = [
            pool.submit(
                _simulate_sample, ds_dir, s, profile=profile, n_reads=reads_per_sample,
                mean_len=mean_len, seed=seed + s * 100,
            )
            for s in range(1, n_samples + 1)
        ]
        for fut in futures:
            fut.result()
    print(f"  -> {ds_dir.parent.name}/{ds_dir.name}: {n_samples} samples x {reads_per_sample:,} reads "
          f"({n_samples * reads_per_sample:,} total)", flush=True)


def resolve_reference_fasta(out_root: Path, amplicon: str, gtdb_release: str) -> Path:
    cache = out_root / "cache"
    if amplicon == "16s":
        return download(GTDB_SSU_URL.format(r=gtdb_release), cache / f"ssu_all_r{gtdb_release}.fna.gz")
    return download(MIRROR_FA_URL, cache / "MIrROR_r02.fa")


def simulate_amplicon(amplicon: str, *, src_fasta: Path, amp_seed: int, args) -> None:
    preset = AMPLICONS[amplicon]
    fwd, rev = preset["forward"], preset["reverse"]
    min_ins, max_ins = preset["min_insert"], preset["max_insert"]

    rng = random.Random(amp_seed)
    amp_dir = args.out_dir / amplicon
    amp_dir.mkdir(parents=True, exist_ok=True)
    templates_fa, inserts_fa = amp_dir / "selected_templates.fna", amp_dir / "inserts.fna"

    print(f"\n=== Simulating {amplicon} ({min_ins}-{max_ins} bp) ===", flush=True)
    genomes = select_genomes_from_fasta(
        src_fasta, n_genomes=args.n_genomes, max_per_species=args.max_genomes_per_species, rng=rng
    )
    n = extract_templates(src_fasta, genomes, args.max_operons_per_genome, templates_fa)
    print(f"Extracted {n} {amplicon} template sequences", flush=True)

    in_silico_pcr(templates_fa, inserts_fa, fwd=fwd, rev=rev, threads=args.threads)
    inserts, seen = [], defaultdict(int)
    for header, seq, _ in iter_fastx(inserts_fa):
        if min_ins <= len(seq) <= max_ins:
            sid = header.split()[0]
            seen[sid] += 1
            inserts.append((f"{sid}#{seen[sid]}", seq.upper()))
    if not inserts:
        raise SystemExit(f"No {amplicon} in-silico PCR products in [{min_ins}, {max_ins}] bp")
    print(f"In-silico PCR: {len(inserts)} inserts in [{min_ins}, {max_ins}] bp from {n} templates", flush=True)

    constructs = build_constructs(inserts, fwd=fwd, rev=rev, per_insert=args.constructs_per_insert,
                                  max_flank=args.max_flank, min_overlap=args.min_overlap, rng=rng)
    mean_len = sum(c["length"] for c in constructs) / len(constructs)
    for i, profile in enumerate(args.profiles):
        ds = amp_dir / profile
        ds.mkdir(exist_ok=True)
        write_constructs(constructs, ds)
        run_badread_plate(
            ds, profile=profile, n_samples=args.n_samples, reads_per_sample=args.reads_per_sample,
            mean_len=mean_len, seed=amp_seed + 100_000 * (i + 1), threads=args.threads,
        )
        (ds / "meta.json").write_text(json.dumps({
            "amplicon": amplicon, "profile": profile, "badread": PROFILES[profile],
            "n_samples": args.n_samples, "reads_per_sample": args.reads_per_sample,
            "reads": args.n_samples * args.reads_per_sample, "forward": fwd, "reverse": rev,
            "min_insert": min_ins, "max_insert": max_ins, "min_q": preset["min_q"],
            "n_inserts": len(inserts), "max_genomes_per_species": args.max_genomes_per_species,
            "class_fracs": CLASS_FRACS, "seed": amp_seed,
        }, indent=2) + "\n")


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("-o", "--out-dir", type=Path, default=DEFAULT_ROOT / "datasets")
    p.add_argument("--amplicons", nargs="+", choices=list(AMPLICONS), default=list(AMPLICONS),
                   help="amplicon presets to simulate (default: 16s operon)")
    p.add_argument("--gtdb-release", default="232")
    p.add_argument("--fasta", type=Path, help="local template FASTA(.gz) override (requires single --amplicons value)")
    p.add_argument("--n-genomes", type=int, default=300)
    p.add_argument("--max-genomes-per-species", type=int, default=2)
    p.add_argument("--max-operons-per-genome", type=int, default=2)
    p.add_argument("--constructs-per-insert", type=int, default=2, help="per read class")
    p.add_argument("--max-flank", type=int, default=60, help="random adapter-like flank length 0..N")
    p.add_argument("--min-overlap", type=int, default=6, help="min primer bases kept in trunc5/trunc3 classes")
    p.add_argument("--profiles", nargs="+", choices=list(PROFILES), default=list(PROFILES))
    p.add_argument("--n-samples", type=int, default=96, help="barcoded samples per profile [96]")
    p.add_argument("--reads-per-sample", type=int, default=25_000, help="simulated reads per sample [25000]")
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("-t", "--threads", type=int, default=16)
    args = p.parse_args()

    if args.fasta and len(args.amplicons) != 1:
        p.error("--fasta requires passing a single amplicon via --amplicons {16s|operon}")

    for idx, amplicon in enumerate(args.amplicons):
        src_fasta = args.fasta or resolve_reference_fasta(args.out_dir, amplicon, args.gtdb_release)
        simulate_amplicon(amplicon, src_fasta=src_fasta, amp_seed=args.seed + idx * 1_000_000, args=args)


if __name__ == "__main__":
    main()
