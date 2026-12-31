# PrimerPincer Accuracy, Plate Throughput & Real Mock-Community Benchmark

Benchmark suite evaluating `primerpincer` against `cutadapt` and `cutadapt | chopper` on:
1. **Simulated 96-sample barcoded plates** (`simulate.py` → `run_tools.py` → `plot.py`) for **full-length 16S rRNA (~1.5 kb, GTDB r232)** and **full 16S–ITS–23S rRNA operons (~4.3 kb, MIrROR r02)**.
2. **Real raw untrimmed mock-community sequencing runs** (`real_data.py`) on **ONT R10.4.1 Dorado SUP v5.2.0 (ZymoBIOMICS D6331 GutMock, 4 replicates)** and **PacBio Kinnex-16S Revio HiFi (ATCC MSA-1003, 4 replicates)**.

## Setup

```bash
pixi install -e bench
pixi run build-native
```

## 1. Simulated 96-Sample Plate Benchmark

### Simulate all four 96-sample plates (`16s` & `operon` × `ont_sup` & `hifi`)

Streams GTDB r232 `ssu_all_r232.fna.gz` (`27F` / `1492R`, `1,200–1,700 bp`) and MIrROR r02 `MIrROR_r02.fa` (`27F` / `2241R`, `3,500–5,200 bp`) headers directly (no metadata TSV needed), caps selection at **1–2 genomes per species** round-robin across phyla/genera, extracts true primer-free inserts via `seqkit amplicon`, wraps them into 7 positive and decoy classes, and simulates `96 × 25,000` noisy reads per profile with `badread`:

```bash
pixi run -e bench python benchmark/simulate.py \
  -o /home/maurice/projects/primerpincer/datasets \
  -t 32
```

### Run concurrent plate sweep & render figures

Times all 4 workflows (`primerpincer`, `cutadapt`, `primerpincer_qc`, `cutadapt_chopper`) concurrently across each 96-sample plate, runs `edlib` boundary scoring on the pure trimmers (`primerpincer` and `cutadapt`), and renders main + supplementary figures:

```bash
pixi run -e bench python benchmark/run_tools.py \
  -o /home/maurice/projects/primerpincer/results \
  --error-rates 0.05 0.10 0.15 0.20 0.25 \
  -j 32 -t 1
```

Outputs in `/home/maurice/projects/primerpincer/results/`:
- `summary.tsv` — plate wall time, throughput, peak RSS, precision, recall, F1 (`0`, `±2`, `±5 bp`), decoy rejection, and boundary offsets.
- `fig1_f1_accuracy.png` *(Main Fig 1)* — `2 × 2` F1 accuracy (`±2 bp`), `PrimerPincer` vs. `Cutadapt`.
- `fig2_plate_throughput.png` *(Main Fig 2)* — `2 × 2` 96-sample plate throughput (`thousand reads/s`) across trim-only and full-QC workflows.
- `fig_s1_boundary_error.png` *(Supp Fig S1)* — `2 × 2` log-scale mean primer/insert boundary error (`PrimerPincer` vs. `Cutadapt`).
- `fig_s2_tolerance_sweep.png` *(Supp Fig S2)* — `3 × 4` F1 sensitivity across `Exact (0 bp)`, `±2 bp`, and `±5 bp` tolerances.

Re-render figures anytime from an existing `summary.tsv`:

```bash
pixi run -e bench python benchmark/plot.py \
  -i /home/maurice/projects/primerpincer/results/summary.tsv
```

## 2. Real Biological Mock-Community Benchmark

Downloads raw untrimmed reads (`--max-reads-per-rep 100000` default; `0` = all reads) and official reference genome assemblies for **ZymoBIOMICS D6331 GutMock (ONT R10.4.1 SUP, 4 reps)** and **ATCC MSA-1003 (PacBio Kinnex-16S Revio HiFi, 4 reps)**, extracts tool-independent primer-free V1–V9 16S references via `seqkit amplicon`, benchmarks all 4 workflows, and maps trimmed reads with `minimap2`:

```bash
pixi run -e bench python benchmark/real_data.py \
  --data-dir /home/maurice/projects/primerpincer/real_datasets \
  -o /home/maurice/projects/primerpincer/results \
  -j 4 -t 8
```

Outputs in `/home/maurice/projects/primerpincer/results/`:
- `real_summary.tsv` — wall time, retention %, median/IQR length, on-target mapping %, `5' → 3'` orientation %, and reference-level `±2 bp` / `±5 bp` boundary accuracy.
- `fig_s3_real_lengths.png` *(Supp Fig S3)* — trimmed V1–V9 16S length distributions.

## 3. Unit Checks

```bash
pixi run -e bench python -m unittest discover -s benchmark -p "test_*.py" -v
```
