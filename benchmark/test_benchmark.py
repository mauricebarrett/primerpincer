#!/usr/bin/env python3
"""Unit checks for taxonomy parsing, species capping, constructs, scoring tolerances, figures, and PAF evaluation."""

from __future__ import annotations

import random
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import iter_fastx, revcomp  # noqa: E402
from plot import render_figures  # noqa: E402
from real_data import evaluate_paf, paf_boundary_offsets, render_real_length_figure  # noqa: E402
from score import score  # noqa: E402
from simulate import (  # noqa: E402
    POSITIVE,
    build_constructs,
    parse_taxonomy_header,
    select_genomes_from_fasta,
    write_constructs,
)


class BenchmarkTests(unittest.TestCase):
    def test_header_parsing_and_species_cap(self) -> None:
        self.assertEqual(
            parse_taxonomy_header(
                "RS_GCF_000213495.1~NZ_1 d__Bacteria;p__Pseudomonadota;g__Escherichia;s__Escherichia coli [ssu_len=1538]"
            ),
            ("RS_GCF_000213495.1", "Pseudomonadota", "Escherichia coli"),
        )
        self.assertIsNone(parse_taxonomy_header("RS_GCF_1~c1 d__Archaea;p__Halobacteriota;s__Haloferax volcanii"))
        self.assertIsNone(parse_taxonomy_header("GB_GCA_1~c1 d__Bacteria;p__Bacillota;s__"))
        self.assertEqual(
            parse_taxonomy_header("GCA_014495985.1|CP061133.1|operon_1|Streptococcus_pyogenes"),
            ("GCA_014495985.1", "Streptococcus", "Streptococcus_pyogenes"),
        )

        with tempfile.TemporaryDirectory() as tmp:
            fa = Path(tmp) / "refs.fa"
            lines = []
            for i in range(2):
                lines.append(f">RS_GCF_0000{i}.1~c1 d__Bacteria;p__Pseudomonadota;s__Escherichia coli\nACGT\n")
            for i in range(6):
                lines.append(f">GB_GCA_0000{i}.1~c1 d__Bacteria;p__Pseudomonadota;s__Escherichia coli\nACGT\n")
            lines.append(">GCF_11111.1|CP1|operon_1|Bacillus_subtilis\nACGT\n")
            lines.append(">GCA_22222.1|CP2|operon_1|Bacteroides_fragilis\nACGT\n")
            fa.write_text("".join(lines))

            picked3 = select_genomes_from_fasta(fa, n_genomes=3, max_per_species=2, rng=random.Random(1))
            self.assertEqual(len(picked3), 3)
            self.assertIn("GCF_11111.1", picked3)
            self.assertIn("GCA_22222.1", picked3)
            self.assertEqual(len(picked3 & {"RS_GCF_00000.1", "RS_GCF_00001.1"}), 1)

            picked_all = select_genomes_from_fasta(fa, n_genomes=10, max_per_species=2, rng=random.Random(1))
            self.assertEqual(picked_all, {"RS_GCF_00000.1", "RS_GCF_00001.1", "GCF_11111.1", "GCA_22222.1"})

    def test_constructs_and_multisample_scoring_tolerances(self) -> None:
        fwd, rev = "AGAGTTTGATCCTGGCTCAG", "GGTTACCTTGTTACGACTT"
        ins = "ACTG" * 50  # 200 bp insert
        constructs = build_constructs(
            [("ins1", ins)], fwd=fwd, rev=rev, per_insert=1, max_flank=10, min_overlap=6, rng=random.Random(7)
        )
        by_cls = {c["class"]: c for c in constructs}

        for cls, c in by_cls.items():
            if cls in POSITIVE:
                self.assertEqual(c["seq"][c["ins_start"]:c["ins_end"]], ins)
            else:
                self.assertEqual((c["ins_start"], c["ins_end"]), (-1, -1))
        self.assertNotIn(fwd, by_cls["random"]["seq"])
        self.assertNotIn(revcomp(rev), by_cls["random"]["seq"])
        self.assertNotIn(fwd, by_cls["no_primers"]["seq"])

        with tempfile.TemporaryDirectory() as tmp:
            ds = Path(tmp)
            write_constructs(constructs, ds)
            truth_dir, out_dir = ds / "truth", ds / "out"
            truth_dir.mkdir()
            out_dir.mkdir()

            with (truth_dir / "sample_001.tsv").open("w") as tr:
                tr.write("read_id\tconstruct_id\tstrand\n")
                for c in constructs:
                    tr.write(f"s1_{c['class']}\t{c['construct_id']}\t+\n")
            with (truth_dir / "sample_002.tsv").open("w") as tr:
                tr.write("read_id\tconstruct_id\tstrand\n")
                tr.write(f"s2_full\t{by_cls['full']['construct_id']}\t+\n")

            # s1_full: exact (0, 0); s1_trunc5: +2 bp at 5'; s1_trunc3: +4 bp at 5' (passes tol5, fails tol2)
            (out_dir / "sample_001.fasta").write_text(
                f">s1_full\n{ins[:80]}\n{ins[80:]}\n"
                f">s1_trunc5\n{ins[2:]}\n"
                f">s1_trunc3\n{ins[4:]}\n"
                f">s1_random\n{by_cls['random']['seq']}\n"
            )
            (out_dir / "sample_002.fasta").write_text(f">s2_full\n{ins}\n")
            self.assertEqual(len(list(iter_fastx(out_dir / "sample_001.fasta"))), 4)

            res1 = score(ds, out_dir, tolerance=2, threads=1, max_samples=1)
            self.assertEqual((res1["scored_samples"], res1["n_positive"], res1["n_negative"]), (1, 3, 4))
            # denom = kept(4) + n_pos(3) = 7; exact=1, w2=2, w5=3
            self.assertAlmostEqual(res1["f1_tol0"], 2 * 1 / 7)
            self.assertAlmostEqual(res1["f1_tol2"], 2 * 2 / 7)
            self.assertAlmostEqual(res1["f1_tol5"], 2 * 3 / 7)
            self.assertEqual(res1["f1"], res1["f1_tol2"])

    def test_render_four_figures_with_unscored_qc_rows(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            tsv = d / "summary.tsv"
            rows = [
                "amplicon\tprofile\ttool\terror_rate\tplate_wall_s\treads_per_s\tf1\tf1_tol0\tf1_tol2\tf1_tol5"
                "\tmean_abs_offset_5p\tmean_abs_offset_3p"
            ]
            for amp in ("16s", "operon"):
                for prof in ("ont_sup", "hifi"):
                    for tool in ("primerpincer", "cutadapt", "primerpincer_qc", "cutadapt_chopper"):
                        for e in (0.10, 0.15, 0.20):
                            if tool in ("primerpincer", "cutadapt"):
                                rows.append(f"{amp}\t{prof}\t{tool}\t{e}\t8.0\t300000\t0.99\t0.94\t0.99\t0.998\t0.03\t0.06")
                            else:
                                rows.append(f"{amp}\t{prof}\t{tool}\t{e}\t9.0\t260000\tNA\tNA\tNA\tNA\tNA\tNA")
            tsv.write_text("\n".join(rows) + "\n")
            figs = render_figures(tsv, d)
            expected = {
                "fig1_f1_accuracy.png",
                "fig2_plate_throughput.png",
                "fig_s1_boundary_error.png",
                "fig_s2_tolerance_sweep.png",
            }
            self.assertEqual({f.name for f in figs}, expected)
            for fig in figs:
                self.assertTrue(fig.exists() and fig.stat().st_size > 0)

    def test_paf_boundary_offsets(self) -> None:
        # Exact trim (even with symmetric 3 bp terminal soft-clip!) -> (0, 0)
        self.assertEqual(paf_boundary_offsets(1460, 0, 1460, 1460, 0, 1460), (0, 0))
        self.assertEqual(paf_boundary_offsets(1460, 3, 1457, 1460, 3, 1457), (0, 0))
        # Left 6 bp of 5' primer attached -> -6; over-trimmed 200 bp off 3' insert -> +200
        self.assertEqual(paf_boundary_offsets(1266, 6, 1266, 1460, 0, 1260), (-6, 200))

        with tempfile.TemporaryDirectory() as tmp:
            paf = Path(tmp) / "test.paf"
            paf.write_text(
                "r1\t1460\t0\t1460\t+\tref1\t1460\t0\t1460\t1450\t1460\t60\n"
                "r2\t1461\t1\t1461\t+\tref1\t1460\t0\t1460\t1448\t1460\t60\n"
                "r3\t1460\t0\t1460\t-\tref1\t1460\t0\t1460\t1445\t1460\t60\n"
            )
            stats = evaluate_paf(paf, kept_reads=4)
            self.assertEqual(stats["mapped_reads"], 3)
            self.assertAlmostEqual(stats["pct_on_target"], 75.0)
            self.assertAlmostEqual(stats["pct_forward_strand"], 200.0 / 3.0)
            self.assertAlmostEqual(stats["pct_within_2"], 100.0)
            self.assertAlmostEqual(stats["mean_abs_offset_5p"], 0.5)

            fig_s3 = Path(tmp) / "fig_s3_real_lengths.png"
            counts = [
                {"dataset": ds, "tool": tool, "length_bp": bp, "count": (500 if bp == 1465 else 0)}
                for ds in ("gutmock_ont", "atcc_msa1003_hifi")
                for tool in ("primerpincer", "cutadapt")
                for bp in range(1360, 1531)
            ]
            render_real_length_figure(counts, fig_s3)
            self.assertTrue(fig_s3.exists() and fig_s3.stat().st_size > 0)


if __name__ == "__main__":
    unittest.main()
