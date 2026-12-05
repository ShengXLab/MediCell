"""Regression checks for explicit population selection (synthetic panel/VCF)."""
import contextlib
import gzip
import hashlib
import io
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import medicell
from script.helpers import ld_contracts as ld

PANEL = "sample pop super_pop gender\nS1 CEU EUR male\nS2 CHB EAS female\nS3 YRI AFR female\nS4 GBR EUR male\n"


class PopulationTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix="medicell-population-test-")
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.panel = self.root / "reference.panel"
        self.panel.write_text(PANEL)
        self.output = self.root / "samples.txt"

    def parse(self, *flags, step="extractLD"):
        argv = ["--output-dir", str(self.root / "out"), "--cell-types", "B", "--steps", step]
        if step == "extractLD":
            argv += ["--snp-annot-pattern", "annot.chr{chr}.txt", "--g1000-vcf-pattern", "chr{chr}.vcf.gz"]
        with contextlib.redirect_stderr(io.StringIO()):
            return medicell.parse_args(argv + list(flags))

    def select(self, tokens, text=PANEL):
        self.panel.write_text(text)
        ld.population_samples(str(self.panel), tokens, str(self.output))
        return self.output.read_text().splitlines()

    def test_union_preserves_panel_order(self):
        self.assertTrue(callable(getattr(ld, "population_samples", None)), "population selector is missing")
        self.assertEqual(self.select("EUR,EAS"), ["S1", "S2", "S4"])
        self.assertEqual(self.select("EUR,CEU"), ["S1", "S4"])
        self.assertEqual(self.select("GBR,CEU"), ["S1", "S4"])

    def test_normalization_and_derived_label(self):
        args = self.parse("--ld-populations", " eur, EAS ", "--g1000-panel", str(self.panel))
        self.assertEqual(args.ld_populations, ["EUR", "EAS"])
        self.assertEqual(args.ld_panel_id, "EUR_EAS")
        args = self.parse("--ld-populations", "EUR", "--g1000-panel", str(self.panel), "--ld-panel-id", "CUSTOM")
        self.assertEqual(args.ld_panel_id, "CUSTOM")

    def test_documented_label_reuse(self):
        fresh = self.parse("--ld-populations", "EUR,EAS", "--g1000-panel", str(self.panel))
        cached = self.parse("--ld-dosage-dir", "/tmp/already_subset_dosages", "--ld-panel-id", "EUR_EAS")
        build = self.parse("--ld-panel-id", "EUR_EAS", step="buildLD")
        self.assertEqual([fresh.ld_panel_id, cached.ld_panel_id, build.ld_panel_id], ["EUR_EAS"] * 3)

    def test_no_implicit_ancestry_for_cached_ld(self):
        with self.assertRaises(SystemExit):
            self.parse(step="buildLD")
        self.assertEqual(self.parse("--ld-panel-id", "MY_PANEL", step="buildLD").ld_panel_id, "MY_PANEL")
        self.assertEqual(self.parse("--gwas-population", "EUR", step="buildLD").ld_panel_id, "EUR")
        self.assertEqual(self.parse(step="normExp").ld_panel_id, "unspecified")

    def test_ambiguous_or_incomplete_sources_fail(self):
        for flags in [[], ["--ld-populations", "EUR"], ["--g1000-panel", str(self.panel)],
                      ["--ld-populations", "EUR", "--g1000-panel", str(self.panel), "--g1000-samples", "samples.txt"]]:
            with self.subTest(flags=flags), self.assertRaises(SystemExit):
                self.parse(*flags)
        args = self.parse("--g1000-samples", "custom.txt", "--ld-panel-id", "CUSTOM")
        self.assertEqual(args.g1000_samples, "custom.txt")

    def test_invalid_population_tokens_fail(self):
        for tokens in ["EUR,", ",EUR", "EUR,,EAS", "EUR,eur", "EUR,TYPO", "EUR;EAS"]:
            with self.subTest(tokens=tokens), self.assertRaises(SystemExit):
                self.parse("--ld-populations", tokens, "--g1000-panel", str(self.panel))

    def test_invalid_panels_fail(self):
        self.assertTrue(callable(getattr(ld, "population_samples", None)), "population selector is missing")
        for text, tokens in [(PANEL, "EUR,TYPO"), (PANEL, "CHB"),
                             ("sample pop\nS1 CEU\nS2 GBR\n", "EUR"),
                             (PANEL + "S1 CEU EUR male\n", "EUR"),
                             (PANEL + "S5 CEU\n", "EUR")]:
            with self.subTest(text=text, tokens=tokens), self.assertRaises(ValueError):
                self.select(tokens, text)

    def test_cached_dosages_cannot_claim_population_filtering(self):
        args = self.parse("--ld-dosage-dir", "/tmp/cache", "--ld-panel-id", "CUSTOM")
        self.assertEqual(args.ld_panel_id, "CUSTOM")
        with self.assertRaises(SystemExit):
            self.parse("--ld-dosage-dir", "/tmp/cache", "--ld-populations", "EUR", "--g1000-panel", str(self.panel))

    def test_manual_sample_validation_is_preserved(self):
        available = self.root / "available.txt"
        wanted = self.root / "wanted.txt"
        available.write_text("S1\nS2\nS3\n")
        wanted.write_text("S3\nS1\n")
        ld.samples(str(wanted), str(available), str(self.output))
        self.assertEqual(self.output.read_text(), "S3\nS1\n")
        for text in ["S1\nS1\n", "S1\nMISSING\n", "S1\n"]:
            wanted.write_text(text)
            with self.assertRaises(ValueError):
                ld.samples(str(wanted), str(available), str(self.output))

    def test_real_extraction_and_collision_guard(self):
        bcf = shutil.which("bcftools")
        if not bcf:
            self.skipTest("bcftools is not on PATH; run in imlatools for integration coverage")
        self.assertTrue(callable(getattr(ld, "population_samples", None)), "population selector is missing")
        vcf = self.root / "reference.vcf"
        vcf.write_text("##fileformat=VCFv4.2\n##contig=<ID=10,length=1000>\n"
                       "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
                       "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\tS4\n"
                       "10\t100\trs1\tA\tG\t.\tPASS\t.\tGT\t0/0\t0/1\t1/1\t0/1\n")
        annot = self.root / "annot.txt"
        annot.write_text("chromosome\tpos\tvarID\tref_vcf\talt_vcf\trsid\n10\t100\t10_100_A_G\tA\tG\trs1\n")
        dosage = self.root / "dosage"
        cov = self.root / "cov"
        env = dict(os.environ, MC_LD_DOSAGE_DIR=str(dosage), MC_LD_COV_DIR=str(cov),
                   MC_SNP_ANNOT_PATTERN=str(annot), MC_G1000_VCF_PATTERN=str(vcf),
                   MC_G1000_PANEL=str(self.panel), MC_LD_POPULATIONS="EUR", MC_G1000_SAMPLES="",
                   MC_LD_PANEL_ID="EUR", MC_CHROMS="10", MC_GENOME_BUILD="GRCh37",
                   MC_LD_SKIP_EXTRACT="0", MC_CORES="1", MC_BCFTOOLS=bcf)
        command = ["bash", str(ROOT / "script/M06_LD.sh")]
        run = subprocess.run(command, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
        self.assertEqual(run.returncode, 0, run.stdout)
        sidecar = dosage / "chr10_EUR.samples.txt"
        self.assertEqual(sidecar.read_text(), "S1\nS4\n")
        with gzip.open(dosage / "chr10_EUR.txt.gz", "rt") as f:
            row = f.read().strip().split("\t")
        self.assertEqual(row[6:], ["0", "1"])
        self.assertEqual(float(row[5]), 0.5)
        metadata = dict(line.split("\t", 1) for line in (cov / "chr10.metadata.tsv").read_text().splitlines())
        self.assertEqual(metadata["selection_mode"], "panel")
        self.assertEqual(metadata["ld_populations"], "EUR")
        self.assertEqual(metadata["sample_count"], "2")
        self.assertEqual(metadata["sample_sha256"], hashlib.sha256(sidecar.read_bytes()).hexdigest())
        old = (dosage / "chr10_EUR.txt.gz").read_bytes()
        env["MC_LD_POPULATIONS"] = "EAS,AFR"
        run = subprocess.run(command, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
        self.assertNotEqual(run.returncode, 0, run.stdout)
        self.assertEqual((dosage / "chr10_EUR.txt.gz").read_bytes(), old)


if __name__ == "__main__":
    unittest.main()
