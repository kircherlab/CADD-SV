import importlib.util
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
WORKFLOW = ROOT / "caddsv/workflow"


@unittest.skipUnless(importlib.util.find_spec("snakemake"), "requires Snakemake")
class PreparationTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.work = Path(directory.name)
        (self.work / "input").mkdir()

    def prepare(self, fmt, sequence=False, mode="scoring"):
        stem = f"beds/sample/sample{fmt}"
        targets = [stem + "_CBinput.bed"]
        if sequence:
            targets.extend([stem + "_SBinput.bed", stem + "_SBrefinput.bed"])
        result = subprocess.run(
            [
                sys.executable, "-m", "snakemake", *targets,
                "--snakefile", str(WORKFLOW / "Snakefile"),
                "--directory", str(self.work), "--cores", "1",
                "--configfile", str(ROOT / "caddsv/config.yml"),
                "--config", f"annotations_dir={self.work}", f"mode={mode}",
                f"sequence_model={sequence}", "--printshellcmds",
                "--allowed-rules", "prep_files",
            ],
            cwd=ROOT, capture_output=True, text=True,
        )
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        if not sequence:
            self.assertNotIn("retrieve_seq_", result.stdout + result.stderr)
        return (self.work / targets[0]).read_bytes()

    def test_coordinate_bed_without_fasta(self):
        (self.work / "input/id_sample.bed").write_text(
            "chrY\t0\t2782000\tDEL\n1\t005\t6\tINS\tACGT\n"
            "chrX\t100\t200\tINV\nchrX\t100\t200\tINV\n"
            "chrM\t10\t60\tDEL\nchr1\t10\t20\tBND\n"
        )
        self.assertEqual(
            self.prepare("bed"),
            b"chrY\t0\t2782000\tDEL\nchr1\t5\t6\tINS\n"
            b"chrX\t100\t200\tINV\nchrX\t100\t200\tINV\n",
        )
        self.assertFalse(list((self.work / "beds/sample").glob("*_SB*")))

    def test_training_vcf_without_fasta(self):
        (self.work / "input/id_sample.vcf").write_text(
            "##fileformat=VCFv4.2\nY\t1\t.\tA\t<DUP>\t.\tPASS\tSVTYPE=DUP;END=50\n"
            "chr1\t71\t.\tA\t<INS>\t.\tPASS\tSVTYPE=INS;SEQ=ACGT\n"
        )
        self.assertEqual(
            self.prepare("vcf", mode="training"),
            b"chrY\t0\t50\tDUP\nchr1\t70\t71\tINS\n",
        )

    @unittest.skipUnless(
        importlib.util.find_spec("pysam") and importlib.util.find_spec("pandas"),
        "requires sequence preparation dependencies",
    )
    def test_switch_modes_in_same_directory(self):
        import pysam

        (self.work / "input/id_sample.bed").write_text(
            "chrY\t0\t50\tDUP\nchrY\t60\t61\tINS\tACGT\nchrY\t200\t300\tDEL\n"
        )
        expected = self.prepare("bed")
        fasta = self.work / "ucsc/hg38.fa.bgz"
        fasta.parent.mkdir()
        with pysam.BGZFile(str(fasta), "wb") as stream:
            stream.write(b">chrY\n" + b"ACGT" * 100 + b"\n")
        pysam.faidx(str(fasta))
        self.assertEqual(self.prepare("bed", sequence=True), expected)
        for name in ("SBinput", "SBrefinput"):
            rows = (self.work / f"beds/sample/samplebed_{name}.bed").read_bytes().splitlines()
            self.assertEqual([row.rsplit(b"\t", 1)[0] for row in rows], expected.splitlines())
        fasta.unlink()
        self.assertEqual(self.prepare("bed"), expected)
