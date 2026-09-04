import subprocess
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parent.parent
BIN = ROOT / "refract"
DATA = ROOT / "tests" / "data"


def run(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        [str(BIN), *args],
        cwd=ROOT,
        check=True,
        capture_output=True,
        text=True,
    )


class RefractTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        subprocess.run(["make"], cwd=ROOT, check=True, capture_output=True, text=True)

    def test_liftover_forward_and_reverse(self) -> None:
        result = run("liftover", "-l", "0", str(DATA / "liftover.paf"), str(DATA / "liftover.bed"))
        self.assertEqual(
            result.stdout,
            "t1\t52\t58\tqf_12_18\t0\t+\n"
            "t2\t36\t39\tqr_6_9\t0\t-\n",
        )

    def test_liftover_merge(self) -> None:
        # qf aligns 10-20 (+) onto t1 50-60.
        with tempfile.TemporaryDirectory() as tmpdir:
            bed_path = Path(tmpdir) / "merge.bed"
            bed_path.write_text("qf\t10\t12\nqf\t12\t14\nqf\t16\t18\n", encoding="utf-8")

            plain = run("liftover", "-l", "0", str(DATA / "liftover.paf"), str(bed_path))
            self.assertEqual(
                plain.stdout,
                "t1\t50\t52\tqf_10_12\t0\t+\n"
                "t1\t52\t54\tqf_12_14\t0\t+\n"
                "t1\t56\t58\tqf_16_18\t0\t+\n",
            )

            # -m folds the abutting pair into one; the gap keeps the third interval separate.
            merged = run("liftover", "-m", "-l", "0", str(DATA / "liftover.paf"), str(bed_path))
            self.assertEqual(
                merged.stdout,
                "t1\t50\t54\tqf_10_14\t0\t+\n"
                "t1\t56\t58\tqf_16_18\t0\t+\n",
            )

    def test_liftover_clamps_to_alignment_ends(self) -> None:
        # An interval running past the aligned block is clamped to it and tagged _t5 / _t3.
        with tempfile.TemporaryDirectory() as tmpdir:
            bed_path = Path(tmpdir) / "overhang.bed"
            bed_path.write_text("qf\t5\t15\nqf\t15\t25\nqf\t5\t25\n", encoding="utf-8")

            result = run("liftover", "-l", "0", str(DATA / "liftover.paf"), str(bed_path))
            self.assertEqual(
                result.stdout,
                "t1\t50\t55\tqf_5_15_t5\t0\t+\n"
                "t1\t50\t60\tqf_5_25_t5_t3\t0\t+\n"
                "t1\t55\t60\tqf_15_25_t3\t0\t+\n",
            )

    def test_liftover_through_an_insertion(self) -> None:
        # qi aligns 10-20 (+) onto t3 50-58 as 4M 2I 4M, so query 14-16 sits in the insertion.
        result = run("liftover", "-l", "0", str(DATA / "insertion.paf"), str(DATA / "insertion.bed"))
        self.assertEqual(
            result.stdout,
            # Spans the insertion: both ends still land in a match block.
            "t3\t52\t56\tqi_12_18\t0\t+\n"
            # Entirely inside it: both ends collapse onto the block's target start.
            "t3\t54\t55\tqi_14_16\t0\t+\n",
        )

    def test_liftover_mapq_and_length_filters(self) -> None:
        # In filters.paf qa has mapq 60 and qb has mapq 5; both blocks are 10 long.
        paf = str(DATA / "filters.paf")
        bed = str(DATA / "filters.bed")
        both = "t1\t52\t58\tqa_12_18\t0\t+\n" "t2\t52\t58\tqb_12_18\t0\t+\n"

        self.assertEqual(run("liftover", "-q", "0", "-l", "0", paf, bed).stdout, both)
        self.assertEqual(
            run("liftover", "-q", "10", "-l", "0", paf, bed).stdout,
            "t1\t52\t58\tqa_12_18\t0\t+\n",
        )
        self.assertEqual(run("liftover", "-q", "0", "-l", "20", paf, bed).stdout, "")

    def test_liftover_divergence_filter(self) -> None:
        # qa is a perfect 10M block. qb carries 2 mismatches, so its divergence is 2/(2+8).
        paf = str(DATA / "filters.paf")
        bed = str(DATA / "filters.bed")
        both = "t1\t52\t58\tqa_12_18\t0\t+\n" "t2\t52\t58\tqb_12_18\t0\t+\n"

        # Defaults leave the filter off, and -d only engages below 1.
        self.assertEqual(run("liftover", "-q", "0", "-l", "0", paf, bed).stdout, both)
        self.assertEqual(run("liftover", "-q", "0", "-l", "0", "-d", "0.5", paf, bed).stdout, both)
        self.assertEqual(
            run("liftover", "-q", "0", "-l", "0", "-d", "0.1", paf, bed).stdout,
            "t1\t52\t58\tqa_12_18\t0\t+\n",
        )

    def test_liftover_index_roundtrip(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            index_path = Path(tmpdir) / "liftover.rfx"
            build = run("build-liftover-index", str(DATA / "liftover.paf"), str(index_path))
            self.assertEqual(build.stdout, "")
            self.assertTrue(index_path.exists())

            direct = run("liftover", "-l", "0", str(DATA / "liftover.paf"), str(DATA / "liftover.bed"))
            indexed = run("liftover", "-l", "0", "--index", str(index_path), str(DATA / "liftover.bed"))
            self.assertEqual(indexed.stdout, direct.stdout)

    def test_liftover_index_roundtrip_with_multiple_regions_per_record(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            index_path = Path(tmpdir) / "liftover.rfx"
            bed_path = Path(tmpdir) / "multi.bed"
            bed_path.write_text(
                "qf\t10\t12\n"
                "qf\t12\t14\n"
                "qf\t14\t16\n"
                "qr\t5\t7\n"
                "qr\t7\t9\n",
                encoding="utf-8",
            )

            run("build-liftover-index", str(DATA / "liftover.paf"), str(index_path))
            direct = run("liftover", "-l", "0", str(DATA / "liftover.paf"), str(bed_path))
            indexed = run("liftover", "-l", "0", "--index", str(index_path), str(bed_path))
            self.assertEqual(indexed.stdout, direct.stdout)

    def test_help(self) -> None:
        result = run("help")
        self.assertEqual(
            result.stdout,
            "Usage: refract <command> [arguments]\n"
            "Lift BED intervals through a PAF alignment, as in paftools.js liftover.\n"
            "Supported commands:\n"
            "  build-liftover-index  precompile a PAF into a reusable liftover index\n"
            "  liftover   lift BED intervals through a PAF alignment using cg:Z\n"
            "  version    print the refract version\n",
        )

    def test_version(self) -> None:
        result = run("version")
        self.assertEqual(result.stdout, "refract 0.3.0\n")


if __name__ == "__main__":
    unittest.main()
