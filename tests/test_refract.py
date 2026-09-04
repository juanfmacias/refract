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
