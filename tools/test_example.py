"""Run offline on four fictitious strains. No study data are required."""
from pathlib import Path
import tempfile
import subprocess
import sys
import unittest
import numpy as np
from scipy.io import loadmat, savemat
from prepare import convert, validate
from check_inputs import check_trees, check_intervals

VCF = """##fileformat=VCFv4.2
#CHROM POS ID REF ALT QUAL FILTER INFO FORMAT A B C D
1 100 . A G . PASS . GT 0/0 1/1 1/0 ./.
1 200 . G T . PASS . DP:GT 3:0|1 4:1|1 2:0|0 3:1|0
X 300 . C A . PASS . GT 1 0 0 1
""".replace(" ", "\t")


class Example(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.vcf, self.mat = self.root/"example.vcf", self.root/"example.mat"
        self.vcf.write_text(VCF, encoding="utf-8")
        self.order = list("ABCD")

    def test_workflow(self):
        convert(self.vcf, self.mat, self.order, 3)
        data = loadmat(self.mat)
        np.testing.assert_array_equal(data["snpv"], [[0,1,0,.5],[0,1,0,0],[1,0,0,1]])
        self.assertEqual(data["snpREF"].item(), "AGC")
        self.assertEqual(data["snpALT"].item(), "GTA")
        intervals = self.root/"intervals.mat"
        savemat(intervals, {"hgen_id": np.array(["gene"], dtype=object), "hgen_line": [[1],[50],[150]]})
        check_intervals(intervals)
        np.testing.assert_array_equal(data["chrom"], [[1,1,88]])
        other = self.root/"legacy.mat"
        savemat(other, {"hgen_id": np.array(["gene"], dtype=object), "hgen_line": [[40],[50],[150]]})
        with self.assertRaises(ValueError):
            check_intervals(other)
        corrected = self.root/"converted.mat"
        check_intervals(other, corrected)
        self.assertEqual(loadmat(corrected)["hgen_line"][0,0], 88)
        self.assertEqual(loadmat(other)["hgen_line"][0,0], 40)
        paths = [self.root/f"{i}.nwk" for i in range(3)]
        for path, tree in zip(paths, ["((A,B),C,D);","((B,A),D,C);","((A,C),B,D);"]):
            path.write_text(tree, encoding="ascii")
        check_trees(paths, self.order)
        out = self.root/"rf.tsv"
        subprocess.run([sys.executable, str(Path(__file__).resolve().parents[1]/"python"/"rf_distance.py"),
                        *map(str, paths), "--output", str(out)], check=True)
        self.assertEqual(out.read_text().splitlines()[1].split("\t")[1:], ["0","0","2"])
        with self.assertRaises(ValueError):
            check_trees(paths, list("ABCE"))
        with self.assertRaises(ValueError):
            validate(self.mat, self.order[::-1])
        with self.assertRaises(ValueError):
            validate(self.mat, loci=4)

    def test_bad_inputs(self):
        for old, new in [("0/0","0/2"),("1/0","1/."),("200","100"),("\tD\n","\tA\n"),("\tGT\t","\tDP\t")]:
            self.vcf.write_text(VCF.replace(old,new), encoding="utf-8")
            with self.subTest(case=new), self.assertRaises(ValueError):
                convert(self.vcf, self.mat)
            self.assertFalse(self.mat.exists())


if __name__ == "__main__":
    unittest.main()
