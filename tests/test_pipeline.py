import gzip
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from family import assess, pedigree
from tracks import prepare_table


def gt(a, ad):
    return dict(GT=a, AD=ad, DP="30", GQ="60")


class FamilyTest(unittest.TestCase):
    def setUp(self):
        self.people = {
            r: dict(sample=r, affected="unknown") for r in ("proband", "mother", "father")
        }
        self.calls = {
            "proband": gt("0/1", "15,15"),
            "mother": gt("0/0", "30,0"),
            "father": gt("0/0", "30,0"),
        }

    def evaluate(self, chrom="1"):
        return assess(chrom, 1, 1, "PASS", self.calls, self.people)

    def test_candidate(self):
        evidence, context = self.evaluate()
        self.assertEqual(evidence["origin"], "candidate_de_novo")
        self.assertFalse(context["denovo"][0]["denovo_established"])
        self.assertEqual(context["denovo"][0]["parental_relationships"], "assumed")
        self.assertNotIn("phenotype_fit", context["denovo"][0])

    def test_insufficient_parent(self):
        for call in [
            gt("./.", "."),
            gt("0/0", "29,1"),
            gt("0/0", "1,0"),
            dict(gt("0/0", "30,0"), GQ="."),
        ]:
            with self.subTest(call=call):
                self.calls["father"] = call
                self.assertEqual(self.evaluate()[0]["origin"], "indeterminate")

    def test_duo_solo_ploidy(self):
        self.assertEqual(self.evaluate("X")[0]["origin"], "review_ploidy")
        del self.people["father"]
        self.assertEqual(self.evaluate()[0]["origin"], "incomplete_family")
        self.calls["mother"] = gt("0/1", "15,15")
        self.assertEqual(self.evaluate()[0]["origin"], "observed_in_mother")
        del self.people["mother"]
        self.assertNotIn("denovo", self.evaluate()[1])

    def test_multiallelic_parents(self):
        calls = dict(
            proband=gt("1/2", "0,18,16"), mother=gt("0/2", "15,0,15"), father=gt("0/0", "30,0,0")
        )
        self.assertEqual(
            assess("1", 1, 2, "PASS", calls, self.people)[0]["origin"], "candidate_de_novo"
        )
        self.assertEqual(
            assess("1", 2, 2, "PASS", calls, self.people)[0]["origin"], "observed_in_mother"
        )

    def test_sex_chromosomes(self):
        self.people["proband"]["karyotype"] = "XY"
        self.calls["proband"] = gt("1", "0,30")
        self.calls["father"] = gt("1", "0,30")
        obs, ctx = assess("X", 1, 1, "PASS", self.calls, self.people, 4000000, 4000000)
        self.assertEqual(obs["origin"], "candidate_de_novo")
        self.assertFalse(ctx["denovo"][0]["parents_tested"])
        self.assertEqual(
            assess("Y", 1, 1, "PASS", self.calls, self.people, 4000000, 4000000)[0]["origin"],
            "observed_in_father",
        )
        self.assertEqual(
            assess("X", 1, 1, "PASS", self.calls, self.people, 2781478, 2781480)[0]["origin"],
            "review_ploidy",
        )

    def test_invalid_family(self):
        self.assertIn("proband", pedigree(None, ["A"]))
        with self.assertRaises(ValueError):
            pedigree(None, ["A", "B"])


class TableTest(unittest.TestCase):
    def test_coverage_index(self):
        with tempfile.TemporaryDirectory() as tmp:
            src, dst = Path(tmp) / "s.gz", Path(tmp) / "result.gz"
            with gzip.open(src, "wb") as f:
                f.write(b"locus\tmean\nchr1:1\t3\nchr1:100000\t5\n")
            prepare_table("coverage", src, dst)
            with gzip.open(dst, "rb") as f:
                self.assertEqual(f.read(), b"#chr\tpos\tmean\nchr1\t1\t3\nchr1\t100000\t5\n")
            with gzip.open(str(dst) + ".tbi", "rb") as f:
                self.assertEqual(f.read(4), b"TBI\1")
