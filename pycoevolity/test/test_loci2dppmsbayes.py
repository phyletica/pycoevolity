#! /usr/bin/env python

import unittest
import os
import logging

from pycoevolity.cli import loci2dppmsbayes
from pycoevolity.test.support.pycoevolity_test_case import PycoevolityTestCase

_LOG = logging.getLogger(__name__)


class Loci2DppMsbayesTestCase(PycoevolityTestCase):
    def setUp(self):
        self.set_up()
        self.out_dir = self.get_test_subdir(prefix = "temp-out-dir")

    def tearDown(self):
        for path, dirs, files in os.walk(self.out_dir):
            for d in dirs:
                self.register_dir(os.path.join(path, d))
            for f in files:
                self.register_file(os.path.join(path, f))
        self.tear_down()

    def read(self, *path_parts):
        with open(os.path.join(self.out_dir, *path_parts)) as f:
            return f.read()

    def test_with_replacement_single_locus(self):
        # With only one locus, every draw with replacement is that locus,
        # so '-n 3 --with-replacement' must write it three times whatever
        # the seed.
        loci_path = self.get_test_path(prefix = "temp-loci")
        with open(loci_path, "w") as out:
            out.write("a_pop1    ACGT\n"
                      "b_pop2    ACGA\n"
                      "//                  |\n")
        loci2dppmsbayes.main(argv = [
                "--output-dir", self.out_dir,
                "-n", "3",
                "--with-replacement",
                "--seed", "1",
                loci_path])

        # One pair, so pair label "0", appended as a label suffix; the
        # populations ('_'-delimited suffixes) are pop1 and pop2.
        fasta_dir = os.path.join(self.out_dir, "fasta-alignments")
        self.assertEqual(sorted(os.listdir(fasta_dir)),
                ["pair-0-locus-0.fasta",
                 "pair-0-locus-1.fasta",
                 "pair-0-locus-2.fasta"])
        for i in range(3):
            self.assertEqual(
                    self.read("fasta-alignments",
                            "pair-0-locus-{0}.fasta".format(i)),
                    ">a_pop10\nACGT\n>b_pop20\nACGA\n")

        cfg = self.read("dpp-msbayes-3-1.cfg")
        table = cfg.split("BEGIN SAMPLE_TBL\n")[1].split(
                "\nEND SAMPLE_TBL\n")[0]
        self.assertEqual(table,
                "pair-0\tlocus-0\t1.0\t1.0\t1\t1\t1.0\t4\t0.25\t0.25\t0.25\tfasta-alignments/pair-0-locus-0.fasta\n"
                "pair-0\tlocus-1\t1.0\t1.0\t1\t1\t1.0\t4\t0.25\t0.25\t0.25\tfasta-alignments/pair-0-locus-1.fasta\n"
                "pair-0\tlocus-2\t1.0\t1.0\t1\t1\t1.0\t4\t0.25\t0.25\t0.25\tfasta-alignments/pair-0-locus-2.fasta\n")

        nexus_name = os.path.basename(loci_path) + "-3-1.nex"
        self.assertNotIn(".", os.path.basename(loci_path))
        self.assertEqual(os.listdir(os.path.join(self.out_dir,
                "nexus-alignments")), [nexus_name])
        # Label buffer: 6 (label) + 1 (suffix) + 4 = 11
        self.assertEqual(self.read("nexus-alignments", nexus_name),
                "#NEXUS\n"
                "\n"
                "BEGIN TAXA;\n"
                "    DIMENSIONS NTAX=2;\n"
                "    TAXLABELS\n"
                "        a_pop10\n"
                "        b_pop20\n"
                "    ;\n"
                "END;\n"
                "\n"
                "BEGIN CHARACTERS;\n"
                "    DIMENSIONS NCHAR=12;\n"
                "    FORMAT DATATYPE=DNA MISSING=? GAP=- INTERLEAVE=YES;\n"
                "    MATRIX\n"
                "        a_pop10    ACGT\n"
                "        b_pop20    ACGA\n"
                "\n"
                "        a_pop10    ACGT\n"
                "        b_pop20    ACGA\n"
                "\n"
                "        a_pop10    ACGT\n"
                "        b_pop20    ACGA\n"
                "    ;\n"
                "END;\n")


if __name__ == '__main__':
    unittest.main()
