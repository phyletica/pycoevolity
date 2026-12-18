#! /usr/bin/env python

import unittest
import os
import logging

from pycoevolity.cli import fastas2fastas
from pycoevolity.test.support.pycoevolity_test_case import PycoevolityTestCase

_LOG = logging.getLogger(__name__)


class Fastas2FastasTestCase(PycoevolityTestCase):
    # Union of labels a, b, c; each locus is missing one label.
    alpha = ">a\nAC\n>b\nGT\n>c\n??\n"
    beta = ">a\nTTT\n>b\n???\n>c\nGGG\n"

    def setUp(self):
        self.set_up()
        self.in_dir = self.get_test_subdir(prefix = "temp-in-dir")
        self.out_dir = self.get_test_subdir(prefix = "temp-out-dir")
        self.alpha_path = self.write_named_fasta("alpha.fasta",
                ">a\nAC\n>b\nGT\n")
        self.beta_path = self.write_named_fasta("beta.fasta",
                ">a\nTTT\n>c\nGGG\n")

    def tearDown(self):
        for f in os.listdir(self.out_dir):
            self.register_file(os.path.join(self.out_dir, f))
        self.tear_down()

    def write_named_fasta(self, name, content):
        path = os.path.join(self.in_dir, name)
        with open(path, "w") as out:
            out.write(content)
        self.register_file(path)
        return path

    def read_output(self, name):
        with open(os.path.join(self.out_dir, name)) as f:
            return f.read()

    def run_main(self, extra_args):
        args = ["-o", self.out_dir] + extra_args + [
                self.alpha_path, self.beta_path]
        fastas2fastas.main(argv = args)

    def test_all_loci(self):
        self.run_main([])
        self.assertEqual(sorted(os.listdir(self.out_dir)),
                ["alpha.fasta", "beta.fasta"])
        self.assertEqual(self.read_output("alpha.fasta"), self.alpha)
        self.assertEqual(self.read_output("beta.fasta"), self.beta)

    def test_number_of_loci_without_replacement(self):
        # Previously failed with AttributeError (no --with-replacement
        # option in the parser).
        self.run_main(["-n", "1", "--seed", "1"])
        names = os.listdir(self.out_dir)
        self.assertEqual(len(names), 1)
        expected = {"alpha.fasta": self.alpha, "beta.fasta": self.beta}
        self.assertIn(names[0], expected)
        self.assertEqual(self.read_output(names[0]), expected[names[0]])

    def test_number_of_loci_with_replacement(self):
        # Three draws from two loci must repeat a locus (pigeonhole), so
        # the copies need distinct names. Which loci the seed draws is not
        # assumed; every possible outcome is listed by hand.
        self.run_main(["-n", "3", "--with-replacement", "--seed", "1"])
        names = sorted(os.listdir(self.out_dir))
        possible = [
                ["alpha-copy2.fasta", "alpha-copy3.fasta", "alpha.fasta"],
                ["alpha-copy2.fasta", "alpha.fasta", "beta.fasta"],
                ["alpha.fasta", "beta-copy2.fasta", "beta.fasta"],
                ["beta-copy2.fasta", "beta-copy3.fasta", "beta.fasta"],
                ]
        self.assertIn(names, possible)
        for name in names:
            if name.startswith("alpha"):
                self.assertEqual(self.read_output(name), self.alpha)
            else:
                self.assertEqual(self.read_output(name), self.beta)


if __name__ == '__main__':
    unittest.main()
