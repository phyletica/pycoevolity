#! /usr/bin/env python

import unittest
import os
import sys
import math
import gc
import subprocess
try:
    from StringIO import StringIO
except ImportError:
    from io import StringIO
import logging

from pycoevolity import parsing
from pycoevolity import errors
from pycoevolity.test.support.pycoevolity_test_case import PycoevolityTestCase
from pycoevolity.test.support import package_paths
from pycoevolity.test import TestLevel
from pycoevolity.test import test_utils 

_LOG = logging.getLogger(__name__)

class LociMissingDataMatrixTestCase(PycoevolityTestCase):

    def setUp(self):
        self.set_up()

    def tearDown(self):
        self.tear_down()

    def test_all_sals_loci(self):
        ipyrad_loci_path = package_paths.data_path('all-sals.loci')

        loci = parsing.Loci.from_pyrad(ipyrad_loci_path)
        loci.populate_missing_data_proportions_matrix(
            missing_symbols = ("?", "-", "N", "n"),
        )

        expected_matrix = test_utils.get_expected_missing_data_proportions(
            ipyrad_loci_path,
            missing = ("?", "-", "N", "n"),
        )

        self.assertEqual(expected_matrix, loci._missing_data_proportions)

        loci.populate_missing_data_proportions_matrix(
            missing_symbols = ("?",),
        )
        new_expected_matrix = test_utils.get_expected_missing_data_proportions(
            ipyrad_loci_path,
            missing = ("?",),
        )

        self.assertEqual(new_expected_matrix, loci._missing_data_proportions)
        self.assertNotEqual(loci._missing_data_proportions, expected_matrix)


class GetDictFromSpreadsheetTestCase(PycoevolityTestCase):

    def setUp(self):
        self.set_up()

    def tearDown(self):
        self.tear_down()

    def test_tab_with_head(self):
        sep = '\t'
        header = ['PRI.Psi', 'pi.net.1', 'pi.net.2']
        d = dict(zip(header, [['1','5','3', '2', '6'],
                ['0.2', '0.12', '0.11', '0.33', '0.29'],
                ['0.001', '0.0043', '0.0002', '0.0', '0.0036']]))
        s1_path = self.get_test_path()
        s2_path = self.get_test_path()
        with open(s1_path, 'w') as s1:
            s1.write('{0}\n'.format(sep.join(header)))
            for i in range(3):
                s1.write('{0}\n'.format(sep.join([d[h][i] for h in header])))
        with open(s2_path, 'w') as s2:
            s2.write('{0}\n'.format(sep.join(header)))
            for i in range(3, len(list(d.values())[0])):
                s2.write('{0}\n'.format(sep.join([d[h][i] for h in header])))
        ret = parsing.get_dict_from_spreadsheets([s1_path, s2_path], sep = sep)
        self.assertEqual(d, ret)

    def test_tab_with_offset_and_step(self):
        sep = '\t'
        header = ['PRI.Psi', 'pi.net.1', 'pi.net.2']
        col_1 = ['1','5','3', '2', '6']
        col_2 = ['0.2', '0.12', '0.11', '0.33', '0.29']
        col_3 = ['0.001', '0.0043', '0.0002', '0.0', '0.0036']
        offset = 1
        step = 2
        full_d = dict(zip(header, [col_1, col_2, col_3]))
        exp_d = dict(zip(header, [
            col_1[offset::step],
            col_2[offset::step],
            col_3[offset::step],
        ]))
        s1_path = self.get_test_path()
        with open(s1_path, 'w') as s1:
            s1.write('{0}\n'.format(sep.join(header)))
            for i in range(len(list(full_d.values())[0])):
                s1.write('{0}\n'.format(sep.join([full_d[h][i] for h in header])))
        ret = parsing.get_dict_from_spreadsheets([s1_path], sep = sep, offset = offset, step = step)
        self.assertEqual(exp_d, ret)

    def test_tab_without_head(self):
        sep = '\t'
        header = ['PRI.Psi', 'pi.net.1', 'pi.net.2']
        d = dict(zip(header, [['1','5','3', '2', '6'],
                ['0.2', '0.12', '0.11', '0.33', '0.29'],
                ['0.001', '0.0043', '0.0002', '0.0', '0.0036']]))
        s1_path = self.get_test_path()
        s2_path = self.get_test_path()
        with open(s1_path, 'w') as s1:
            for i in range(3):
                s1.write('{0}\n'.format(sep.join([d[h][i] for h in header])))
        with open(s2_path, 'w') as s2:
            for i in range(3, len(list(d.values())[0])):
                s2.write('{0}\n'.format(sep.join([d[h][i] for h in header])))
        ret = parsing.get_dict_from_spreadsheets([s1_path, s2_path], sep = sep, header = header)
        self.assertEqual(d, ret)

    def test_comma_with_head(self):
        sep = ','
        header = ['PRI.Psi', 'pi.net.1', 'pi.net.2']
        d = dict(zip(header, [['1','5','3', '2', '6'],
                ['0.2', '0.12', '0.11', '0.33', '0.29'],
                ['0.001', '0.0043', '0.0002', '0.0', '0.0036']]))
        s1_path = self.get_test_path()
        s2_path = self.get_test_path()
        with open(s1_path, 'w') as s1:
            s1.write('{0}\n'.format(sep.join(header)))
            for i in range(3):
                s1.write('{0}\n'.format(sep.join([d[h][i] for h in header])))
        with open(s2_path, 'w') as s2:
            s2.write('{0}\n'.format(sep.join(header)))
            for i in range(3, len(list(d.values())[0])):
                s2.write('{0}\n'.format(sep.join([d[h][i] for h in header])))
        ret = parsing.get_dict_from_spreadsheets([s1_path, s2_path], sep = sep)
        self.assertEqual(d, ret)

    def test_comma_without_head(self):
        sep = ','
        header = ['PRI.Psi', 'pi.net.1', 'pi.net.2']
        d = dict(zip(header, [['1','5','3', '2', '6'],
                ['0.2', '0.12', '0.11', '0.33', '0.29'],
                ['0.001', '0.0043', '0.0002', '0.0', '0.0036']]))
        s1_path = self.get_test_path()
        s2_path = self.get_test_path()
        with open(s1_path, 'w') as s1:
            for i in range(3):
                s1.write('{0}\n'.format(sep.join([d[h][i] for h in header])))
        with open(s2_path, 'w') as s2:
            for i in range(3, len(list(d.values())[0])):
                s2.write('{0}\n'.format(sep.join([d[h][i] for h in header])))
        ret = parsing.get_dict_from_spreadsheets([s1_path, s2_path], sep = sep, header = header)
        self.assertEqual(d, ret)

    def test_error_mismatch_headers(self):
        sep = '\t'
        header = ['PRI.Psi', 'pi.net.1', 'pi.net.2']
        header2 = ['PRI_Psi', 'pi.net.1', 'pi.net.2']
        d = dict(zip(header, [['1','5','3', '2', '6'],
                ['0.2', '0.12', '0.11', '0.33', '0.29'],
                ['0.001', '0.0043', '0.0002', '0.0', '0.0036']]))
        s1_path = self.get_test_path()
        s2_path = self.get_test_path()
        with open(s1_path, 'w') as s1:
            s1.write('{0}\n'.format(sep.join(header)))
            for i in range(3):
                s1.write('{0}\n'.format(sep.join([d[h][i] for h in header])))
        with open(s2_path, 'w') as s2:
            s2.write('{0}\n'.format(sep.join(header2)))
            for i in range(3, len(list(d.values())[0])):
                s2.write('{0}\n'.format(sep.join([d[h][i] for h in header])))
        self.assertRaises(Exception, parsing.get_dict_from_spreadsheets,
                [s1_path, s2_path], sep = sep)

    def test_error_missing_header(self):
        sep = '\t'
        header = ['PRI.Psi', 'pi.net.1', 'pi.net.2']
        d = dict(zip(header, [['1','5','3', '2', '6'],
                ['0.2', '0.12', '0.11', '0.33', '0.29'],
                ['0.001', '0.0043', '0.0002', '0.0', '0.0036']]))
        s1_path = self.get_test_path()
        s2_path = self.get_test_path()
        with open(s1_path, 'w') as s1:
            for i in range(3):
                s1.write('{0}\n'.format(sep.join([d[h][i] for h in header])))
        with open(s2_path, 'w') as s2:
            for i in range(3, len(list(d.values())[0])):
                s2.write('{0}\n'.format(sep.join([d[h][i] for h in header])))
        self.assertRaises(Exception, parsing.get_dict_from_spreadsheets,
                [s1_path, s2_path], sep = sep)

    def write_sheet(self, rows, header = ('a', 'b')):
        path = self.get_test_path()
        with open(path, 'w') as out:
            if header:
                out.write('\t'.join(header) + '\n')
            for r in rows:
                out.write('\t'.join(r) + '\n')
        return path

    def test_offset_leaving_no_rows_is_error(self):
        # 3 data rows after the header
        path = self.write_sheet([('1', '2'), ('3', '4'), ('5', '6')])
        for offset in (3, 4, 100):
            with self.subTest(offset = offset):
                with self.assertRaises(errors.NoSamplesError) as cm:
                    parsing.get_dict_from_spreadsheets([path], offset = offset)
                msg = str(cm.exception)
                self.assertIn(path, msg)
                self.assertIn(str(offset), msg)

    def test_offset_leaving_no_rows_in_any_sheet_is_error(self):
        # The offset is applied to each sheet (3 and 2 data rows)
        p1 = self.write_sheet([('1', '2'), ('3', '4'), ('5', '6')])
        p2 = self.write_sheet([('7', '8'), ('9', '10')])
        with self.assertRaises(errors.NoSamplesError) as cm:
            parsing.get_dict_from_spreadsheets([p1, p2], offset = 3)
        self.assertIn(p1, str(cm.exception))
        self.assertIn(p2, str(cm.exception))
        # Offset 2 leaves the last row of the first sheet
        self.assertEqual(
            parsing.get_dict_from_spreadsheets([p1, p2], offset = 2),
            {'a': ['5'], 'b': ['6']})

    def test_offset_leaving_one_row(self):
        path = self.write_sheet([('1', '2'), ('3', '4'), ('5', '6')])
        self.assertEqual(
            parsing.get_dict_from_spreadsheets([path], offset = 2),
            {'a': ['5'], 'b': ['6']})

    def test_step_leaving_one_row(self):
        # Rows 0 and 2 after an offset of 1 are rows 1 and 3; only row 1
        # exists (rows are indexed from 0)
        path = self.write_sheet([('1', '2'), ('3', '4'), ('5', '6')])
        self.assertEqual(
            parsing.get_dict_from_spreadsheets([path], offset = 1, step = 2),
            {'a': ['3'], 'b': ['4']})

    def test_offset_leaving_no_rows_without_header_is_error(self):
        path = self.write_sheet([('1', '2'), ('3', '4')], header = None)
        with self.assertRaises(errors.NoSamplesError):
            parsing.get_dict_from_spreadsheets([path], header = ['a', 'b'],
                offset = 2)
        self.assertEqual(
            parsing.get_dict_from_spreadsheets([path], header = ['a', 'b'],
                offset = 1),
            {'a': ['3'], 'b': ['4']})

    def test_header_only_is_error(self):
        path = self.write_sheet([])
        with self.assertRaises(errors.NoSamplesError):
            parsing.get_dict_from_spreadsheets([path])

    def test_no_samples_error_is_pycoevolity_error(self):
        self.assertTrue(issubclass(errors.NoSamplesError,
            errors.PycoevolityError))

class DictLineIterTestCase(unittest.TestCase):

    def test_tab_with_head(self):
        sep = '\t'
        header = ['PRI.Psi', 'pi.net.1', 'pi.net.2']
        d = dict(zip(header, [['1','5','3', '2', '6'],
                ['0.2', '0.12', '0.11', '0.33', '0.29'],
                ['0.001', '0.0043', '0.0002', '0.0', '0.0036']]))
        s = StringIO()
        s.write('{0}\n'.format(sep.join(header)))
        for i in range(len(list(d.values())[0])):
            s.write('{0}\n'.format(sep.join([d[h][i] for h in header])))
        s.seek(0)
        r = StringIO()
        for row in parsing.dict_line_iter(d, sep = sep, header = header):
            r.write(row)
        self.assertEqual(s.getvalue(), r.getvalue())

    def test_tab_without_head(self):
        sep = '\t'
        header = ['PRI.Psi', 'pi.net.1', 'pi.net.2']
        header = sorted(header)
        d = dict(zip(header, [['1','5','3', '2', '6'],
                ['0.2', '0.12', '0.11', '0.33', '0.29'],
                ['0.001', '0.0043', '0.0002', '0.0', '0.0036']]))
        s = StringIO()
        s.write('{0}\n'.format(sep.join(header)))
        for i in range(len(list(d.values())[0])):
            s.write('{0}\n'.format(sep.join([d[h][i] for h in header])))
        s.seek(0)
        r = StringIO()
        for row in parsing.dict_line_iter(d, sep = sep):
            r.write(row)
        self.assertEqual(s.getvalue(), r.getvalue())

class EcoevolityStdOutTestCase(PycoevolityTestCase):
    def setUp(self):
        self.set_up()
        self.restart_std_out_path = package_paths.data_path(
                'ecoevolity-std-out.txt')

    def tearDown(self):
        self.tear_down()

    def test_parsing_restart_std_out(self):
        t = parsing.EcoevolityStdOut(self.restart_std_out_path)
        self.assertEqual(t.number_of_comparisons, 3)
        self.assertEqual(t.run_time, 4812)

        self.assertEqual(t.numbers_of_sites, (500000, 400000, 300000))
        self.assertEqual(t.get_number_of_sites(0), 500000)
        self.assertEqual(t.get_number_of_sites(1), 400000)
        self.assertEqual(t.get_number_of_sites(2), 300000)
        self.assertEqual(t.get_min_number_of_sites(), 300000)
        self.assertEqual(t.get_max_number_of_sites(), 500000)
        self.assertEqual(t.get_mean_number_of_sites(), 400000)

        self.assertEqual(t.numbers_of_variable_sites, (13154, 20005, 29310))
        self.assertEqual(t.get_number_of_variable_sites(0), 13154)
        self.assertEqual(t.get_number_of_variable_sites(1), 20005)
        self.assertEqual(t.get_number_of_variable_sites(2), 29310)
        self.assertEqual(t.get_min_number_of_variable_sites(), 13154)
        self.assertEqual(t.get_max_number_of_variable_sites(), 29310)
        self.assertApproxEqual(t.get_mean_number_of_variable_sites(), 20823.0)

        self.assertEqual(t.numbers_of_patterns, (61, 61, 61))
        self.assertEqual(t.get_number_of_patterns(0), 61)
        self.assertEqual(t.get_number_of_patterns(1), 61)
        self.assertEqual(t.get_number_of_patterns(2), 61)
        self.assertEqual(t.get_min_number_of_patterns(), 61)
        self.assertEqual(t.get_max_number_of_patterns(), 61)
        self.assertApproxEqual(t.get_mean_number_of_patterns(), 61.0)


class MsbayesConfigTestCase(PycoevolityTestCase):

    def setUp(self):
        self.set_up()
        self.cfg_path = package_paths.data_path(
                'msbayes.cfg')
        self.dpp_cfg_path = package_paths.data_path(
                'dpp-msbayes.cfg')
        self.dpp_sps_cfg_path = package_paths.data_path(
                'dpp-msbayes-subs-per-site.cfg')
        self.expected_alignments = {
            'species1': {
                'mt': (
                    (
                        (
                            'species1_mt_org1_pop1',
                            tuple('CTAGGAATTT')
                        ),
                        (
                            'species1_mt_org2_pop1',
                            tuple('CTAGGAATTT')
                        ),
                    ),
                    (
                        (
                            'species1_mt_org3_pop2',
                            tuple('CTAGGAATTC')
                        ),
                        (
                            'species1_mt_org4_pop2',
                            tuple('CTAGGAATTC')
                        ),
                        (
                            'species1_mt_org5_pop2',
                            tuple('CTAGGAATYC')
                        ),
                    ),
                ),
                'nuc': (
                    (
                        (
                            'species1_nuc_org1a_pop1',
                            tuple('AAGTTCTATG')
                        ),
                        (
                            'species1_nuc_org1b_pop1',
                            tuple('AAGTTCTATG')
                        ),
                        (
                            'species1_nuc_org2a_pop1',
                            tuple('AAGTTCTATG')
                        ),
                        (
                            'species1_nuc_org2b_pop1',
                            tuple('AAGTTCTATG')
                        ),
                    ),
                    (
                        (
                            'species1_nuc_org3a_pop2',
                            tuple('GAGTTCTATG')
                        ),
                        (
                            'species1_nuc_org3b_pop2',
                            tuple('GAGTTCTATG')
                        ),
                        (
                            'species1_nuc_org4a_pop2',
                            tuple('GAGTTCTATG')
                        ),
                        (
                            'species1_nuc_org4b_pop2',
                            tuple('GAGTTCTATG')
                        ),
                        (
                            'species1_nuc_org5a_pop2',
                            tuple('GAGTTCTATG')
                        ),
                        (
                            'species1_nuc_org5b_pop2',
                            tuple('GAGTTCTATG')
                        ),
                    ),
                ),
            },
            'species2': {
                'mt': (
                    (
                        (
                            'species2_mt_org1_pop1',
                            tuple('TTAAGAATTT')
                        ),
                        (
                            'species2_mt_org2_pop1',
                            tuple('TTAAGAATTT')
                        ),
                        (
                            'species2_mt_org3_pop1',
                            tuple('TTAAGAATTC')
                        ),
                    ),
                    (
                        (
                            'species2_mt_org4_pop2',
                            tuple('TTAAGAATTC')
                        ),
                        (
                            'species2_mt_org5_pop2',
                            tuple('TTAARAATCC')
                        ),
                    ),
                ),
                'nuc': (
                    (
                        (
                            'species2_nuc_org1a_pop1',
                            tuple('AAGTTCCATA')
                        ),
                        (
                            'species2_nuc_org1b_pop1',
                            tuple('AAGTTCCATA')
                        ),
                        (
                            'species2_nuc_org2a_pop1',
                            tuple('AAGTTCCATA')
                        ),
                        (
                            'species2_nuc_org2b_pop1',
                            tuple('AAGTTCCATA')
                        ),
                        (
                            'species2_nuc_org3a_pop1',
                            tuple('GAGTTCCATA')
                        ),
                        (
                            'species2_nuc_org3b_pop1',
                            tuple('GAGTTCCATA')
                        ),
                    ),
                    (
                        (
                            'species2_nuc_org4a_pop2',
                            tuple('GAGTTCCATA')
                        ),
                        (
                            'species2_nuc_org4b_pop2',
                            tuple('GAGTTCCATA')
                        ),
                        (
                            'species2_nuc_org5a_pop2',
                            tuple('GAGTTCCATA')
                        ),
                        (
                            'species2_nuc_org5b_pop2',
                            tuple('GAGTTCCATA')
                        ),
                    ),
                ),
            },
        }
        self.expected_recoded_alignments = {}
        for taxon, locus_data in self.expected_alignments.items():
            if not taxon in self.expected_recoded_alignments:
                self.expected_recoded_alignments[taxon] = {}
            for locus, align_data in locus_data.items():
                new_seqs = []
                for pop_seqs in align_data:
                    new_pop_seqs = []
                    for seq_label, seq in pop_seqs:
                        new_seq = ''.join(seq)
                        new_seq = new_seq.replace('Y', '?')
                        new_seq = new_seq.replace('R', '?')
                        new_pop_seqs.append(
                            (
                                seq_label,
                                tuple(new_seq),
                            )
                        )
                    new_seqs.append(tuple(new_pop_seqs))
                self.expected_recoded_alignments[taxon][locus] = tuple(new_seqs)
        self.expected_concat_alignments = {
            'species1': [
                        [
                            'species1_mt_org1_pop1_comparison1pop1',
                            'CTAGGAATTT??????????'
                        ],
                        [
                            'species1_mt_org2_pop1_comparison1pop1',
                            'CTAGGAATTT??????????'
                        ],
                        [
                            'species1_mt_org3_pop2_comparison1pop2',
                            'CTAGGAATTC??????????'
                        ],
                        [
                            'species1_mt_org4_pop2_comparison1pop2',
                            'CTAGGAATTC??????????'
                        ],
                        [
                            'species1_mt_org5_pop2_comparison1pop2',
                            'CTAGGAATYC??????????'
                        ],
                        [
                            'species1_nuc_org1a_pop1_comparison1pop1',
                            '??????????AAGTTCTATG'
                        ],
                        [
                            'species1_nuc_org1b_pop1_comparison1pop1',
                            '??????????AAGTTCTATG'
                        ],
                        [
                            'species1_nuc_org2a_pop1_comparison1pop1',
                            '??????????AAGTTCTATG'
                        ],
                        [
                            'species1_nuc_org2b_pop1_comparison1pop1',
                            '??????????AAGTTCTATG'
                        ],
                        [
                            'species1_nuc_org3a_pop2_comparison1pop2',
                            '??????????GAGTTCTATG'
                        ],
                        [
                            'species1_nuc_org3b_pop2_comparison1pop2',
                            '??????????GAGTTCTATG'
                        ],
                        [
                            'species1_nuc_org4a_pop2_comparison1pop2',
                            '??????????GAGTTCTATG'
                        ],
                        [
                            'species1_nuc_org4b_pop2_comparison1pop2',
                            '??????????GAGTTCTATG'
                        ],
                        [
                            'species1_nuc_org5a_pop2_comparison1pop2',
                            '??????????GAGTTCTATG'
                        ],
                        [
                            'species1_nuc_org5b_pop2_comparison1pop2',
                            '??????????GAGTTCTATG'
                        ],
            ],
            'species2': [
                        [
                            'species2_mt_org1_pop1_comparison2pop1',
                            'TTAAGAATTT??????????'
                        ],
                        [
                            'species2_mt_org2_pop1_comparison2pop1',
                            'TTAAGAATTT??????????'
                        ],
                        [
                            'species2_mt_org3_pop1_comparison2pop1',
                            'TTAAGAATTC??????????'
                        ],
                        [
                            'species2_mt_org4_pop2_comparison2pop2',
                            'TTAAGAATTC??????????'
                        ],
                        [
                            'species2_mt_org5_pop2_comparison2pop2',
                            'TTAARAATCC??????????'
                        ],
                        [
                            'species2_nuc_org1a_pop1_comparison2pop1',
                            '??????????AAGTTCCATA'
                        ],
                        [
                            'species2_nuc_org1b_pop1_comparison2pop1',
                            '??????????AAGTTCCATA'
                        ],
                        [
                            'species2_nuc_org2a_pop1_comparison2pop1',
                            '??????????AAGTTCCATA'
                        ],
                        [
                            'species2_nuc_org2b_pop1_comparison2pop1',
                            '??????????AAGTTCCATA'
                        ],
                        [
                            'species2_nuc_org3a_pop1_comparison2pop1',
                            '??????????GAGTTCCATA'
                        ],
                        [
                            'species2_nuc_org3b_pop1_comparison2pop1',
                            '??????????GAGTTCCATA'
                        ],
                        [
                            'species2_nuc_org4a_pop2_comparison2pop2',
                            '??????????GAGTTCCATA'
                        ],
                        [
                            'species2_nuc_org4b_pop2_comparison2pop2',
                            '??????????GAGTTCCATA'
                        ],
                        [
                            'species2_nuc_org5a_pop2_comparison2pop2',
                            '??????????GAGTTCCATA'
                        ],
                        [
                            'species2_nuc_org5b_pop2_comparison2pop2',
                            '??????????GAGTTCCATA'
                        ],
            ],
        }
        self.expected_concat_alignments_recode = {
            'species1': [
                        [
                            'species1_mt_org1_pop1_comparison1pop1',
                            'CTAGGAATTT??????????'
                        ],
                        [
                            'species1_mt_org2_pop1_comparison1pop1',
                            'CTAGGAATTT??????????'
                        ],
                        [
                            'species1_mt_org3_pop2_comparison1pop2',
                            'CTAGGAATTC??????????'
                        ],
                        [
                            'species1_mt_org4_pop2_comparison1pop2',
                            'CTAGGAATTC??????????'
                        ],
                        [
                            'species1_mt_org5_pop2_comparison1pop2',
                            'CTAGGAAT?C??????????'
                        ],
                        [
                            'species1_nuc_org1a_pop1_comparison1pop1',
                            '??????????AAGTTCTATG'
                        ],
                        [
                            'species1_nuc_org1b_pop1_comparison1pop1',
                            '??????????AAGTTCTATG'
                        ],
                        [
                            'species1_nuc_org2a_pop1_comparison1pop1',
                            '??????????AAGTTCTATG'
                        ],
                        [
                            'species1_nuc_org2b_pop1_comparison1pop1',
                            '??????????AAGTTCTATG'
                        ],
                        [
                            'species1_nuc_org3a_pop2_comparison1pop2',
                            '??????????GAGTTCTATG'
                        ],
                        [
                            'species1_nuc_org3b_pop2_comparison1pop2',
                            '??????????GAGTTCTATG'
                        ],
                        [
                            'species1_nuc_org4a_pop2_comparison1pop2',
                            '??????????GAGTTCTATG'
                        ],
                        [
                            'species1_nuc_org4b_pop2_comparison1pop2',
                            '??????????GAGTTCTATG'
                        ],
                        [
                            'species1_nuc_org5a_pop2_comparison1pop2',
                            '??????????GAGTTCTATG'
                        ],
                        [
                            'species1_nuc_org5b_pop2_comparison1pop2',
                            '??????????GAGTTCTATG'
                        ],
            ],
            'species2': [
                        [
                            'species2_mt_org1_pop1_comparison2pop1',
                            'TTAAGAATTT??????????'
                        ],
                        [
                            'species2_mt_org2_pop1_comparison2pop1',
                            'TTAAGAATTT??????????'
                        ],
                        [
                            'species2_mt_org3_pop1_comparison2pop1',
                            'TTAAGAATTC??????????'
                        ],
                        [
                            'species2_mt_org4_pop2_comparison2pop2',
                            'TTAAGAATTC??????????'
                        ],
                        [
                            'species2_mt_org5_pop2_comparison2pop2',
                            'TTAA?AATCC??????????'
                        ],
                        [
                            'species2_nuc_org1a_pop1_comparison2pop1',
                            '??????????AAGTTCCATA'
                        ],
                        [
                            'species2_nuc_org1b_pop1_comparison2pop1',
                            '??????????AAGTTCCATA'
                        ],
                        [
                            'species2_nuc_org2a_pop1_comparison2pop1',
                            '??????????AAGTTCCATA'
                        ],
                        [
                            'species2_nuc_org2b_pop1_comparison2pop1',
                            '??????????AAGTTCCATA'
                        ],
                        [
                            'species2_nuc_org3a_pop1_comparison2pop1',
                            '??????????GAGTTCCATA'
                        ],
                        [
                            'species2_nuc_org3b_pop1_comparison2pop1',
                            '??????????GAGTTCCATA'
                        ],
                        [
                            'species2_nuc_org4a_pop2_comparison2pop2',
                            '??????????GAGTTCCATA'
                        ],
                        [
                            'species2_nuc_org4b_pop2_comparison2pop2',
                            '??????????GAGTTCCATA'
                        ],
                        [
                            'species2_nuc_org5a_pop2_comparison2pop2',
                            '??????????GAGTTCCATA'
                        ],
                        [
                            'species2_nuc_org5b_pop2_comparison2pop2',
                            '??????????GAGTTCCATA'
                        ],
            ],
        }

    def tearDown(self):
        self.tear_down()

    def test_invalid_config(self):
        invalid_cfg_path = package_paths.data_path(
            'ecoevolity-std-out.txt')

        self.assertRaises(Exception, parsing.MsbayesConfig, invalid_cfg_path)

    def test_parsing_msbayes_config(self):
        cfg = parsing.MsbayesConfig(
            self.cfg_path,
            recode_ambig_states_as_missing = False,
        )
        self.assertEqual(cfg.npairs, 2)

        expected_taxa = ["species1", "species2"]
        taxa = sorted(cfg.taxa)
        self.assertEqual(expected_taxa, taxa)

        self.assertEqual(cfg.using_dpp_model(), False)
        self.assertEqual(cfg.using_time_in_subs_per_site(), False)

        expected_eco_model = (
            'global_comparison_settings:\n'
            '    ploidy: 1\n'
            '    genotypes_are_diploid: false\n'
            '    markers_are_dominant: false\n'
            '    constant_sites_removed: false\n'
            '    population_name_delimiter: \" \"\n'
            '    population_name_is_prefix: false\n'
            '    equal_population_sizes: false\n'
            '    parameters:\n'
            '        freq_1:\n'
            '            value: 0.5\n'
            '            estimate: false\n'
            '        mutation_rate:\n'
            '            value: 1.0\n'
            '            estimate: false\n'
            '        root_relative_population_size:\n'
            '            value: 1.0\n'
            '            estimate: true\n'
            '            prior:\n'
            '                gamma_distribution:\n'
            '                    shape: 100.0\n'
            '                    scale: 0.01\n'
            '        population_size:\n'
            '            estimate: true\n'
            '            prior:\n'
            '                gamma_distribution:\n'
            '                    shape: 5.0\n'
            '                    scale: 0.0002\n'
        )

        s = StringIO()
        cfg.write_ecoevolity_model_settings(s)
        self.assertEqual(expected_eco_model, s.getvalue())

        a = cfg.sample_table.alignments
        alignments = {}
        for taxon, locus_data in a.items():
            if not taxon in alignments:
                alignments[taxon] = {}
            for locus, msb_alignment in locus_data.items():
                alignments[taxon][locus] =  msb_alignment.sequences
        self.assertEqual(alignments, self.expected_alignments)

        concat_alignments = {}
        for comparison_label, data in parsing.Loci.iter_from_msbayes_config(
            cfg,
            remove_triallelic_sites = False,
            convert_to_binary = False,
        ):
            s = StringIO()
            data.write_phylip(s)
            s.seek(0)
            sequences = []
            locus_2_idx = 0
            for i, line in enumerate(s):
                if i < 1:
                    continue
                line = line.strip()
                if line == '':
                    continue
                data = line.split()
                if len(data) == 2:
                    sequences.append(data)
                elif len(data) == 1:
                    sequences[locus_2_idx][1] += data[0]
                    locus_2_idx += 1
                else:
                    raise Exception('Unexpected phylip file line in test')
            concat_alignments[comparison_label] = sequences
        self.assertEqual(self.expected_concat_alignments, concat_alignments)

    def test_parsing_msbayes_config_recode(self):
        cfg = parsing.MsbayesConfig(
            self.cfg_path,
            recode_ambig_states_as_missing = True,
        )
        self.assertEqual(cfg.npairs, 2)

        expected_taxa = ["species1", "species2"]
        taxa = sorted(cfg.taxa)
        self.assertEqual(expected_taxa, taxa)

        self.assertEqual(cfg.using_dpp_model(), False)
        self.assertEqual(cfg.using_time_in_subs_per_site(), False)

        expected_eco_model = (
            'global_comparison_settings:\n'
            '    ploidy: 1\n'
            '    genotypes_are_diploid: false\n'
            '    markers_are_dominant: false\n'
            '    constant_sites_removed: false\n'
            '    population_name_delimiter: \" \"\n'
            '    population_name_is_prefix: false\n'
            '    equal_population_sizes: false\n'
            '    parameters:\n'
            '        freq_1:\n'
            '            value: 0.5\n'
            '            estimate: false\n'
            '        mutation_rate:\n'
            '            value: 1.0\n'
            '            estimate: false\n'
            '        root_relative_population_size:\n'
            '            value: 1.0\n'
            '            estimate: true\n'
            '            prior:\n'
            '                gamma_distribution:\n'
            '                    shape: 100.0\n'
            '                    scale: 0.01\n'
            '        population_size:\n'
            '            estimate: true\n'
            '            prior:\n'
            '                gamma_distribution:\n'
            '                    shape: 5.0\n'
            '                    scale: 0.0002\n'
        )

        s = StringIO()
        cfg.write_ecoevolity_model_settings(s)
        self.assertEqual(expected_eco_model, s.getvalue())

        a = cfg.sample_table.alignments
        alignments = {}
        for taxon, locus_data in a.items():
            if not taxon in alignments:
                alignments[taxon] = {}
            for locus, msb_alignment in locus_data.items():
                alignments[taxon][locus] =  msb_alignment.sequences
        self.assertEqual(alignments, self.expected_recoded_alignments)

        concat_alignments = {}
        for comparison_label, data in parsing.Loci.iter_from_msbayes_config(
            cfg,
            remove_triallelic_sites = False,
            convert_to_binary = False,
        ):
            s = StringIO()
            data.write_phylip(s)
            s.seek(0)
            sequences = []
            locus_2_idx = 0
            for i, line in enumerate(s):
                if i < 1:
                    continue
                line = line.strip()
                if line == '':
                    continue
                data = line.split()
                if len(data) == 2:
                    sequences.append(data)
                elif len(data) == 1:
                    sequences[locus_2_idx][1] += data[0]
                    locus_2_idx += 1
                else:
                    raise Exception('Unexpected phylip file line in test')
            concat_alignments[comparison_label] = sequences
        self.assertEqual(self.expected_concat_alignments_recode, concat_alignments)

    def test_parsing_dpp_msbayes_config(self):
        cfg = parsing.MsbayesConfig(
            self.dpp_cfg_path,
            recode_ambig_states_as_missing = False,
        )
        self.assertEqual(cfg.npairs, 2)

        expected_taxa = ["species1", "species2"]
        taxa = sorted(cfg.taxa)
        self.assertEqual(expected_taxa, taxa)

        self.assertEqual(cfg.using_dpp_model(), True)
        self.assertEqual(cfg.using_time_in_subs_per_site(), False)

        expected_eco_model = (
            'event_model_prior:\n'
            '    dirichlet_process:\n'
            '        parameters:\n'
            '            concentration:\n'
            '                estimate: true\n'
            '                prior:\n'
            '                    gamma_distribution:\n'
            '                        shape: 1.5\n'
            '                        scale: 5.0\n'
            '\n'
            'event_time_prior:\n'
            '    gamma_distribution:\n'
            '        shape: 1.0\n'
            '        scale: 0.05\n'
            '\n'
            'global_comparison_settings:\n'
            '    ploidy: 1\n'
            '    genotypes_are_diploid: false\n'
            '    markers_are_dominant: false\n'
            '    constant_sites_removed: false\n'
            '    population_name_delimiter: \" \"\n'
            '    population_name_is_prefix: false\n'
            '    equal_population_sizes: false\n'
            '    parameters:\n'
            '        freq_1:\n'
            '            value: 0.5\n'
            '            estimate: false\n'
            '        mutation_rate:\n'
            '            value: 1.0\n'
            '            estimate: false\n'
            '        root_relative_population_size:\n'
            '            value: 1.0\n'
            '            estimate: true\n'
            '            prior:\n'
            '                gamma_distribution:\n'
            '                    shape: 100.0\n'
            '                    scale: 0.01\n'
            '        population_size:\n'
            '            estimate: true\n'
            '            prior:\n'
            '                gamma_distribution:\n'
            '                    shape: 1.0\n'
            f'                    scale: {0.005/4.0}\n'
        )

        s = StringIO()
        cfg.write_ecoevolity_model_settings(s)
        self.assertEqual(expected_eco_model, s.getvalue())

        a = cfg.sample_table.alignments
        alignments = {}
        for taxon, locus_data in a.items():
            if not taxon in alignments:
                alignments[taxon] = {}
            for locus, msb_alignment in locus_data.items():
                alignments[taxon][locus] =  msb_alignment.sequences
        self.assertEqual(alignments, self.expected_alignments)

        concat_alignments = {}
        for comparison_label, data in parsing.Loci.iter_from_msbayes_config(
            cfg,
            remove_triallelic_sites = False,
            convert_to_binary = False,
        ):
            s = StringIO()
            data.write_phylip(s)
            s.seek(0)
            sequences = []
            locus_2_idx = 0
            for i, line in enumerate(s):
                if i < 1:
                    continue
                line = line.strip()
                if line == '':
                    continue
                data = line.split()
                if len(data) == 2:
                    sequences.append(data)
                elif len(data) == 1:
                    sequences[locus_2_idx][1] += data[0]
                    locus_2_idx += 1
                else:
                    raise Exception('Unexpected phylip file line in test')
            concat_alignments[comparison_label] = sequences
        self.assertEqual(self.expected_concat_alignments, concat_alignments)

    def test_parsing_dpp_msbayes_config_recode(self):
        cfg = parsing.MsbayesConfig(
            self.dpp_cfg_path,
            recode_ambig_states_as_missing = True,
        )
        self.assertEqual(cfg.npairs, 2)

        expected_taxa = ["species1", "species2"]
        taxa = sorted(cfg.taxa)
        self.assertEqual(expected_taxa, taxa)

        self.assertEqual(cfg.using_dpp_model(), True)
        self.assertEqual(cfg.using_time_in_subs_per_site(), False)

        expected_eco_model = (
            'event_model_prior:\n'
            '    dirichlet_process:\n'
            '        parameters:\n'
            '            concentration:\n'
            '                estimate: true\n'
            '                prior:\n'
            '                    gamma_distribution:\n'
            '                        shape: 1.5\n'
            '                        scale: 5.0\n'
            '\n'
            'event_time_prior:\n'
            '    gamma_distribution:\n'
            '        shape: 1.0\n'
            '        scale: 0.05\n'
            '\n'
            'global_comparison_settings:\n'
            '    ploidy: 1\n'
            '    genotypes_are_diploid: false\n'
            '    markers_are_dominant: false\n'
            '    constant_sites_removed: false\n'
            '    population_name_delimiter: \" \"\n'
            '    population_name_is_prefix: false\n'
            '    equal_population_sizes: false\n'
            '    parameters:\n'
            '        freq_1:\n'
            '            value: 0.5\n'
            '            estimate: false\n'
            '        mutation_rate:\n'
            '            value: 1.0\n'
            '            estimate: false\n'
            '        root_relative_population_size:\n'
            '            value: 1.0\n'
            '            estimate: true\n'
            '            prior:\n'
            '                gamma_distribution:\n'
            '                    shape: 100.0\n'
            '                    scale: 0.01\n'
            '        population_size:\n'
            '            estimate: true\n'
            '            prior:\n'
            '                gamma_distribution:\n'
            '                    shape: 1.0\n'
            f'                    scale: {0.005/4.0}\n'
        )

        s = StringIO()
        cfg.write_ecoevolity_model_settings(s)
        self.assertEqual(expected_eco_model, s.getvalue())

        a = cfg.sample_table.alignments
        alignments = {}
        for taxon, locus_data in a.items():
            if not taxon in alignments:
                alignments[taxon] = {}
            for locus, msb_alignment in locus_data.items():
                alignments[taxon][locus] =  msb_alignment.sequences
        self.assertEqual(alignments, self.expected_recoded_alignments)

        concat_alignments = {}
        for comparison_label, data in parsing.Loci.iter_from_msbayes_config(
            cfg,
            remove_triallelic_sites = False,
            convert_to_binary = False,
        ):
            s = StringIO()
            data.write_phylip(s)
            s.seek(0)
            sequences = []
            locus_2_idx = 0
            for i, line in enumerate(s):
                if i < 1:
                    continue
                line = line.strip()
                if line == '':
                    continue
                data = line.split()
                if len(data) == 2:
                    sequences.append(data)
                elif len(data) == 1:
                    sequences[locus_2_idx][1] += data[0]
                    locus_2_idx += 1
                else:
                    raise Exception('Unexpected phylip file line in test')
            concat_alignments[comparison_label] = sequences
        self.assertEqual(self.expected_concat_alignments_recode, concat_alignments)

    def test_parsing_dpp_sps_msbayes_config(self):
        cfg = parsing.MsbayesConfig(
            self.dpp_sps_cfg_path,
            recode_ambig_states_as_missing = False,
        )
        self.assertEqual(cfg.npairs, 2)

        expected_taxa = ["species1", "species2"]
        taxa = sorted(cfg.taxa)
        self.assertEqual(expected_taxa, taxa)

        self.assertEqual(cfg.using_dpp_model(), True)
        self.assertEqual(cfg.using_time_in_subs_per_site(), True)

        expected_eco_model = (
            'event_model_prior:\n'
            '    dirichlet_process:\n'
            '        parameters:\n'
            '            concentration:\n'
            '                estimate: true\n'
            '                prior:\n'
            '                    gamma_distribution:\n'
            '                        shape: 1.5\n'
            '                        scale: 5.0\n'
            '\n'
            'event_time_prior:\n'
            '    gamma_distribution:\n'
            '        shape: 1.0\n'
            '        scale: 0.1\n'
            '\n'
            'global_comparison_settings:\n'
            '    ploidy: 1\n'
            '    genotypes_are_diploid: false\n'
            '    markers_are_dominant: false\n'
            '    constant_sites_removed: false\n'
            '    population_name_delimiter: \" \"\n'
            '    population_name_is_prefix: false\n'
            '    equal_population_sizes: false\n'
            '    parameters:\n'
            '        freq_1:\n'
            '            value: 0.5\n'
            '            estimate: false\n'
            '        mutation_rate:\n'
            '            value: 1.0\n'
            '            estimate: false\n'
            '        root_relative_population_size:\n'
            '            value: 1.0\n'
            '            estimate: true\n'
            '            prior:\n'
            '                gamma_distribution:\n'
            '                    shape: 100.0\n'
            '                    scale: 0.01\n'
            '        population_size:\n'
            '            estimate: true\n'
            '            prior:\n'
            '                gamma_distribution:\n'
            '                    shape: 1.0\n'
            f'                    scale: {0.005/4.0}\n'
        )

        s = StringIO()
        cfg.write_ecoevolity_model_settings(s)
        self.assertEqual(expected_eco_model, s.getvalue())

        a = cfg.sample_table.alignments
        alignments = {}
        for taxon, locus_data in a.items():
            if not taxon in alignments:
                alignments[taxon] = {}
            for locus, msb_alignment in locus_data.items():
                alignments[taxon][locus] =  msb_alignment.sequences
        self.assertEqual(alignments, self.expected_alignments)

        concat_alignments = {}
        for comparison_label, data in parsing.Loci.iter_from_msbayes_config(
            cfg,
            remove_triallelic_sites = False,
            convert_to_binary = False,
        ):
            s = StringIO()
            data.write_phylip(s)
            s.seek(0)
            sequences = []
            locus_2_idx = 0
            for i, line in enumerate(s):
                if i < 1:
                    continue
                line = line.strip()
                if line == '':
                    continue
                data = line.split()
                if len(data) == 2:
                    sequences.append(data)
                elif len(data) == 1:
                    sequences[locus_2_idx][1] += data[0]
                    locus_2_idx += 1
                else:
                    raise Exception('Unexpected phylip file line in test')
            concat_alignments[comparison_label] = sequences
        self.assertEqual(self.expected_concat_alignments, concat_alignments)

    def test_parsing_dpp_sps_msbayes_config_recode(self):
        cfg = parsing.MsbayesConfig(
            self.dpp_sps_cfg_path,
            recode_ambig_states_as_missing = True,
        )
        self.assertEqual(cfg.npairs, 2)

        expected_taxa = ["species1", "species2"]
        taxa = sorted(cfg.taxa)
        self.assertEqual(expected_taxa, taxa)

        self.assertEqual(cfg.using_dpp_model(), True)
        self.assertEqual(cfg.using_time_in_subs_per_site(), True)

        expected_eco_model = (
            'event_model_prior:\n'
            '    dirichlet_process:\n'
            '        parameters:\n'
            '            concentration:\n'
            '                estimate: true\n'
            '                prior:\n'
            '                    gamma_distribution:\n'
            '                        shape: 1.5\n'
            '                        scale: 5.0\n'
            '\n'
            'event_time_prior:\n'
            '    gamma_distribution:\n'
            '        shape: 1.0\n'
            '        scale: 0.1\n'
            '\n'
            'global_comparison_settings:\n'
            '    ploidy: 1\n'
            '    genotypes_are_diploid: false\n'
            '    markers_are_dominant: false\n'
            '    constant_sites_removed: false\n'
            '    population_name_delimiter: \" \"\n'
            '    population_name_is_prefix: false\n'
            '    equal_population_sizes: false\n'
            '    parameters:\n'
            '        freq_1:\n'
            '            value: 0.5\n'
            '            estimate: false\n'
            '        mutation_rate:\n'
            '            value: 1.0\n'
            '            estimate: false\n'
            '        root_relative_population_size:\n'
            '            value: 1.0\n'
            '            estimate: true\n'
            '            prior:\n'
            '                gamma_distribution:\n'
            '                    shape: 100.0\n'
            '                    scale: 0.01\n'
            '        population_size:\n'
            '            estimate: true\n'
            '            prior:\n'
            '                gamma_distribution:\n'
            '                    shape: 1.0\n'
            f'                    scale: {0.005/4.0}\n'
        )

        s = StringIO()
        cfg.write_ecoevolity_model_settings(s)
        self.assertEqual(expected_eco_model, s.getvalue())

        a = cfg.sample_table.alignments
        alignments = {}
        for taxon, locus_data in a.items():
            if not taxon in alignments:
                alignments[taxon] = {}
            for locus, msb_alignment in locus_data.items():
                alignments[taxon][locus] =  msb_alignment.sequences
        self.assertEqual(alignments, self.expected_recoded_alignments)

        concat_alignments = {}
        for comparison_label, data in parsing.Loci.iter_from_msbayes_config(
            cfg,
            remove_triallelic_sites = False,
            convert_to_binary = False,
        ):
            s = StringIO()
            data.write_phylip(s)
            s.seek(0)
            sequences = []
            locus_2_idx = 0
            for i, line in enumerate(s):
                if i < 1:
                    continue
                line = line.strip()
                if line == '':
                    continue
                data = line.split()
                if len(data) == 2:
                    sequences.append(data)
                elif len(data) == 1:
                    sequences[locus_2_idx][1] += data[0]
                    locus_2_idx += 1
                else:
                    raise Exception('Unexpected phylip file line in test')
            concat_alignments[comparison_label] = sequences
        self.assertEqual(self.expected_concat_alignments_recode, concat_alignments)


class LociTestBase(PycoevolityTestCase):
    """
    Helpers for building tiny loci inputs in temp files.

    All expected values in the subclasses are worked out by hand.
    """

    def setUp(self):
        self.set_up()

    def tearDown(self):
        self.tear_down()

    def write_fasta(self, labeled_seqs, prefix = "temp-locus"):
        path = self.get_test_path(prefix = prefix)
        with open(path, "w") as out:
            for label, seq in labeled_seqs:
                out.write(">{0}\n{1}\n".format(label, seq))
        return path

    def write_pyrad(self, loci, prefix = "temp-loci"):
        path = self.get_test_path(prefix = prefix)
        with open(path, "w") as out:
            for locus in loci:
                for label, seq in locus:
                    out.write("{0}    {1}\n".format(label, seq))
                out.write("//                  |\n")
        return path

    def get_phylip(self, data):
        s = StringIO()
        data.write_phylip(s)
        return s.getvalue()


class LociTriallelicTestCase(LociTestBase):

    def get_fasta_path(self):
        # Site 1 is A/G/T (triallelic); others are not.
        return self.write_fasta([
                ("a", "ACGA"),
                ("b", "GCTA"),
                ("c", "TCGA"),
                ])

    def get_pyrad_path(self):
        # Locus 1: site 1 is A/G/T. Locus 2: site 1 is A/C/G.
        return self.write_pyrad([
                [(">a", "ACGA"), (">b", "GCTA"), (">c", "TCGA")],
                [(">a", "AT"), (">b", "CT"), (">c", "GT")],
                ])

    def test_default_counts_but_keeps(self):
        data = parsing.Loci.from_fastas([self.get_fasta_path()])
        self.assertEqual(data.number_of_triallelic_sites_found, 1)
        self.assertEqual(data.number_of_triallelic_sites_removed, 0)
        self.assertEqual(data.number_of_sites, 4)
        self.assertEqual(data.number_of_loci, 1)
        self.assertEqual(self.get_phylip(data),
                "3 4\n"
                "a    ACGA\n"
                "b    GCTA\n"
                "c    TCGA\n")

    def test_remove(self):
        data = parsing.Loci.from_fastas([self.get_fasta_path()],
                remove_triallelic_sites = True)
        self.assertEqual(data.number_of_triallelic_sites_found, 1)
        self.assertEqual(data.number_of_triallelic_sites_removed, 1)
        self.assertEqual(data.number_of_sites, 3)
        self.assertEqual(self.get_phylip(data),
                "3 3\n"
                "a    CGA\n"
                "b    CTA\n"
                "c    CGA\n")

    def test_binary(self):
        data = parsing.Loci.from_fastas([self.get_fasta_path()],
                convert_to_binary = True)
        self.assertEqual(data.number_of_triallelic_sites_found, 1)
        self.assertEqual(data.number_of_triallelic_sites_removed, 0)
        self.assertEqual(data.number_of_sites, 4)
        self.assertEqual(self.get_phylip(data),
                "3 4\n"
                "a    0000\n"
                "b    2020\n"
                "c    2000\n")

    def test_remove_and_binary(self):
        # Bug B3: currently raises IndexError.
        data = parsing.Loci.from_fastas([self.get_fasta_path()],
                remove_triallelic_sites = True,
                convert_to_binary = True)
        self.assertEqual(data.number_of_triallelic_sites_found, 1)
        self.assertEqual(data.number_of_triallelic_sites_removed, 1)
        self.assertEqual(data.number_of_sites, 3)
        self.assertEqual(self.get_phylip(data),
                "3 3\n"
                "a    000\n"
                "b    020\n"
                "c    000\n")

    def test_pyrad_default(self):
        data = parsing.Loci.from_pyrad(self.get_pyrad_path())
        self.assertEqual(data.number_of_triallelic_sites_found, 2)
        self.assertEqual(data.number_of_triallelic_sites_removed, 0)
        self.assertEqual(data.number_of_loci, 2)
        self.assertEqual(data.number_of_sites, 6)
        self.assertEqual(self.get_phylip(data),
                "3 6\n"
                ">a    ACGA\n"
                ">b    GCTA\n"
                ">c    TCGA\n"
                "\n"
                "AT\n"
                "CT\n"
                "GT\n")

    def test_pyrad_remove(self):
        data = parsing.Loci.from_pyrad(self.get_pyrad_path(),
                remove_triallelic_sites = True)
        self.assertEqual(data.number_of_triallelic_sites_found, 2)
        self.assertEqual(data.number_of_triallelic_sites_removed, 2)
        self.assertEqual(data.number_of_sites, 4)
        self.assertEqual(self.get_phylip(data),
                "3 4\n"
                ">a    CGA\n"
                ">b    CTA\n"
                ">c    CGA\n"
                "\n"
                "T\n"
                "T\n"
                "T\n")

    def test_pyrad_binary(self):
        # Locus 2 site 1: state0 A, state1 C; G is recoded to C.
        data = parsing.Loci.from_pyrad(self.get_pyrad_path(),
                convert_to_binary = True)
        self.assertEqual(data.number_of_triallelic_sites_found, 2)
        self.assertEqual(data.number_of_sites, 6)
        self.assertEqual(self.get_phylip(data),
                "3 6\n"
                ">a    0000\n"
                ">b    2020\n"
                ">c    2000\n"
                "\n"
                "00\n"
                "20\n"
                "20\n")

    def test_pyrad_remove_and_binary(self):
        # Bug B3: currently raises IndexError.
        data = parsing.Loci.from_pyrad(self.get_pyrad_path(),
                remove_triallelic_sites = True,
                convert_to_binary = True)
        self.assertEqual(data.number_of_triallelic_sites_found, 2)
        self.assertEqual(data.number_of_triallelic_sites_removed, 2)
        self.assertEqual(data.number_of_sites, 4)
        self.assertEqual(self.get_phylip(data),
                "3 4\n"
                ">a    000\n"
                ">b    020\n"
                ">c    000\n"
                "\n"
                "0\n"
                "0\n"
                "0\n")


class LociBinaryConversionTestCase(LociTestBase):

    def test_ambiguity_codes(self):
        # Column 1: R A G Y. state0 A and state1 G come from R.
        #   R -> (A, G) -> one non-state0 state -> 1
        #   A -> 0
        #   G -> 2
        #   Y -> (C, T) -> (G, G) -> two non-state0 states -> 2
        # Column 2: A C A C -> 0 2 0 2
        path = self.write_fasta([
                ("a", "RA"),
                ("b", "AC"),
                ("c", "GA"),
                ("d", "YC"),
                ])
        data = parsing.Loci.from_fastas([path], convert_to_binary = True)
        # Column 1 has states A, C, G, T
        self.assertEqual(data.number_of_triallelic_sites_found, 1)
        self.assertEqual(data.number_of_sites, 2)
        self.assertEqual(self.get_phylip(data),
                "4 2\n"
                "a    10\n"
                "b    02\n"
                "c    20\n"
                "d    22\n")

    def test_leading_missing_data(self):
        # Column 1: ? C T -> ? 0 2
        # Column 2: A A A -> 0 0 0
        # Column 3: ? ? ? -> all missing, unchanged
        # Column 4: - G A -> - 0 2
        path = self.write_fasta([
                ("a", "?A?-"),
                ("b", "CA?G"),
                ("c", "TA?A"),
                ])
        data = parsing.Loci.from_fastas([path], convert_to_binary = True)
        self.assertEqual(data.number_of_triallelic_sites_found, 0)
        self.assertEqual(data.number_of_sites, 4)
        self.assertEqual(self.get_phylip(data),
                "3 4\n"
                "a    ?0?-\n"
                "b    00?0\n"
                "c    20?2\n")

    def test_lower_case(self):
        path = self.write_fasta([
                ("a", "ac"),
                ("b", "gc"),
                ])
        data = parsing.Loci.from_fastas([path])
        self.assertEqual(self.get_phylip(data),
                "2 2\n"
                "a    AC\n"
                "b    GC\n")
        data = parsing.Loci.from_fastas([path], convert_to_binary = True)
        self.assertEqual(self.get_phylip(data),
                "2 2\n"
                "a    00\n"
                "b    20\n")

    def test_nexus_binary_preamble(self):
        path = self.write_fasta([
                ("a", "AC"),
                ("b", "GC"),
                ])
        data = parsing.Loci.from_fastas([path], convert_to_binary = True)
        s = StringIO()
        data.write_nexus(s)
        self.assertEqual(s.getvalue(),
                "#NEXUS\n"
                "\n"
                "BEGIN TAXA;\n"
                "    DIMENSIONS NTAX=2;\n"
                "    TAXLABELS\n"
                "        a\n"
                "        b\n"
                "    ;\n"
                "END;\n"
                "\n"
                "BEGIN CHARACTERS;\n"
                "    DIMENSIONS NCHAR=2;\n"
                "    FORMAT DATATYPE=STANDARD SYMBOLS=\"012\" MISSING=? GAP=- INTERLEAVE=YES;\n"
                "    MATRIX\n"
                "        a    00\n"
                "        b    20\n"
                "    ;\n"
                "END;\n")


class LociBadSymbolTestCase(LociTestBase):

    def test_n_not_missing_raises_every_time(self):
        path1 = self.write_fasta([("a", "AN"), ("b", "AC")])
        path2 = self.write_fasta([("a", "AN"), ("b", "AC")])
        for path in (path1, path2):
            with self.assertRaisesRegex(Exception, "more than two states"):
                parsing.Loci.from_fastas([path], treat_n_as_missing = False)

    def test_n_missing_then_not_missing(self):
        path = self.write_fasta([("a", "AN"), ("b", "AC")])
        data = parsing.Loci.from_fastas([path], treat_n_as_missing = True)
        self.assertEqual(self.get_phylip(data),
                "2 2\n"
                "a    A?\n"
                "b    AC\n")
        del data
        with self.assertRaisesRegex(Exception, "more than two states"):
            parsing.Loci.from_fastas([path], treat_n_as_missing = False)

    def test_other_three_state_symbols_raise(self):
        for symbol in ("V", "H", "D", "B"):
            path = self.write_fasta([("a", "A" + symbol), ("b", "AC")])
            with self.assertRaisesRegex(Exception, "more than two states"):
                parsing.Loci.from_fastas([path])

    def test_unknown_symbol_raises_every_time(self):
        path1 = self.write_fasta([("a", "AX"), ("b", "AC")])
        path2 = self.write_fasta([("a", "AX"), ("b", "AC")])
        for path in (path1, path2):
            with self.assertRaises(KeyError):
                parsing.Loci.from_fastas([path])

    def test_good_then_bad_column(self):
        # The same symbol set {A, C} parses fine, then a column adding N
        # must still raise.
        good = self.write_fasta([("a", "A"), ("b", "C")])
        bad = self.write_fasta([("a", "A"), ("b", "C"), ("c", "N")])
        data = parsing.Loci.from_fastas([good])
        self.assertEqual(data.number_of_sites, 1)
        del data
        with self.assertRaisesRegex(Exception, "more than two states"):
            parsing.Loci.from_fastas([bad])


class LociPyradMissingColumnTestCase(LociTestBase):

    def test_missing_columns_dropped(self):
        # Column 1: A A T -> kept
        # Column 2: ? ? ? -> dropped
        # Column 3: - - - -> dropped
        # Column 4: ? - ? -> dropped
        # Column 5: C C - -> kept
        # Column 6: G ? G -> kept
        # Column 7: ? - A -> kept (one real base)
        path = self.write_pyrad([
                [(">a", "A?-?CG?"), (">b", "A?--C?-"), (">c", "T?-?-GA")],
                ])
        data = parsing.Loci.from_pyrad(path)
        self.assertEqual(data.number_of_loci, 1)
        self.assertEqual(data.number_of_sites, 4)
        self.assertEqual(data.number_of_triallelic_sites_found, 0)
        self.assertEqual(self.get_phylip(data),
                "3 4\n"
                ">a    ACG?\n"
                ">b    AC?-\n"
                ">c    T-GA\n")

    def test_n_as_missing_columns_dropped(self):
        # treat_n_as_missing defaults to True, so N/n become ? first.
        # Column 1: A C A -> kept
        # Column 2: N ? ? -> ? ? ? -> dropped
        # Column 3: n N n -> ? ? ? -> dropped
        # Column 4: ? - ? -> dropped
        # Column 5: C n G -> C ? G -> kept
        # Column 6: N A A -> ? A A -> kept
        path = self.write_pyrad([
                [(">a", "ANn?CN"), (">b", "C?N-nA"), (">c", "A?n?GA")],
                ])
        data = parsing.Loci.from_pyrad(path)
        self.assertEqual(data.number_of_sites, 3)
        self.assertEqual(data.number_of_triallelic_sites_found, 0)
        self.assertEqual(self.get_phylip(data),
                "3 3\n"
                ">a    AC?\n"
                ">b    C?A\n"
                ">c    AGA\n")

    def test_lower_case_n(self):
        # Column 1: a g -> kept (written upper case)
        # Column 2: n n -> ? ? -> dropped
        # Column 3: c n -> c ? -> kept
        path = self.write_pyrad([
                [(">a", "anc"), (">b", "gnn")],
                ])
        data = parsing.Loci.from_pyrad(path)
        self.assertEqual(data.number_of_sites, 2)
        self.assertEqual(self.get_phylip(data),
                "2 2\n"
                ">a    AC\n"
                ">b    G?\n")

    def test_n_not_missing_raises(self):
        # N expands to four states.
        path = self.write_pyrad([
                [(">a", "AN"), (">b", "AC")],
                ])
        with self.assertRaisesRegex(Exception, "more than two states"):
            parsing.Loci.from_pyrad(path, treat_n_as_missing = False)

    def get_triallelic_path(self):
        # Column 1: A G T -> triallelic
        # Column 2: ? - ? -> dropped
        # Column 3: C T ? -> kept
        # Column 4: G G G -> kept
        return self.write_pyrad([
                [(">a", "A?CG"), (">b", "G-TG"), (">c", "T??G")],
                ])

    def test_missing_and_triallelic_default(self):
        data = parsing.Loci.from_pyrad(self.get_triallelic_path())
        self.assertEqual(data.number_of_triallelic_sites_found, 1)
        self.assertEqual(data.number_of_triallelic_sites_removed, 0)
        self.assertEqual(data.number_of_sites, 3)
        self.assertEqual(self.get_phylip(data),
                "3 3\n"
                ">a    ACG\n"
                ">b    GTG\n"
                ">c    T?G\n")

    def test_missing_and_remove_triallelic(self):
        data = parsing.Loci.from_pyrad(self.get_triallelic_path(),
                remove_triallelic_sites = True)
        self.assertEqual(data.number_of_triallelic_sites_found, 1)
        self.assertEqual(data.number_of_triallelic_sites_removed, 1)
        self.assertEqual(data.number_of_sites, 2)
        self.assertEqual(self.get_phylip(data),
                "3 2\n"
                ">a    CG\n"
                ">b    TG\n"
                ">c    ?G\n")

    def test_missing_and_binary(self):
        # Column 1: state0 A, state1 G; T recoded to G -> 0 2 2
        # Column 3: C T ? -> 0 2 ?
        # Column 4: G G G -> 0 0 0
        data = parsing.Loci.from_pyrad(self.get_triallelic_path(),
                convert_to_binary = True)
        self.assertEqual(data.number_of_triallelic_sites_found, 1)
        self.assertEqual(data.number_of_triallelic_sites_removed, 0)
        self.assertEqual(data.number_of_sites, 3)
        self.assertEqual(self.get_phylip(data),
                "3 3\n"
                ">a    000\n"
                ">b    220\n"
                ">c    2?0\n")

    def test_missing_and_remove_triallelic_and_binary(self):
        data = parsing.Loci.from_pyrad(self.get_triallelic_path(),
                remove_triallelic_sites = True,
                convert_to_binary = True)
        self.assertEqual(data.number_of_triallelic_sites_found, 1)
        self.assertEqual(data.number_of_triallelic_sites_removed, 1)
        self.assertEqual(data.number_of_sites, 2)
        self.assertEqual(self.get_phylip(data),
                "3 2\n"
                ">a    00\n"
                ">b    20\n"
                ">c    ?0\n")


class StubRng(object):
    """
    Stand-in for random.Random whose `sample` returns fixed indices and whose
    `randint` returns the same preset values, one per call, in order.
    """
    def __init__(self, indices):
        self.indices = list(indices)
        self.calls = []
        self.randint_calls = []
        self._next_randint = 0

    def sample(self, population, k):
        self.calls.append((list(population), k))
        assert k == len(self.indices)
        return list(self.indices)

    def randint(self, a, b):
        self.randint_calls.append((a, b))
        v = self.indices[self._next_randint]
        self._next_randint += 1
        return v


class LociSamplingTestCase(LociTestBase):

    def get_data(self):
        # Four loci of lengths 1, 2, 3, 5; 'c' is only in locus index 1.
        paths = [
                self.write_fasta([("a", "A"), ("b", "C")]),
                self.write_fasta([("a", "AC"), ("b", "AG"), ("c", "TT")]),
                self.write_fasta([("a", "ACG"), ("b", "ACT")]),
                self.write_fasta([("a", "ACGTA"), ("b", "TGCAA")]),
                ]
        return parsing.Loci.from_fastas(paths)

    def test_unsampled(self):
        data = self.get_data()
        self.assertEqual(data.number_of_loci, 4)
        self.assertEqual(data.number_of_sites, 11)
        self.assertEqual(data.number_of_taxa, 3)

    def test_sample_without_replacement(self):
        data = self.get_data()
        rng = StubRng([3, 0])
        data.sample_loci(rng, 2, with_replacement = False)
        self.assertEqual(rng.calls, [([0, 1, 2, 3], 2)])
        self.assertEqual(data.number_of_loci, 2)
        self.assertEqual(data.number_of_sites, 6)
        self.assertEqual(self.get_phylip(data),
                "3 6\n"
                "a    A\n"
                "b    C\n"
                "c    ?\n"
                "\n"
                "ACGTA\n"
                "TGCAA\n"
                "?????\n")

        s = StringIO()
        data.write_nexus_charset_block(s)
        self.assertEqual(s.getvalue(),
                "BEGIN SETS;\n"
                "    CHARSET locus1=1-1;\n"
                "    CHARSET locus2=2-6;\n"
                "END;\n")

        s = StringIO()
        data.write_nexus_charpartition(s)
        self.assertEqual(s.getvalue(),
                "BEGIN SETS;\n"
                "    CHARPARTITION loci =\n"
                "        1: 1-1,\n"
                "        2: 2-6;\n"
                "END;\n")

        s = StringIO()
        data.write_nexus(s, include_charset_block = True)
        self.assertEqual(s.getvalue(),
                "#NEXUS\n"
                "\n"
                "BEGIN TAXA;\n"
                "    DIMENSIONS NTAX=3;\n"
                "    TAXLABELS\n"
                "        a\n"
                "        b\n"
                "        c\n"
                "    ;\n"
                "END;\n"
                "\n"
                "BEGIN CHARACTERS;\n"
                "    DIMENSIONS NCHAR=6;\n"
                "    FORMAT DATATYPE=DNA MISSING=? GAP=- INTERLEAVE=YES;\n"
                "    MATRIX\n"
                "        a    A\n"
                "        b    C\n"
                "        c    ?\n"
                "\n"
                "        a    ACGTA\n"
                "        b    TGCAA\n"
                "        c    ?????\n"
                "    ;\n"
                "END;\n"
                "\n"
                "BEGIN SETS;\n"
                "    CHARSET locus1=1-1;\n"
                "    CHARSET locus2=2-6;\n"
                "END;\n")

    def test_write_fasta_files_sampled(self):
        data = self.get_data()
        data.sample_loci(StubRng([3, 0]), 2, with_replacement = False)
        out_dir = self.get_test_subdir(prefix = "temp-fasta-dir")
        table = StringIO()
        data.write_fasta_files(out_dir, sample_table_stream = table)
        for f in os.listdir(out_dir):
            self.register_file(os.path.join(out_dir, f))
        self.assertEqual(sorted(os.listdir(out_dir)),
                ["pair-0-locus-0.fasta", "pair-0-locus-1.fasta"])
        with open(os.path.join(out_dir, "pair-0-locus-0.fasta")) as f:
            locus0 = f.read()
        with open(os.path.join(out_dir, "pair-0-locus-1.fasta")) as f:
            locus1 = f.read()
        # Population names are the labels themselves (no delimiter), so
        # populations sort as a, b, c.
        self.assertEqual(locus0, ">a\nA\n>b\nC\n")
        self.assertEqual(locus1, ">a\nACGTA\n>b\nTGCAA\n")

    def test_clear_loci_samples(self):
        data = self.get_data()
        data.sample_loci(StubRng([3, 0]), 2, with_replacement = False)
        data.clear_loci_samples()
        self.assertEqual(data.number_of_loci, 4)
        self.assertEqual(data.number_of_sites, 11)

    def test_empty_sample_means_all_loci(self):
        # An empty list of sample indices is treated as "no sampling":
        # every locus is used.
        data = self.get_data()
        data.sample_loci(StubRng([]), 0, with_replacement = False)
        self.assertEqual(data.number_of_loci, 4)
        self.assertEqual(data.number_of_sites, 11)
        self.assertEqual(self.get_phylip(data),
                "3 11\n"
                "a    A\n"
                "b    C\n"
                "c    ?\n"
                "\n"
                "AC\n"
                "AG\n"
                "TT\n"
                "\n"
                "ACG\n"
                "ACT\n"
                "???\n"
                "\n"
                "ACGTA\n"
                "TGCAA\n"
                "?????\n")
        s = StringIO()
        data.write_nexus_charset_block(s)
        self.assertEqual(s.getvalue(),
                "BEGIN SETS;\n"
                "    CHARSET locus1=1-1;\n"
                "    CHARSET locus2=2-3;\n"
                "    CHARSET locus3=4-6;\n"
                "    CHARSET locus4=7-11;\n"
                "END;\n")

    def test_clone_of_unsampled_loci(self):
        # Bug B1: clone() currently raises NameError.
        data = self.get_data()
        data.sample_loci(StubRng([3, 0]), 2, with_replacement = False)
        rest = data.get_clone_of_unsampled_loci()
        self.assertEqual(rest.number_of_loci, 2)
        self.assertEqual(rest.number_of_sites, 5)
        self.assertEqual(self.get_phylip(rest),
                "3 5\n"
                "a    AC\n"
                "b    AG\n"
                "c    TT\n"
                "\n"
                "ACG\n"
                "ACT\n"
                "???\n")
        s = StringIO()
        rest.write_nexus_charset_block(s)
        self.assertEqual(s.getvalue(),
                "BEGIN SETS;\n"
                "    CHARSET locus1=1-2;\n"
                "    CHARSET locus2=3-5;\n"
                "END;\n")
        # Original is unaffected
        self.assertEqual(data.number_of_loci, 2)
        self.assertEqual(data.number_of_sites, 6)


class LociSamplingWithReplacementTestCase(LociTestBase):
    """
    Sampling with replacement is a bootstrap: every drawn index is one locus
    in every count and output, in sorted index order.
    """

    def get_data(self):
        # Same 4-locus fixture: lengths 1, 2, 3, 5; 'c' only in locus 1.
        return LociSamplingTestCase.get_data(self)

    def register_dir_contents(self, directory):
        for path, dirs, files in os.walk(directory):
            for d in dirs:
                self.register_dir(os.path.join(path, d))
            for f in files:
                self.register_file(os.path.join(path, f))

    def read(self, path):
        with open(path) as f:
            return f.read()

    def sample_0_2_2(self, data):
        # Draws 2, 0, 2 -> sorted indices [0, 2, 2]
        rng = StubRng([2, 0, 2])
        data.sample_loci(rng, 3, with_replacement = True)
        self.assertEqual(rng.randint_calls, [(0, 3), (0, 3), (0, 3)])
        self.assertEqual(rng.calls, [])
        return rng

    def test_counts_and_alignment(self):
        data = self.get_data()
        self.sample_0_2_2(data)
        self.assertEqual(data.number_of_loci, 3)
        # 1 + 3 + 3
        self.assertEqual(data.number_of_sites, 7)
        self.assertEqual(self.get_phylip(data),
                "3 7\n"
                "a    A\n"
                "b    C\n"
                "c    ?\n"
                "\n"
                "ACG\n"
                "ACT\n"
                "???\n"
                "\n"
                "ACG\n"
                "ACT\n"
                "???\n")

        s = StringIO()
        data.write_nexus_charset_block(s)
        self.assertEqual(s.getvalue(),
                "BEGIN SETS;\n"
                "    CHARSET locus1=1-1;\n"
                "    CHARSET locus2=2-4;\n"
                "    CHARSET locus3=5-7;\n"
                "END;\n")

        s = StringIO()
        data.write_nexus_charpartition(s)
        self.assertEqual(s.getvalue(),
                "BEGIN SETS;\n"
                "    CHARPARTITION loci =\n"
                "        1: 1-1,\n"
                "        2: 2-4,\n"
                "        3: 5-7;\n"
                "END;\n")

        s = StringIO()
        data.write_nexus(s, include_charset_block = True)
        self.assertEqual(s.getvalue(),
                "#NEXUS\n"
                "\n"
                "BEGIN TAXA;\n"
                "    DIMENSIONS NTAX=3;\n"
                "    TAXLABELS\n"
                "        a\n"
                "        b\n"
                "        c\n"
                "    ;\n"
                "END;\n"
                "\n"
                "BEGIN CHARACTERS;\n"
                "    DIMENSIONS NCHAR=7;\n"
                "    FORMAT DATATYPE=DNA MISSING=? GAP=- INTERLEAVE=YES;\n"
                "    MATRIX\n"
                "        a    A\n"
                "        b    C\n"
                "        c    ?\n"
                "\n"
                "        a    ACG\n"
                "        b    ACT\n"
                "        c    ???\n"
                "\n"
                "        a    ACG\n"
                "        b    ACT\n"
                "        c    ???\n"
                "    ;\n"
                "END;\n"
                "\n"
                "BEGIN SETS;\n"
                "    CHARSET locus1=1-1;\n"
                "    CHARSET locus2=2-4;\n"
                "    CHARSET locus3=5-7;\n"
                "END;\n")

    def test_write_fasta_files(self):
        data = self.get_data()
        self.sample_0_2_2(data)
        out_dir = self.get_test_subdir(prefix = "temp-fasta-dir")
        table = StringIO()
        try:
            data.write_fasta_files(out_dir,
                    write_sample_table = True,
                    sample_table_stream = table,
                    sample_table_directory = out_dir)
        finally:
            self.register_dir_contents(out_dir)
        self.assertEqual(sorted(os.listdir(out_dir)),
                ["pair-0-locus-0.fasta",
                 "pair-0-locus-1.fasta",
                 "pair-0-locus-2.fasta"])
        # Populations are the labels themselves (no delimiter): a, b, c.
        self.assertEqual(
                self.read(os.path.join(out_dir, "pair-0-locus-0.fasta")),
                ">a\nA\n>b\nC\n")
        self.assertEqual(
                self.read(os.path.join(out_dir, "pair-0-locus-1.fasta")),
                ">a\nACG\n>b\nACT\n")
        self.assertEqual(
                self.read(os.path.join(out_dir, "pair-0-locus-2.fasta")),
                ">a\nACG\n>b\nACT\n")
        # Columns: pair, locus, 1.0, 1.0, sample sizes for a b c, 1.0,
        # length, 0.25 x 3, path.
        self.assertEqual(table.getvalue(),
                "pair-0\tlocus-0\t1.0\t1.0\t1\t1\t0\t1.0\t1\t0.25\t0.25\t0.25\tpair-0-locus-0.fasta\n"
                "pair-0\tlocus-1\t1.0\t1.0\t1\t1\t0\t1.0\t3\t0.25\t0.25\t0.25\tpair-0-locus-1.fasta\n"
                "pair-0\tlocus-2\t1.0\t1.0\t1\t1\t0\t1.0\t3\t0.25\t0.25\t0.25\tpair-0-locus-2.fasta\n")

    def write_named_fasta(self, directory, name, labeled_seqs):
        path = os.path.join(directory, name)
        with open(path, "w") as out:
            for label, seq in labeled_seqs:
                out.write(">{0}\n{1}\n".format(label, seq))
        self.register_file(path)
        return path

    def test_write_union_fasta_files_fasta_input(self):
        in_dir = self.get_test_subdir(prefix = "temp-in-dir")
        paths = [
                self.write_named_fasta(in_dir, "alpha.fasta",
                        [("a", "AC"), ("b", "GT")]),
                self.write_named_fasta(in_dir, "beta.fasta",
                        [("a", "TTT"), ("c", "GGG")]),
                ]
        data = parsing.Loci.from_fastas(paths)
        # Draws 0, 1, 0, 0 -> sorted indices [0, 0, 0, 1]
        rng = StubRng([0, 1, 0, 0])
        data.sample_loci(rng, 4, with_replacement = True)
        self.assertEqual(rng.randint_calls, [(0, 1)] * 4)
        self.assertEqual(data.number_of_loci, 4)
        out_dir = self.get_test_subdir(prefix = "temp-out-dir")
        try:
            data.write_union_fasta_files(out_dir)
        finally:
            self.register_dir_contents(out_dir)
        self.assertEqual(sorted(os.listdir(out_dir)),
                ["alpha-copy2.fasta",
                 "alpha-copy3.fasta",
                 "alpha.fasta",
                 "beta.fasta"])
        alpha = ">a\nAC\n>b\nGT\n>c\n??\n"
        beta = ">a\nTTT\n>b\n???\n>c\nGGG\n"
        self.assertEqual(self.read(os.path.join(out_dir, "alpha.fasta")),
                alpha)
        self.assertEqual(
                self.read(os.path.join(out_dir, "alpha-copy2.fasta")),
                alpha)
        self.assertEqual(
                self.read(os.path.join(out_dir, "alpha-copy3.fasta")),
                alpha)
        self.assertEqual(self.read(os.path.join(out_dir, "beta.fasta")),
                beta)

    def test_write_union_fasta_files_fasta_input_no_extension(self):
        # Temp test files have no extension, so the copy suffix goes at the
        # end of the name.
        path0 = self.write_fasta([("a", "AC"), ("b", "GT")])
        path1 = self.write_fasta([("a", "TTT"), ("c", "GGG")])
        name0 = os.path.basename(path0)
        name1 = os.path.basename(path1)
        self.assertNotIn(".", name0)
        self.assertNotIn(".", name1)
        data = parsing.Loci.from_fastas([path0, path1])
        # Draws 1, 0, 1 -> sorted indices [0, 1, 1]
        rng = StubRng([1, 0, 1])
        data.sample_loci(rng, 3, with_replacement = True)
        self.assertEqual(rng.randint_calls, [(0, 1)] * 3)
        out_dir = self.get_test_subdir(prefix = "temp-out-dir")
        try:
            data.write_union_fasta_files(out_dir)
        finally:
            self.register_dir_contents(out_dir)
        self.assertEqual(sorted(os.listdir(out_dir)),
                sorted([name0, name1, name1 + "-copy2"]))
        locus0 = ">a\nAC\n>b\nGT\n>c\n??\n"
        locus1 = ">a\nTTT\n>b\n???\n>c\nGGG\n"
        self.assertEqual(self.read(os.path.join(out_dir, name0)), locus0)
        self.assertEqual(self.read(os.path.join(out_dir, name1)), locus1)
        self.assertEqual(
                self.read(os.path.join(out_dir, name1 + "-copy2")),
                locus1)

    def test_write_union_fasta_files_pyrad_input(self):
        # One input file holds both loci, so output files are numbered by
        # position: locus-0, locus-1, ...
        path = self.write_pyrad([
                [("a", "AC"), ("b", "GT")],
                [("a", "TTT"), ("c", "GGG")],
                ])
        data = parsing.Loci.from_pyrad(path)
        # Draws 1, 0, 1 -> sorted indices [0, 1, 1]
        rng = StubRng([1, 0, 1])
        data.sample_loci(rng, 3, with_replacement = True)
        self.assertEqual(rng.randint_calls, [(0, 1)] * 3)
        out_dir = self.get_test_subdir(prefix = "temp-out-dir")
        try:
            data.write_union_fasta_files(out_dir)
        finally:
            self.register_dir_contents(out_dir)
        self.assertEqual(sorted(os.listdir(out_dir)),
                ["locus-0.fasta", "locus-1.fasta", "locus-2.fasta"])
        locus0 = ">a\nAC\n>b\nGT\n>c\n??\n"
        locus1 = ">a\nTTT\n>b\n???\n>c\nGGG\n"
        self.assertEqual(self.read(os.path.join(out_dir, "locus-0.fasta")),
                locus0)
        self.assertEqual(self.read(os.path.join(out_dir, "locus-1.fasta")),
                locus1)
        self.assertEqual(self.read(os.path.join(out_dir, "locus-2.fasta")),
                locus1)

    def test_clone_of_unsampled_loci(self):
        # Indices [0, 2, 2] drawn; loci 1 and 3 were never drawn.
        data = self.get_data()
        self.sample_0_2_2(data)
        rest = data.get_clone_of_unsampled_loci()
        self.assertEqual(rest.number_of_loci, 2)
        # 2 + 5
        self.assertEqual(rest.number_of_sites, 7)
        self.assertEqual(self.get_phylip(rest),
                "3 7\n"
                "a    AC\n"
                "b    AG\n"
                "c    TT\n"
                "\n"
                "ACGTA\n"
                "TGCAA\n"
                "?????\n")


class LociSplitTestCase(LociTestBase):
    # Bug B1: split_loci currently raises NameError (via clone()).

    def get_paths(self):
        # Four loci of lengths 1, 2, 3, 5; 'c' is only in locus index 1.
        return [
                self.write_fasta([("a", "A"), ("b", "C")]),
                self.write_fasta([("a", "AC"), ("b", "AG"), ("c", "TT")]),
                self.write_fasta([("a", "ACG"), ("b", "ACT")]),
                self.write_fasta([("a", "ACGTA"), ("b", "TGCAA")]),
                ]

    def test_split_even(self):
        data = parsing.Loci.from_fastas(self.get_paths())
        rng = StubRng([3, 0])
        set2 = data.split_loci(rng)
        self.assertEqual(rng.calls, [([0, 1, 2, 3], 2)])
        set1 = data
        self.assertEqual(set1.number_of_loci, 2)
        self.assertEqual(set2.number_of_loci, 2)
        self.assertEqual(set1.number_of_sites, 6)
        self.assertEqual(set2.number_of_sites, 5)
        # Label buffer: 1 (label) + 4 (prefix) + 4 (suffix) + 4 = 13
        self.assertEqual(self.get_phylip(set1),
                "3 6\n"
                "set1aset1    A\n"
                "set1bset1    C\n"
                "set1cset1    ?\n"
                "\n"
                "ACGTA\n"
                "TGCAA\n"
                "?????\n")
        self.assertEqual(self.get_phylip(set2),
                "3 5\n"
                "set2aset2    AC\n"
                "set2bset2    AG\n"
                "set2cset2    TT\n"
                "\n"
                "ACG\n"
                "ACT\n"
                "???\n")

    def test_split_odd(self):
        data = parsing.Loci.from_fastas(self.get_paths()[:3])
        rng = StubRng([2, 0])
        set2 = data.split_loci(rng, auto_annotate_labels = False)
        self.assertEqual(rng.calls, [([0, 1, 2], 2)])
        self.assertEqual(data.number_of_loci, 2)
        self.assertEqual(set2.number_of_loci, 1)
        self.assertEqual(data.number_of_sites, 4)
        self.assertEqual(set2.number_of_sites, 2)
        self.assertEqual(self.get_phylip(data),
                "3 4\n"
                "a    A\n"
                "b    C\n"
                "c    ?\n"
                "\n"
                "ACG\n"
                "ACT\n"
                "???\n")
        self.assertEqual(self.get_phylip(set2),
                "3 2\n"
                "a    AC\n"
                "b    AG\n"
                "c    TT\n")


class LociTempFileLifetimeTestCase(LociTestBase):

    def get_data(self):
        path = self.write_fasta([("a", "ACGT"), ("b", "ACGA")])
        return parsing.Loci.from_fastas([path])

    expected_phylip = (
            "2 4\n"
            "a    ACGT\n"
            "b    ACGA\n")

    def test_single_object_removes_dir(self):
        d = self.get_data()
        base_dir = d._tempfs.base_dir
        self.assertTrue(os.path.isdir(base_dir))
        del d
        gc.collect()
        self.assertFalse(os.path.exists(base_dir))

    def test_delete_original_clone_still_works(self):
        # Bug B2 (also blocked by B1 until clone() is fixed).
        d = self.get_data()
        base_dir = d._tempfs.base_dir
        c = d.clone()
        del d
        gc.collect()
        self.assertTrue(os.path.isdir(base_dir))
        self.assertEqual(self.get_phylip(c), self.expected_phylip)
        del c
        gc.collect()
        self.assertFalse(os.path.exists(base_dir))

    def test_delete_clone_original_still_works(self):
        # Bug B2 (also blocked by B1 until clone() is fixed).
        d = self.get_data()
        base_dir = d._tempfs.base_dir
        c = d.clone()
        del c
        gc.collect()
        self.assertTrue(os.path.isdir(base_dir))
        self.assertEqual(self.get_phylip(d), self.expected_phylip)
        del d
        gc.collect()
        self.assertFalse(os.path.exists(base_dir))


class LociSkipAllMissingPyradTestCase(LociTestBase):
    """
    Case 1: a pyRAD locus whose columns are all missing data is skipped.
    """

    def get_path(self):
        # Locus 1: 4 sites, all kept (column 4 is T/A).
        # Locus 2: N becomes ? first, then every column is ?/- only:
        #   column 1: ? N -> ? ?
        #   column 2: - ? 
        #   column 3: N - -> ? -
        #   so all 3 columns are dropped and the locus has no sites.
        # Locus 3: 2 sites, both kept.
        return self.write_pyrad([
                [(">a", "ACGT"), (">b", "ACGA")],
                [(">a", "?-N"), (">b", "N?-")],
                [(">a", "GG"), (">b", "GC")],
                ])

    def test_counts(self):
        data = parsing.Loci.from_pyrad(self.get_path())
        self.assertEqual(data.number_of_loci, 2)
        self.assertEqual(data.number_of_loci_skipped, 1)
        self.assertEqual(data.number_of_sites, 6)
        self.assertEqual(data.number_of_taxa, 2)
        self.assertEqual(data.labels, [">a", ">b"])
        self.assertEqual(data.number_of_triallelic_sites_found, 0)
        self.assertEqual(data.number_of_triallelic_sites_removed, 0)

    def test_clone_keeps_skipped_count(self):
        data = parsing.Loci.from_pyrad(self.get_path())
        c = data.clone()
        self.assertEqual(c.number_of_loci_skipped, 1)
        self.assertEqual(c.number_of_loci, 2)

    def test_phylip(self):
        data = parsing.Loci.from_pyrad(self.get_path())
        self.assertEqual(self.get_phylip(data),
                "2 6\n"
                ">a    ACGT\n"
                ">b    ACGA\n"
                "\n"
                "GG\n"
                "GC\n")

    def test_nexus(self):
        data = parsing.Loci.from_pyrad(self.get_path())
        s = StringIO()
        data.write_nexus(s,
                include_charset_block = True,
                include_charpartition = True)
        self.assertEqual(s.getvalue(),
                "#NEXUS\n"
                "\n"
                "BEGIN TAXA;\n"
                "    DIMENSIONS NTAX=2;\n"
                "    TAXLABELS\n"
                "        >a\n"
                "        >b\n"
                "    ;\n"
                "END;\n"
                "\n"
                "BEGIN CHARACTERS;\n"
                "    DIMENSIONS NCHAR=6;\n"
                "    FORMAT DATATYPE=DNA MISSING=? GAP=- INTERLEAVE=YES;\n"
                "    MATRIX\n"
                "        >a    ACGT\n"
                "        >b    ACGA\n"
                "\n"
                "        >a    GG\n"
                "        >b    GC\n"
                "    ;\n"
                "END;\n"
                "\n"
                "BEGIN SETS;\n"
                "    CHARSET locus1=1-4;\n"
                "    CHARSET locus2=5-6;\n"
                "END;\n"
                "\n"
                "BEGIN SETS;\n"
                "    CHARPARTITION loci =\n"
                "        1: 1-4,\n"
                "        2: 5-6;\n"
                "END;\n")


class LociSkipAllTriallelicTestCase(LociTestBase):
    """
    Case 2: a locus whose sites are all triallelic is skipped when
    triallelic sites are removed, and kept otherwise.
    """

    def get_path(self):
        # Locus 1: A/A and C/T -> 2 sites, none triallelic.
        # Locus 2: column 1 A, Y -> A, C, T (triallelic)
        #          column 2 R, C -> A, G, C (triallelic)
        # Locus 3: G/T -> 1 site.
        return self.write_pyrad([
                [(">a", "AC"), (">b", "AT")],
                [(">a", "AR"), (">b", "YC")],
                [(">a", "G"), (">b", "T")],
                ])

    def test_remove_triallelic_skips(self):
        data = parsing.Loci.from_pyrad(self.get_path(),
                remove_triallelic_sites = True)
        self.assertEqual(data.number_of_loci, 2)
        self.assertEqual(data.number_of_loci_skipped, 1)
        self.assertEqual(data.number_of_sites, 3)
        self.assertEqual(data.number_of_triallelic_sites_found, 2)
        self.assertEqual(data.number_of_triallelic_sites_removed, 2)
        self.assertEqual(data.labels, [">a", ">b"])
        self.assertEqual(self.get_phylip(data),
                "2 3\n"
                ">a    AC\n"
                ">b    AT\n"
                "\n"
                "G\n"
                "T\n")
        s = StringIO()
        data.write_nexus_charset_block(s)
        self.assertEqual(s.getvalue(),
                "BEGIN SETS;\n"
                "    CHARSET locus1=1-2;\n"
                "    CHARSET locus2=3-3;\n"
                "END;\n")

    def test_remove_triallelic_and_binary_skips(self):
        # Locus 1 column 2: state0 C, T -> 0 2. Locus 3: state0 G -> 0 2.
        data = parsing.Loci.from_pyrad(self.get_path(),
                remove_triallelic_sites = True,
                convert_to_binary = True)
        self.assertEqual(data.number_of_loci, 2)
        self.assertEqual(data.number_of_loci_skipped, 1)
        self.assertEqual(data.number_of_triallelic_sites_found, 2)
        self.assertEqual(data.number_of_triallelic_sites_removed, 2)
        self.assertEqual(self.get_phylip(data),
                "2 3\n"
                ">a    00\n"
                ">b    02\n"
                "\n"
                "0\n"
                "2\n")

    def test_keep_triallelic_keeps_locus(self):
        # Passes before the change.
        data = parsing.Loci.from_pyrad(self.get_path())
        self.assertEqual(data.number_of_loci, 3)
        self.assertEqual(data.number_of_sites, 5)
        self.assertEqual(data.number_of_triallelic_sites_found, 2)
        self.assertEqual(data.number_of_triallelic_sites_removed, 0)
        self.assertEqual(self.get_phylip(data),
                "2 5\n"
                ">a    AC\n"
                ">b    AT\n"
                "\n"
                "AR\n"
                "YC\n"
                "\n"
                "G\n"
                "T\n")


class LociSkipAllSequencesRemovedTestCase(LociTestBase):
    """
    Case 3: a pyRAD locus whose sequences are all removed is skipped.
    """

    def test_middle_locus(self):
        path = self.write_pyrad([
                [(">a", "AC"), (">b", "AG")],
                [(">c", "TT"), (">d", "TA")],
                [(">a", "G"), (">b", "C"), (">c", "A")],
                ])
        data = parsing.Loci.from_pyrad(path,
                sequence_ids_to_remove = [">c", ">d"])
        # >c is in loci 2 and 3; >d only in locus 2.
        self.assertEqual(data.removed_sequence_counts, {">c": 2, ">d": 1})
        self.assertEqual(data.number_of_loci, 2)
        self.assertEqual(data.number_of_loci_skipped, 1)
        self.assertEqual(data.number_of_sites, 3)
        self.assertEqual(data.labels, [">a", ">b"])
        self.assertEqual(self.get_phylip(data),
                "2 3\n"
                ">a    AC\n"
                ">b    AG\n"
                "\n"
                "G\n"
                "C\n")

    def test_last_locus(self):
        path = self.write_pyrad([
                [(">a", "AC"), (">b", "AG")],
                [(">a", "G"), (">b", "C")],
                [(">c", "TT"), (">d", "TA")],
                ])
        data = parsing.Loci.from_pyrad(path,
                sequence_ids_to_remove = [">c", ">d"])
        self.assertEqual(data.removed_sequence_counts, {">c": 1, ">d": 1})
        self.assertEqual(data.number_of_loci, 2)
        self.assertEqual(data.number_of_loci_skipped, 1)
        self.assertEqual(data.number_of_sites, 3)
        self.assertEqual(self.get_phylip(data),
                "2 3\n"
                ">a    AC\n"
                ">b    AG\n"
                "\n"
                "G\n"
                "C\n")


class LociSkippedLabelsTestCase(LociTestBase):
    """
    Case 4: a taxon found only in skipped loci is left out.
    """

    def test_taxon_only_in_all_missing_locus(self):
        # Locus 2 is all missing (N -> ?), and >z appears only there.
        path = self.write_pyrad([
                [(">a", "AC"), (">b", "AT")],
                [(">a", "??"), (">b", "--"), (">z", "NN")],
                [(">a", "G"), (">b", "C")],
                ])
        data = parsing.Loci.from_pyrad(path)
        self.assertEqual(data.number_of_loci_skipped, 1)
        self.assertEqual(data.labels, [">a", ">b"])
        self.assertEqual(data.number_of_taxa, 2)
        self.assertEqual(self.get_phylip(data),
                "2 3\n"
                ">a    AC\n"
                ">b    AT\n"
                "\n"
                "G\n"
                "C\n")
        self.assertEqual(data.get_nexus_taxa_block(),
                "BEGIN TAXA;\n"
                "    DIMENSIONS NTAX=2;\n"
                "    TAXLABELS\n"
                "        >a\n"
                "        >b\n"
                "    ;\n"
                "END;")

    def test_taxon_only_in_triallelic_locus(self):
        # Locus 2: A/C/G in both columns; >c appears only there.
        path = self.write_fasta([("a", "AC"), ("b", "AT")])
        skipped = self.write_fasta([("a", "AA"), ("b", "CC"), ("c", "GG")])
        data = parsing.Loci.from_fastas([path, skipped],
                remove_triallelic_sites = True)
        self.assertEqual(data.number_of_loci, 1)
        self.assertEqual(data.number_of_loci_skipped, 1)
        self.assertEqual(data.labels, ["a", "b"])
        self.assertEqual(data.number_of_taxa, 2)
        self.assertEqual(self.get_phylip(data),
                "2 2\n"
                "a    AC\n"
                "b    AT\n")


class LociSkippedFastaInputTestCase(LociTestBase):
    """
    Case 5: with FASTA input, a skipped locus does not shift the names of
    the files written by write_union_fasta_files.
    """

    def register_dir_contents(self, directory):
        LociSamplingWithReplacementTestCase.register_dir_contents(
                self, directory)

    def read(self, path):
        with open(path) as f:
            return f.read()

    def get_data(self):
        in_dir = self.get_test_subdir(prefix = "temp-in-dir")
        paths = []
        for name, seqs in (
                ("alpha.fasta", [("a", "AC"), ("b", "AT")]),
                # Both columns triallelic: A, Y -> A C T; R, C -> A G C
                ("beta.fasta", [("a", "AR"), ("b", "YC")]),
                ("gamma.fasta", [("a", "TTG"), ("c", "TGG")]),
                ):
            path = os.path.join(in_dir, name)
            with open(path, "w") as out:
                for label, seq in seqs:
                    out.write(">{0}\n{1}\n".format(label, seq))
            self.register_file(path)
            paths.append(path)
        return parsing.Loci.from_fastas(paths,
                remove_triallelic_sites = True)

    alpha = ">a\nAC\n>b\nAT\n>c\n??\n"
    gamma = ">a\nTTG\n>b\n???\n>c\nTGG\n"

    def test_counts_and_nexus(self):
        data = self.get_data()
        self.assertEqual(data.number_of_loci, 2)
        self.assertEqual(data.number_of_loci_skipped, 1)
        self.assertEqual(data.number_of_sites, 5)
        self.assertEqual(data.number_of_triallelic_sites_found, 2)
        self.assertEqual(data.number_of_triallelic_sites_removed, 2)
        s = StringIO()
        data.write_nexus(s, include_charset_block = True)
        self.assertEqual(s.getvalue(),
                "#NEXUS\n"
                "\n"
                "BEGIN TAXA;\n"
                "    DIMENSIONS NTAX=3;\n"
                "    TAXLABELS\n"
                "        a\n"
                "        b\n"
                "        c\n"
                "    ;\n"
                "END;\n"
                "\n"
                "BEGIN CHARACTERS;\n"
                "    DIMENSIONS NCHAR=5;\n"
                "    FORMAT DATATYPE=DNA MISSING=? GAP=- INTERLEAVE=YES;\n"
                "    MATRIX\n"
                "        a    AC\n"
                "        b    AT\n"
                "        c    ??\n"
                "\n"
                "        a    TTG\n"
                "        b    ???\n"
                "        c    TGG\n"
                "    ;\n"
                "END;\n"
                "\n"
                "BEGIN SETS;\n"
                "    CHARSET locus1=1-2;\n"
                "    CHARSET locus2=3-5;\n"
                "END;\n")

    def test_write_union_fasta_files(self):
        data = self.get_data()
        out_dir = self.get_test_subdir(prefix = "temp-out-dir")
        try:
            data.write_union_fasta_files(out_dir)
        finally:
            self.register_dir_contents(out_dir)
        self.assertEqual(sorted(os.listdir(out_dir)),
                ["alpha.fasta", "gamma.fasta"])
        self.assertEqual(self.read(os.path.join(out_dir, "alpha.fasta")),
                self.alpha)
        self.assertEqual(self.read(os.path.join(out_dir, "gamma.fasta")),
                self.gamma)

    def test_write_union_fasta_files_sampled(self):
        # Recorded loci are alpha (0) and gamma (1). Draws 1, 1 -> [1, 1].
        data = self.get_data()
        rng = StubRng([1, 1])
        data.sample_loci(rng, 2, with_replacement = True)
        self.assertEqual(rng.randint_calls, [(0, 1), (0, 1)])
        out_dir = self.get_test_subdir(prefix = "temp-out-dir")
        try:
            data.write_union_fasta_files(out_dir)
        finally:
            self.register_dir_contents(out_dir)
        self.assertEqual(sorted(os.listdir(out_dir)),
                ["gamma-copy2.fasta", "gamma.fasta"])
        self.assertEqual(self.read(os.path.join(out_dir, "gamma.fasta")),
                self.gamma)
        self.assertEqual(
                self.read(os.path.join(out_dir, "gamma-copy2.fasta")),
                self.gamma)

    def test_all_missing_fasta_locus_is_kept(self):
        # FASTA input does not drop missing columns, so an all-missing
        # FASTA locus still has sites and is not skipped.
        path0 = self.write_fasta([("a", "AC"), ("b", "AT")])
        path1 = self.write_fasta([("a", "?-"), ("b", "??")])
        data = parsing.Loci.from_fastas([path0, path1])
        self.assertEqual(data.number_of_loci, 2)
        self.assertEqual(data.number_of_loci_skipped, 0)
        self.assertEqual(data.number_of_sites, 4)
        self.assertEqual(self.get_phylip(data),
                "2 4\n"
                "a    AC\n"
                "b    AT\n"
                "\n"
                "?-\n"
                "??\n")


class LociSkippedDownstreamTestCase(LociTestBase):
    """
    Case 6: missing-data code, sampling and splitting after a skip.
    """

    def get_missing_data(self):
        # Locus 1: >a AC, >b A?, >c ?? (columns A A ? and C ? ? are kept)
        # Locus 2: all missing (N -> ?), skipped.
        # Locus 3: >a G, >b ?, >c ?
        path = self.write_pyrad([
                [(">a", "AC"), (">b", "A?"), (">c", "??")],
                [(">a", "??"), (">b", "-?"), (">c", "N-")],
                [(">a", "G"), (">b", "?"), (">c", "?")],
                ])
        return parsing.Loci.from_pyrad(path)

    def test_missing_data_proportions(self):
        data = self.get_missing_data()
        self.assertEqual(data.number_of_loci_skipped, 1)
        data.populate_missing_data_proportions_matrix()
        # Rows are loci, columns are labels >a, >b, >c.
        self.assertEqual(data._missing_data_proportions, [
                [0.0, 0.5, 1.0],
                [0.0, 1.0, 1.0],
                ])
        self.assertEqual(
                data.get_num_samples_with_data_per_locus(
                        max_missing_prop = 0.9),
                [2, 1])

    def test_remove_missing_individuals(self):
        # >c is all missing in both recorded loci, so it is removed.
        data = self.get_missing_data()
        data.remove_missing_individuals(min_missing_proportion = 1.0)
        self.assertEqual(data.labels, [">a", ">b"])
        self.assertEqual(self.get_phylip(data),
                "2 3\n"
                ">a    AC\n"
                ">b    A?\n"
                "\n"
                "G\n"
                "?\n")

    def get_sampling_data(self):
        # Recorded loci (index: sites): 0: 1, 1: 2, 2: 3. The second locus
        # of the file is all missing and skipped.
        path = self.write_pyrad([
                [(">a", "A"), (">b", "C")],
                [(">a", "?"), (">b", "-")],
                [(">a", "AC"), (">b", "AG")],
                [(">a", "ACG"), (">b", "ACT")],
                ])
        return parsing.Loci.from_pyrad(path)

    def test_sample_without_replacement(self):
        data = self.get_sampling_data()
        self.assertEqual(data.number_of_loci, 3)
        rng = StubRng([2, 0])
        data.sample_loci(rng, 2, with_replacement = False)
        self.assertEqual(rng.calls, [([0, 1, 2], 2)])
        self.assertEqual(data.number_of_loci, 2)
        self.assertEqual(data.number_of_sites, 4)
        self.assertEqual(self.get_phylip(data),
                "2 4\n"
                ">a    A\n"
                ">b    C\n"
                "\n"
                "ACG\n"
                "ACT\n")

    def test_sample_with_replacement(self):
        data = self.get_sampling_data()
        rng = StubRng([2, 2])
        data.sample_loci(rng, 2, with_replacement = True)
        self.assertEqual(rng.randint_calls, [(0, 2), (0, 2)])
        self.assertEqual(data.number_of_loci, 2)
        self.assertEqual(data.number_of_sites, 6)
        self.assertEqual(self.get_phylip(data),
                "2 6\n"
                ">a    ACG\n"
                ">b    ACT\n"
                "\n"
                "ACG\n"
                "ACT\n")

    def test_split(self):
        # ceil(3 / 2) = 2 loci sampled: indices [0, 1]; the rest is [2].
        data = self.get_sampling_data()
        rng = StubRng([1, 0])
        set2 = data.split_loci(rng, auto_annotate_labels = False)
        self.assertEqual(rng.calls, [([0, 1, 2], 2)])
        self.assertEqual(data.number_of_loci, 2)
        self.assertEqual(set2.number_of_loci, 1)
        self.assertEqual(data.number_of_sites, 3)
        self.assertEqual(set2.number_of_sites, 3)
        self.assertEqual(self.get_phylip(data),
                "2 3\n"
                ">a    A\n"
                ">b    C\n"
                "\n"
                "AC\n"
                "AG\n")
        self.assertEqual(self.get_phylip(set2),
                "2 3\n"
                ">a    ACG\n"
                ">b    ACT\n")


class LociNoSkipTestCase(LociTestBase):
    """
    Case 7: with no empty loci, nothing is skipped.
    """

    def test_pyrad(self):
        path = self.write_pyrad([
                [(">a", "AC"), (">b", "AT")],
                [(">a", "G?"), (">b", "C-")],
                ])
        # Locus 2 column 2 (? -) is dropped: 2 + 1 = 3 sites.
        data = parsing.Loci.from_pyrad(path)
        self.assertEqual(data.number_of_loci, 2)
        self.assertEqual(data.number_of_loci_skipped, 0)
        self.assertEqual(data.number_of_sites, 3)

    def test_fasta(self):
        path = self.write_fasta([("a", "AC"), ("b", "AT")])
        data = parsing.Loci.from_fastas([path])
        self.assertEqual(data.number_of_loci, 1)
        self.assertEqual(data.number_of_loci_skipped, 0)


class LociFastaFileOrderTestCase(LociTestBase):
    """
    Case 9: write_fasta_files lists each population's sequences in sorted
    label order, whatever the string-hash seed.
    """

    seqs = [
            ("pop1-d", "AAAG"),
            ("pop2-z", "AAAA"),
            ("pop1-a", "AAGA"),
            ("pop1-c", "AGAA"),
            ("pop2-y", "GGGG"),
            ("pop1-b", "GAAA"),
            ]

    expected = (
            ">pop1-a\nAAGA\n"
            ">pop1-b\nGAAA\n"
            ">pop1-c\nAGAA\n"
            ">pop1-d\nAAAG\n"
            ">pop2-y\nGGGG\n"
            ">pop2-z\nAAAA\n")

    script = (
            "import io, os, sys, tempfile\n"
            "from pycoevolity import parsing\n"
            "data = parsing.Loci.from_fastas([sys.argv[1]])\n"
            "with tempfile.TemporaryDirectory() as d:\n"
            "    data.write_fasta_files(d, sample_table_stream = io.StringIO())\n"
            "    with open(os.path.join(d, 'pair-0-locus-0.fasta')) as f:\n"
            "        sys.stdout.write(f.read())\n")

    def test_sorted_in_process(self):
        path = self.write_fasta(self.seqs)
        data = parsing.Loci.from_fastas([path])
        out_dir = self.get_test_subdir(prefix = "temp-fasta-dir")
        try:
            data.write_fasta_files(out_dir, sample_table_stream = StringIO())
        finally:
            LociSamplingWithReplacementTestCase.register_dir_contents(
                    self, out_dir)
        self.assertEqual(os.listdir(out_dir), ["pair-0-locus-0.fasta"])
        with open(os.path.join(out_dir, "pair-0-locus-0.fasta")) as f:
            self.assertEqual(f.read(), self.expected)

    def test_sorted_across_hash_seeds(self):
        # Each seed runs in a new Python process, which is slow, so only
        # two seeds are tried below the SLOW testing level.
        seeds = ("0", "1")
        if TestLevel.get_current_level() >= TestLevel.SLOW:
            seeds = ("0", "1", "2", "3", "4", "5", "6", "7")
        path = self.write_fasta(self.seqs)
        for seed in seeds:
            env = dict(os.environ)
            env["PYTHONHASHSEED"] = seed
            result = subprocess.run(
                    [sys.executable, "-c", self.script, path],
                    env = env,
                    capture_output = True,
                    text = True)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(result.stdout, self.expected,
                    "PYTHONHASHSEED={0}".format(seed))


if __name__ == '__main__':
    unittest.main()

