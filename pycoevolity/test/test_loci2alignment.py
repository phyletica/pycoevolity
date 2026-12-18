#! /usr/bin/env python

import unittest
import os
import sys
import logging
import io
from contextlib import redirect_stdout, redirect_stderr

from pycoevolity.cli import loci2alignment
from pycoevolity.test import TestLevel
from pycoevolity.test.support.pycoevolity_test_case import PycoevolityTestCase

_LOG = logging.getLogger(__name__)


class Loci2AlignmentTestCase(PycoevolityTestCase):
    def setUp(self):
        self.set_up()

    def tearDown(self):
        self.tear_down()

    def test_2_loci(self):
        loci_path = self.get_test_path(prefix = "temp-loci")
        loci_str = """CDS_4485_Cyrtodactylus_annulatus_Bohol           TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
CDS_4658_Cyrtodactylus_annulatus_Bohol           TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
CDS_4659_Cyrtodactylus_annulatus_Bohol           TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
CDS_4660_Cyrtodactylus_annulatus_Bohol           TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
RMB_8043_Cyrtodactylus_annulatus_CamiguinSur     TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTMTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
RMB_8201_Cyrtodactylus_annulatus_CamiguinSur     TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
RMB_8220_Cyrtodactylus_annulatus_CamiguinSur     TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
RMB_8232_Cyrtodactylus_annulatus_CamiguinSur     TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTMTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
//                                                                                                        *                                 |0|
CDS_4485_Cyrtodactylus_annulatus_Bohol           GTATTGCATATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAACTATTTTCAGCATGCTCTCTACCATCAACCTTCACA
CDS_4659_Cyrtodactylus_annulatus_Bohol           --------TATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAANTATTTTCAGCATGCTCTCTACCATCAACCTTCACA
CDS_4660_Cyrtodactylus_annulatus_Bohol           --------TATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTNTTTCTGCAAAACNATTTTCAGCATGCTCTCTACCATCAACCTTCACA
RMB_8043_Cyrtodactylus_annulatus_CamiguinSur     GTATTGCATATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAACTATTTTCAGCATGCTCTCTACCATCAACCTTCACA
RMB_8201_Cyrtodactylus_annulatus_CamiguinSur     GTATTGCATATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAACTATTTTCAGCATGCTCTCTACCATCAACCTTCACA
RMB_8220_Cyrtodactylus_annulatus_CamiguinSur     GTATTGCATATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAACTATTTTCAGCATGCTCTCTACCATCAACCTTCACA
RMB_8232_Cyrtodactylus_annulatus_CamiguinSur     --------TATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAACTATTTTCAGCATGCTCTCTACCATCAACCTTCACA
//                                                                                                                                                      |1|
"""
        with open(loci_path, "w") as out:
            out.write(loci_str)
        args = [
            "--prefix", "foo-",
            "--suffix=-bar",
            "--charsets",
            loci_path,
        ]
        out_stream = io.StringIO()
        with redirect_stdout(out_stream):
            loci2alignment.main_nexus(argv = args)
        out_str = out_stream.getvalue()
        
        expected_out_str = """#NEXUS

BEGIN TAXA;
    DIMENSIONS NTAX=8;
    TAXLABELS
        foo-CDS_4485_Cyrtodactylus_annulatus_Bohol-bar
        foo-CDS_4658_Cyrtodactylus_annulatus_Bohol-bar
        foo-CDS_4659_Cyrtodactylus_annulatus_Bohol-bar
        foo-CDS_4660_Cyrtodactylus_annulatus_Bohol-bar
        foo-RMB_8043_Cyrtodactylus_annulatus_CamiguinSur-bar
        foo-RMB_8201_Cyrtodactylus_annulatus_CamiguinSur-bar
        foo-RMB_8220_Cyrtodactylus_annulatus_CamiguinSur-bar
        foo-RMB_8232_Cyrtodactylus_annulatus_CamiguinSur-bar
    ;
END;

BEGIN CHARACTERS;
    DIMENSIONS NCHAR=194;
    FORMAT DATATYPE=DNA MISSING=? GAP=- INTERLEAVE=YES;
    MATRIX
        foo-CDS_4485_Cyrtodactylus_annulatus_Bohol-bar          TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
        foo-CDS_4658_Cyrtodactylus_annulatus_Bohol-bar          TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
        foo-CDS_4659_Cyrtodactylus_annulatus_Bohol-bar          TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
        foo-CDS_4660_Cyrtodactylus_annulatus_Bohol-bar          TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
        foo-RMB_8043_Cyrtodactylus_annulatus_CamiguinSur-bar    TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTMTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
        foo-RMB_8201_Cyrtodactylus_annulatus_CamiguinSur-bar    TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
        foo-RMB_8220_Cyrtodactylus_annulatus_CamiguinSur-bar    TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
        foo-RMB_8232_Cyrtodactylus_annulatus_CamiguinSur-bar    TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTMTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT

        foo-CDS_4485_Cyrtodactylus_annulatus_Bohol-bar          GTATTGCATATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAACTATTTTCAGCATGCTCTCTACCATCAACCTTCACA
        foo-CDS_4658_Cyrtodactylus_annulatus_Bohol-bar          ???????????????????????????????????????????????????????????????????????????????????????????????????????
        foo-CDS_4659_Cyrtodactylus_annulatus_Bohol-bar          --------TATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAA?TATTTTCAGCATGCTCTCTACCATCAACCTTCACA
        foo-CDS_4660_Cyrtodactylus_annulatus_Bohol-bar          --------TATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTT?TTTCTGCAAAAC?ATTTTCAGCATGCTCTCTACCATCAACCTTCACA
        foo-RMB_8043_Cyrtodactylus_annulatus_CamiguinSur-bar    GTATTGCATATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAACTATTTTCAGCATGCTCTCTACCATCAACCTTCACA
        foo-RMB_8201_Cyrtodactylus_annulatus_CamiguinSur-bar    GTATTGCATATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAACTATTTTCAGCATGCTCTCTACCATCAACCTTCACA
        foo-RMB_8220_Cyrtodactylus_annulatus_CamiguinSur-bar    GTATTGCATATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAACTATTTTCAGCATGCTCTCTACCATCAACCTTCACA
        foo-RMB_8232_Cyrtodactylus_annulatus_CamiguinSur-bar    --------TATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAACTATTTTCAGCATGCTCTCTACCATCAACCTTCACA
    ;
END;

BEGIN SETS;
    CHARSET locus1=1-91;
    CHARSET locus2=92-194;
END;
"""
        # lines = out_str.split("\n")
        # elines = expected_out_str.split("\n")
        # self.assertEqual(len(lines), len(elines))
        # for i in range(len(lines)):
        #     if not lines[i] == elines[i]:
        #         print(lines[i])
        #         print(elines[i])
        #     self.assertEqual(lines[i], elines[i])
        self.assertEqual(out_str, expected_out_str)

    def test_remove_missing_individuals_2(self):
        loci_path = self.get_test_path(prefix = "temp-loci")
        loci_str = """CDS_4485_Cyrtodactylus_annulatus_Bohol           TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
CDS_4658_Cyrtodactylus_annulatus_Bohol           TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
CDS_4659_Cyrtodactylus_annulatus_Bohol           TCTTTTGACAAAGCTGCAAAGCACAATCTT?????????ACTCACATGATGCCCATTCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
CDS_4660_Cyrtodactylus_annulatus_Bohol           TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGANNNNNNNNCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
RMB_8043_Cyrtodactylus_annulatus_CamiguinSur     TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTMTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
RMB_8201_Cyrtodactylus_annulatus_CamiguinSur     TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
RMB_8220_Cyrtodactylus_annulatus_CamiguinSur     TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
RMB_8232_Cyrtodactylus_annulatus_CamiguinSur     TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTMTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
//                                                                                                        *                                 |0|
CDS_4485_Cyrtodactylus_annulatus_Bohol           GTATTGCATATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAACTATTTTCAGCATGCTCTCTACCATCAACCTTCACA
CDS_4659_Cyrtodactylus_annulatus_Bohol           --------TATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAANTATTTTCAGCATGCTCTCTACCATCAACCTTCACA
CDS_4660_Cyrtodactylus_annulatus_Bohol           --------TATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTNTTTCTGCAAAACNATTTTCAGCATGCTCTCTACCATCAACCTTCACA
RMB_8043_Cyrtodactylus_annulatus_CamiguinSur     GTATTGCATATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAACTATTTTCAGCATGCTCTCTACCATCAACCTTCACA
RMB_8201_Cyrtodactylus_annulatus_CamiguinSur     GTATTGCATATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAACTATTTTCAGCATGCTCTCTACCATCAACCTTCACA
RMB_8220_Cyrtodactylus_annulatus_CamiguinSur     GTATTGCATATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAACTATTTTCAGCATGCTCTCTACCATCAACCTTCACA
RMB_8232_Cyrtodactylus_annulatus_CamiguinSur     --------TATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAACTATTTTCAGCATGCTCTCTACCATCAACCTTCACA
//                                                                                                                                                      |1|
"""
        with open(loci_path, "w") as out:
            out.write(loci_str)
        args = [
            "--prefix", "foo-",
            "--suffix=-bar",
            "--charsets",
            "--removal-missing-proportion=0.001",
            loci_path,
        ]
        out_stream = io.StringIO()
        with redirect_stdout(out_stream):
            loci2alignment.main_nexus(argv = args)
        out_str = out_stream.getvalue()

        expected_out_str = """#NEXUS

BEGIN TAXA;
    DIMENSIONS NTAX=6;
    TAXLABELS
        foo-CDS_4485_Cyrtodactylus_annulatus_Bohol-bar
        foo-CDS_4658_Cyrtodactylus_annulatus_Bohol-bar
        foo-RMB_8043_Cyrtodactylus_annulatus_CamiguinSur-bar
        foo-RMB_8201_Cyrtodactylus_annulatus_CamiguinSur-bar
        foo-RMB_8220_Cyrtodactylus_annulatus_CamiguinSur-bar
        foo-RMB_8232_Cyrtodactylus_annulatus_CamiguinSur-bar
    ;
END;

BEGIN CHARACTERS;
    DIMENSIONS NCHAR=194;
    FORMAT DATATYPE=DNA MISSING=? GAP=- INTERLEAVE=YES;
    MATRIX
        foo-CDS_4485_Cyrtodactylus_annulatus_Bohol-bar          TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
        foo-CDS_4658_Cyrtodactylus_annulatus_Bohol-bar          TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
        foo-RMB_8043_Cyrtodactylus_annulatus_CamiguinSur-bar    TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTMTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
        foo-RMB_8201_Cyrtodactylus_annulatus_CamiguinSur-bar    TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
        foo-RMB_8220_Cyrtodactylus_annulatus_CamiguinSur-bar    TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
        foo-RMB_8232_Cyrtodactylus_annulatus_CamiguinSur-bar    TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTMTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT

        foo-CDS_4485_Cyrtodactylus_annulatus_Bohol-bar          GTATTGCATATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAACTATTTTCAGCATGCTCTCTACCATCAACCTTCACA
        foo-CDS_4658_Cyrtodactylus_annulatus_Bohol-bar          ???????????????????????????????????????????????????????????????????????????????????????????????????????
        foo-RMB_8043_Cyrtodactylus_annulatus_CamiguinSur-bar    GTATTGCATATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAACTATTTTCAGCATGCTCTCTACCATCAACCTTCACA
        foo-RMB_8201_Cyrtodactylus_annulatus_CamiguinSur-bar    GTATTGCATATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAACTATTTTCAGCATGCTCTCTACCATCAACCTTCACA
        foo-RMB_8220_Cyrtodactylus_annulatus_CamiguinSur-bar    GTATTGCATATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAACTATTTTCAGCATGCTCTCTACCATCAACCTTCACA
        foo-RMB_8232_Cyrtodactylus_annulatus_CamiguinSur-bar    --------TATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAACTATTTTCAGCATGCTCTCTACCATCAACCTTCACA
    ;
END;

BEGIN SETS;
    CHARSET locus1=1-91;
    CHARSET locus2=92-194;
END;
"""
        print(out_str)
        self.assertEqual(out_str, expected_out_str)

    def test_remove_missing_individuals_4(self):
        loci_path = self.get_test_path(prefix = "temp-loci")
        loci_str = """CDS_4485_Cyrtodactylus_annulatus_Bohol           TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTA-------------ATGCCCATTCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
CDS_4658_Cyrtodactylus_annulatus_Bohol           TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
CDS_4659_Cyrtodactylus_annulatus_Bohol           TCTTTTGACAAAGCTGCAAAGCACAATCTT?????????ACTCACATGATGCCCATTCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
CDS_4660_Cyrtodactylus_annulatus_Bohol           TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGANNNNNNNNCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
RMB_8043_Cyrtodactylus_annulatus_CamiguinSur     TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTMTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
RMB_8201_Cyrtodactylus_annulatus_CamiguinSur     TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
RMB_8220_Cyrtodactylus_annulatus_CamiguinSur     TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
RMB_8232_Cyrtodactylus_annulatus_CamiguinSur     TCTTTTGACAAA-CTGCAAAGCACAATCTT-CGTATAAGACTCA?ATGATGCCCATTMTTTCAGTAA?ATTTGTGCCAGAAAAGT-TT?AT
//                                                                                                        *                                 |0|
CDS_4485_Cyrtodactylus_annulatus_Bohol           GTATTGCATATGCACTANAATCTAGTAAATTTCAGAGTGNAATTATCAGGACCTTCTNTCTGCAAAACTATTTTNAGCATGCTNTCTACCANCAACCNTCNCA
CDS_4659_Cyrtodactylus_annulatus_Bohol           --------TATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAANTATTTTCAGCATGCTCTCTACCATCAACCTTCACA
CDS_4660_Cyrtodactylus_annulatus_Bohol           --------TATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTNTTTCTGCAAAACNATTTTCAGCATGCTCTCTACCATCAACCTTCACA
RMB_8043_Cyrtodactylus_annulatus_CamiguinSur     GTATTGCATATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAACTATTTTCAGCATGCTCTCTACCATCAACCTTCACA
RMB_8201_Cyrtodactylus_annulatus_CamiguinSur     GTATTGCATATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAACTATTTTCAGCATGCTCTCTACCATCAACCTTCACA
RMB_8220_Cyrtodactylus_annulatus_CamiguinSur     GTATTGCATATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAACTATTTTCAGCATGCTCTCTACCATCAACCTTCACA
RMB_8232_Cyrtodactylus_annulatus_CamiguinSur     --------TATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAACTATTTTCAGCATGCTCTCTACCATCAACCTTCACA
//                                                                                                                                                      |1|
"""
        with open(loci_path, "w") as out:
            out.write(loci_str)
        args = [
            "--prefix", "foo-",
            "--suffix=-bar",
            "--charsets",
            "--removal-missing-proportion=0.001",
            loci_path,
        ]
        out_stream = io.StringIO()
        with redirect_stdout(out_stream):
            loci2alignment.main_nexus(argv = args)
        out_str = out_stream.getvalue()

        expected_out_str = """#NEXUS

BEGIN TAXA;
    DIMENSIONS NTAX=4;
    TAXLABELS
        foo-CDS_4658_Cyrtodactylus_annulatus_Bohol-bar
        foo-RMB_8043_Cyrtodactylus_annulatus_CamiguinSur-bar
        foo-RMB_8201_Cyrtodactylus_annulatus_CamiguinSur-bar
        foo-RMB_8220_Cyrtodactylus_annulatus_CamiguinSur-bar
    ;
END;

BEGIN CHARACTERS;
    DIMENSIONS NCHAR=194;
    FORMAT DATATYPE=DNA MISSING=? GAP=- INTERLEAVE=YES;
    MATRIX
        foo-CDS_4658_Cyrtodactylus_annulatus_Bohol-bar          TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
        foo-RMB_8043_Cyrtodactylus_annulatus_CamiguinSur-bar    TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTMTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
        foo-RMB_8201_Cyrtodactylus_annulatus_CamiguinSur-bar    TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
        foo-RMB_8220_Cyrtodactylus_annulatus_CamiguinSur-bar    TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT

        foo-CDS_4658_Cyrtodactylus_annulatus_Bohol-bar          ???????????????????????????????????????????????????????????????????????????????????????????????????????
        foo-RMB_8043_Cyrtodactylus_annulatus_CamiguinSur-bar    GTATTGCATATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAACTATTTTCAGCATGCTCTCTACCATCAACCTTCACA
        foo-RMB_8201_Cyrtodactylus_annulatus_CamiguinSur-bar    GTATTGCATATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAACTATTTTCAGCATGCTCTCTACCATCAACCTTCACA
        foo-RMB_8220_Cyrtodactylus_annulatus_CamiguinSur-bar    GTATTGCATATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAACTATTTTCAGCATGCTCTCTACCATCAACCTTCACA
    ;
END;

BEGIN SETS;
    CHARSET locus1=1-91;
    CHARSET locus2=92-194;
END;
"""
        print(out_str)
        self.assertEqual(out_str, expected_out_str)

    def test_2_loci_remove_sample(self):
        loci_path = self.get_test_path(prefix = "temp-loci")
        loci_str = """CDS_4485_Cyrtodactylus_annulatus_Bohol           TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
CDS_4658_Cyrtodactylus_annulatus_Bohol           TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
CDS_4659_Cyrtodactylus_annulatus_Bohol           TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
CDS_4660_Cyrtodactylus_annulatus_Bohol           TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
RMB_8043_Cyrtodactylus_annulatus_CamiguinSur     TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTMTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
RMB_8201_Cyrtodactylus_annulatus_CamiguinSur     TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
RMB_8220_Cyrtodactylus_annulatus_CamiguinSur     TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
RMB_8232_Cyrtodactylus_annulatus_CamiguinSur     TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTMTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
//                                                                                                        *                                 |0|
CDS_4485_Cyrtodactylus_annulatus_Bohol           GTATTGCATATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAACTATTTTCAGCATGCTCTCTACCATCAACCTTCACA
CDS_4659_Cyrtodactylus_annulatus_Bohol           --------TATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAANTATTTTCAGCATGCTCTCTACCATCAACCTTCACA
CDS_4660_Cyrtodactylus_annulatus_Bohol           --------TATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTNTTTCTGCAAAACNATTTTCAGCATGCTCTCTACCATCAACCTTCACA
RMB_8043_Cyrtodactylus_annulatus_CamiguinSur     GTATTGCATATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAACTATTTTCAGCATGCTCTCTACCATCAACCTTCACA
RMB_8201_Cyrtodactylus_annulatus_CamiguinSur     GTATTGCATATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAACTATTTTCAGCATGCTCTCTACCATCAACCTTCACA
RMB_8220_Cyrtodactylus_annulatus_CamiguinSur     GTATTGCATATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAACTATTTTCAGCATGCTCTCTACCATCAACCTTCACA
RMB_8232_Cyrtodactylus_annulatus_CamiguinSur     --------TATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAACTATTTTCAGCATGCTCTCTACCATCAACCTTCACA
//                                                                                                                                                      |1|
"""
        with open(loci_path, "w") as out:
            out.write(loci_str)
        args = [
            "--prefix", "foo-",
            "--suffix=-bar",
            "--charsets",
            "--sample-to-delete", "CDS_4658_Cyrtodactylus_annulatus_Bohol",
            loci_path,
        ]
        out_stream = io.StringIO()
        with redirect_stdout(out_stream):
            loci2alignment.main_nexus(argv = args)
        out_str = out_stream.getvalue()
        
        expected_out_str = """#NEXUS

BEGIN TAXA;
    DIMENSIONS NTAX=7;
    TAXLABELS
        foo-CDS_4485_Cyrtodactylus_annulatus_Bohol-bar
        foo-CDS_4659_Cyrtodactylus_annulatus_Bohol-bar
        foo-CDS_4660_Cyrtodactylus_annulatus_Bohol-bar
        foo-RMB_8043_Cyrtodactylus_annulatus_CamiguinSur-bar
        foo-RMB_8201_Cyrtodactylus_annulatus_CamiguinSur-bar
        foo-RMB_8220_Cyrtodactylus_annulatus_CamiguinSur-bar
        foo-RMB_8232_Cyrtodactylus_annulatus_CamiguinSur-bar
    ;
END;

BEGIN CHARACTERS;
    DIMENSIONS NCHAR=194;
    FORMAT DATATYPE=DNA MISSING=? GAP=- INTERLEAVE=YES;
    MATRIX
        foo-CDS_4485_Cyrtodactylus_annulatus_Bohol-bar          TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
        foo-CDS_4659_Cyrtodactylus_annulatus_Bohol-bar          TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
        foo-CDS_4660_Cyrtodactylus_annulatus_Bohol-bar          TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
        foo-RMB_8043_Cyrtodactylus_annulatus_CamiguinSur-bar    TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTMTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
        foo-RMB_8201_Cyrtodactylus_annulatus_CamiguinSur-bar    TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
        foo-RMB_8220_Cyrtodactylus_annulatus_CamiguinSur-bar    TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTCTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT
        foo-RMB_8232_Cyrtodactylus_annulatus_CamiguinSur-bar    TCTTTTGACAAAGCTGCAAAGCACAATCTTCCGTATAAGACTCACATGATGCCCATTMTTTCAGTAAGATTTGTGCCAGAAAAGTTTTCAT

        foo-CDS_4485_Cyrtodactylus_annulatus_Bohol-bar          GTATTGCATATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAACTATTTTCAGCATGCTCTCTACCATCAACCTTCACA
        foo-CDS_4659_Cyrtodactylus_annulatus_Bohol-bar          --------TATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAA?TATTTTCAGCATGCTCTCTACCATCAACCTTCACA
        foo-CDS_4660_Cyrtodactylus_annulatus_Bohol-bar          --------TATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTT?TTTCTGCAAAAC?ATTTTCAGCATGCTCTCTACCATCAACCTTCACA
        foo-RMB_8043_Cyrtodactylus_annulatus_CamiguinSur-bar    GTATTGCATATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAACTATTTTCAGCATGCTCTCTACCATCAACCTTCACA
        foo-RMB_8201_Cyrtodactylus_annulatus_CamiguinSur-bar    GTATTGCATATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAACTATTTTCAGCATGCTCTCTACCATCAACCTTCACA
        foo-RMB_8220_Cyrtodactylus_annulatus_CamiguinSur-bar    GTATTGCATATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAACTATTTTCAGCATGCTCTCTACCATCAACCTTCACA
        foo-RMB_8232_Cyrtodactylus_annulatus_CamiguinSur-bar    --------TATGCACTATAATCTAGTAAATTTCAGAGTGAAATTATCAGGACCTTCTTTCTGCAAAACTATTTTCAGCATGCTCTCTACCATCAACCTTCACA
    ;
END;

BEGIN SETS;
    CHARSET locus1=1-91;
    CHARSET locus2=92-194;
END;
"""
        # lines = out_str.split("\n")
        # elines = expected_out_str.split("\n")
        # self.assertEqual(len(lines), len(elines))
        # for i in range(len(lines)):
        #     if not lines[i] == elines[i]:
        #         print(lines[i])
        #         print(elines[i])
        #     self.assertEqual(lines[i], elines[i])
        self.assertEqual(out_str, expected_out_str)

    def test_split_phylip(self):
        # Bug B1: '--split' currently fails with NameError.
        loci_path = self.get_test_path(prefix = "temp-loci")
        loci_str = """>a    ACG
>b    ACT
//        |0|
>a    ACGTA
>b    TGCAA
//        |1|
"""
        with open(loci_path, "w") as out:
            out.write(loci_str)
        args = [
            "--split",
            "--seed", "1234",
            loci_path,
        ]
        out_stream = io.StringIO()
        with redirect_stdout(out_stream):
            loci2alignment.main_phylip(argv = args)
        out_str = out_stream.getvalue()

        # Set 2 is written first, then set 1. Each set gets one of the two
        # loci; which one depends on the RNG, so accept either assignment.
        # Label buffer: 2 (label) + 4 (prefix) + 4 (suffix) + 4 = 14
        set1_first_locus = (
            "2 5\n"
            "set2>aset2    ACGTA\n"
            "set2>bset2    TGCAA\n"
            "2 3\n"
            "set1>aset1    ACG\n"
            "set1>bset1    ACT\n"
        )
        set1_second_locus = (
            "2 3\n"
            "set2>aset2    ACG\n"
            "set2>bset2    ACT\n"
            "2 5\n"
            "set1>aset1    ACGTA\n"
            "set1>bset1    TGCAA\n"
        )
        self.assertIn(out_str, [set1_first_locus, set1_second_locus])


class Loci2AlignmentSkippedLociTestCase(PycoevolityTestCase):
    def setUp(self):
        self.set_up()

    def tearDown(self):
        self.tear_down()

    def run_phylip(self, loci_str):
        loci_path = self.get_test_path(prefix = "temp-loci")
        with open(loci_path, "w") as out:
            out.write(loci_str)
        out_stream = io.StringIO()
        err_stream = io.StringIO()
        with redirect_stdout(out_stream), redirect_stderr(err_stream):
            loci2alignment.main_phylip(argv = [loci_path])
        return out_stream.getvalue(), err_stream.getvalue()

    def test_all_missing_locus_skipped(self):
        # Locus 2 is all missing once N is treated as ?, so it is skipped.
        loci_str = (
            "a    ACGT\n"
            "b    ACGA\n"
            "//        |0|\n"
            "a    ?-N\n"
            "b    N?-\n"
            "//        |1|\n"
            "a    GG\n"
            "b    GC\n"
            "//        |2|\n"
        )
        out_str, err_str = self.run_phylip(loci_str)
        self.assertEqual(out_str,
            "2 6\n"
            "a    ACGT\n"
            "b    ACGA\n"
            "\n"
            "GG\n"
            "GC\n")
        self.assertIn("\tNumber of loci:  2\n", err_str)
        self.assertIn("\tNumber of sites: 6\n", err_str)
        self.assertIn(
            "\tNumber of loci skipped (no sites or sequences left): 1\n",
            err_str)

    def test_no_skipped_line_without_skips(self):
        # Passes before the change.
        loci_str = (
            "a    ACGT\n"
            "b    ACGA\n"
            "//        |0|\n"
            "a    GG\n"
            "b    GC\n"
            "//        |1|\n"
        )
        out_str, err_str = self.run_phylip(loci_str)
        self.assertEqual(out_str,
            "2 6\n"
            "a    ACGT\n"
            "b    ACGA\n"
            "\n"
            "GG\n"
            "GC\n")
        self.assertNotIn("skipped", err_str)


if __name__ == '__main__':
    unittest.main()

