import unittest
from unittest.mock import Mock

from caddsv.workflow.scripts.sequence_utils import fetch_trimmed_span


class SequenceRetrievalTests(unittest.TestCase):
    def test_matches_full_fetch_and_limits_reads(self):
        sequence = "N" * 510 + "AcGTG" * 200000 + "N" * 510
        fasta = Mock()
        fasta.get_reference_length.return_value = len(sequence)
        fasta.fetch.side_effect = lambda chrom, start, end: sequence[start:end]

        for length in (50, 498, 996, 1007, 1008, 1009, 10000, 1000000):
            for start in (0, 17, len(sequence) - length, len(sequence) - 800):
                with self.subTest(length=length, start=start):
                    fasta.fetch.reset_mock()
                    end = start + length
                    full = sequence[start:end]
                    actual = fetch_trimmed_span(fasta, "chrY", start, end)
                    for reverse in (False, True):
                        expected = full[::-1] if reverse else full
                        if len(expected) > 1008:
                            expected = expected[:498] + "N" * 12 + expected[-498:]
                        self.assertEqual(actual[::-1] if reverse else actual, expected)
                    if len(full) > 1008:
                        stop = min(end, len(sequence))
                        self.assertEqual(
                            [call.args for call in fasta.fetch.call_args_list],
                            [("chrY", start, start + 498), ("chrY", stop - 498, stop)],
                        )
                    else:
                        fasta.fetch.assert_called_once_with("chrY", start, end)
