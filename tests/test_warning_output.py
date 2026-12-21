import contextlib
import io
import unittest

from gritic import sampletools


class WarningOutputTest(unittest.TestCase):
    def test_empty_probability_store_raises_without_printing(self):
        stdout = io.StringIO()

        with contextlib.redirect_stdout(stdout):
            with self.assertRaisesRegex(ValueError, 'No combined observations'):
                sampletools.MultProbabilityStore(
                    None, None, None, None,
                    major_cn=1,
                    minor_cn=0,
                    n_subclones=0,
                )

        self.assertEqual(stdout.getvalue(), '')


if __name__ == '__main__':
    unittest.main()
