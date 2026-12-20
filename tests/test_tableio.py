import gzip
import io
import os
import tempfile
import threading
import unittest
from pathlib import Path
from unittest.mock import patch

from gritic import tableio


class TableStreamTest(unittest.TestCase):
    def test_physical_lines_preserve_empty_fields_and_report_blank_line_numbers(self):
        for ending in ('\n', '\r\n', '\r'):
            with self.subTest(ending=ending):
                lines = [record + ending for record in ('key\tvalue', '\t', 'NA\tNULL')]
                expected = [{'key': '', 'value': ''}, {'key': 'NA', 'value': 'NULL'}]
                payload = ''.join(lines)
                self.assertEqual(list(tableio.nonblank_lines(lines, 'table')), lines)
                table = tableio.read_csv(io.BytesIO(gzip.compress(payload.encode())), sep='\t',
                                         dtype=str, keep_default_na=False)
                self.assertEqual(table.to_dict('records'), expected)
                bad = [*lines[:2], ending, lines[-1]]
                with self.assertRaisesRegex(ValueError, 'table:3: blank line'):
                    list(tableio.nonblank_lines(bad, 'table'))
                with self.assertRaisesRegex(ValueError, 'table:3: blank line'):
                    tableio.read_csv(io.BytesIO(gzip.compress(''.join(bad).encode())), sep='\t')

    def test_blank_line_check_handles_crlf_split_between_reads(self):
        payload = 'id\r\none\r\n\r\ntwo'
        with tableio.pandas_table_input(io.StringIO(payload), source='test') as source:
            self.assertEqual(source.read(3), 'id\r')
            self.assertEqual(source.read(1), '\n')
            self.assertEqual(source.read(5), 'one\r\n')
            with self.assertRaisesRegex(ValueError, 'test:3: blank line'):
                source.read(1)

    def test_chunked_and_iterator_reads_match_the_complete_table(self):
        import pandas as pd
        data = gzip.compress(b'ID\tCount\n' + b'NA\t1\nNULL\t2\n' * 60_000)
        options = {'sep': '\t', 'keep_default_na': False}
        expected = tableio.read_csv(io.BytesIO(data), **options)
        for kwargs in ({'chunksize': 50_000}, {'iterator': True}):
            with self.subTest(kwargs=kwargs):
                source = io.BytesIO(data)
                with tableio.open_csv_reader(source, **options, **kwargs) as reader:
                    if 'chunksize' in kwargs:
                        chunks = list(reader)
                    else:
                        chunks = [reader.get_chunk(50_000), reader.get_chunk(50_000), reader.read()]
                self.assertEqual([len(chunk) for chunk in chunks], [50_000, 50_000, 20_000])
                pd.testing.assert_frame_equal(pd.concat(chunks), expected)
                self.assertFalse(source.closed)

    def test_float_columns_round_trip_on_both_sides_of_a_precision_target(self):
        import math
        import pandas as pd

        target = .008
        values = [math.nextafter(target, 0.), target, math.nextafter(target, 1.)]
        tsv = pd.DataFrame({'Interval_SE': values}).to_csv(sep='\t', index=False)
        table = tableio.read_csv(io.StringIO(tsv), sep='\t')
        self.assertEqual(table['Interval_SE'].tolist(), values)
        with tableio.open_csv_reader(io.StringIO(tsv), sep='\t', chunksize=2) as reader:
            self.assertEqual(pd.concat(reader)['Interval_SE'].tolist(), values)

    def test_reader_closes_owned_input_on_early_exit_and_on_late_blank_line(self):
        payload = b'Count\n' + b'100000\n' * 100_000 + b'\n'
        with patch.object(tableio, 'open_table_input', return_value=io.BytesIO(payload)) as opened:
            with tableio.open_csv_reader('-', chunksize=10_000) as reader:
                for chunk in reader:
                    self.assertEqual(len(chunk), 10_000)
                    break
            self.assertTrue(opened.return_value.closed)
        with patch.object(tableio, 'open_table_input', return_value=io.BytesIO(payload)) as opened:
            with self.assertRaisesRegex(ValueError, 'counts:100002: blank line'):
                with tableio.open_csv_reader('-', source='counts', chunksize=10_000) as reader:
                    self.assertEqual(len(next(reader)), 10_000)
                    list(reader)
            self.assertTrue(opened.return_value.closed)

    def test_eager_read_rejects_lazy_options_before_consuming_the_input(self):
        for kwargs in ({'chunksize': 1}, {'iterator': True}):
            with self.subTest(kwargs=kwargs):
                source = io.BytesIO(b'id\n1\n')
                with self.assertRaisesRegex(ValueError, 'open_csv_reader'):
                    tableio.read_csv(source, **kwargs)
                self.assertEqual(source.tell(), 0)

    def test_named_files_keep_pandas_compression_inference(self):
        import pandas as pd
        table = pd.DataFrame({'ID': ['NA', 'NULL'], 'Count': [1, 2]})
        with tempfile.TemporaryDirectory() as directory:
            for suffix in ('.gz', '.bz2', '.xz', '.zip', '.tar.gz'):
                with self.subTest(suffix=suffix):
                    path = Path(directory) / ('table.tsv' + suffix)
                    table.to_csv(path, sep='\t', index=False)
                    result = tableio.read_csv(path, sep='\t', keep_default_na=False)
                    pd.testing.assert_frame_equal(result, table)

    def test_home_relative_path_refers_to_the_same_file_for_reading_and_writing(self):
        with tempfile.TemporaryDirectory() as directory, patch.dict(os.environ, HOME=directory):
            target = Path(directory) / 'table.tsv'
            with tableio.open_table_output('~/table.tsv') as sink:
                sink.write(b'ID\n1\n')
            self.assertEqual(target.read_bytes(), b'ID\n1\n')
            relative = Path('~/table.tsv')
            self.assertEqual(tableio.input_path_label(relative), str(target.resolve()))
            with tableio.open_table_input(relative) as source:
                self.assertEqual(source.read(), b'ID\n1\n')
            with tableio.seekable_input_path(relative) as local:
                self.assertTrue(local.samefile(target))

    def test_only_a_complete_gzip_magic_matches_when_writes_split_the_prefix(self):
        text = b'key\tvalue\nx\t1\n'
        for wire, expected in ((gzip.compress(text), text), (b'\x1fX', b'\x1fX')):
            with self.subTest(wire=wire[:2]):
                reader, writer = os.pipe()
                with os.fdopen(reader, 'rb') as source, os.fdopen(writer, 'wb', buffering=0) as sink:
                    sink.write(wire[:1])
                    self.assertEqual(source.peek(2), wire[:1])
                    sink.write(wire[1:])
                    sink.close()
                    with tableio.gzip_or_plain(source) as decoded:
                        self.assertEqual(decoded.read(), expected)

    @unittest.skipUnless(hasattr(os, 'mkfifo'), 'requires POSIX named pipes')
    def test_named_fifo_is_consumed_once_for_repeated_reads(self):
        with tempfile.TemporaryDirectory() as directory, patch.dict(os.environ, HOME=directory):
            pipe = Path(directory) / 'catalog.tsv'
            os.mkfifo(pipe)
            alias = Path(directory) / 'other-name'
            alias.symlink_to(pipe)
            home_relative = Path('~/catalog.tsv')
            self.assertTrue(tableio.is_input_stream(home_relative))
            self.assertTrue(tableio.is_output_stream(str(home_relative)))
            self.assertTrue(tableio.have_duplicate_input_streams([home_relative, alias]))
            payload = b'Signature\tCount\nSBS1\t10\n'
            reader_open = threading.Event()
            open_input = tableio.open_table_input

            def opened(path):
                handle = open_input(path)
                reader_open.set()
                return handle

            def send():
                with pipe.open('wb') as sink:
                    if reader_open.wait(10):
                        sink.write(payload)

            writer = threading.Thread(target=send, daemon=True)
            writer.start()
            with patch.object(tableio, 'open_table_input', opened), tableio.seekable_input_path(home_relative) as captured:
                self.assertEqual(captured.name, pipe.name)
                self.assertEqual(captured.read_bytes(), payload)
                self.assertEqual(captured.read_bytes(), payload)
            writer.join(timeout=3)
            self.assertFalse(writer.is_alive())
            self.assertFalse(captured.exists())
            self.assertTrue(pipe.is_fifo())

    def test_descriptor_output_preserves_offsets_and_ownership(self):
        with tempfile.TemporaryFile('w+b') as output:
            output.write(b'first\n')
            output.flush()
            target = f'/dev/fd/{output.fileno()}'
            self.assertTrue(tableio.is_output_stream(target))
            with tableio.open_table_output(target) as handle:
                handle.write(b'second\n')
            output.write(b'third\n')
            output.seek(0)
            self.assertEqual(output.read(), b'first\nsecond\nthird\n')
