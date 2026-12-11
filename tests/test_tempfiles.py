import os
from pathlib import Path
import stat
import tempfile
import unittest
from unittest.mock import patch

from gritic import tempfiles


class TemporaryPathTest(unittest.TestCase):
    def test_removes_read_only_staged_directories(self):
        with tempfiles.temporary_directory() as directory:
            readonly = directory / "readonly"
            readonly.mkdir()
            (readonly / "staged").touch(mode=0o400)
            readonly.chmod(0o500)
        self.assertFalse(directory.exists())

    def test_long_unicode_prefixes_keep_distinct_names_and_complete_tokens(self):
        with tempfile.TemporaryDirectory() as directory:
            names = []
            for tail in ("A", "B"):
                prefix = "." + "é" * 126 + tail
                fd, path = tempfiles.make_temp_file(dir=directory, prefix=prefix, suffix=".tmp", hex_chars=24)
                os.close(fd)
                self.assertLessEqual(len(os.fsencode(path.name)), 255)
                self.assertRegex(path.name, r"^\.é+~[0-9a-f]{32}-[0-9a-f]{24}\.tmp$")
                names.append(path.name.split("~")[1][:32])
            self.assertNotEqual(*names)

    def test_directory_retries_occupied_name_and_cleans_up_on_error(self):
        with tempfile.TemporaryDirectory() as directory:
            occupied = Path(directory) / ("tmp" + "0" * 32)
            occupied.mkdir()
            with patch.object(tempfiles.secrets, "token_hex", side_effect=["0" * 32, "1" * 32]) as draw:
                with self.assertRaisesRegex(RuntimeError, "failed"):
                    with tempfiles.temporary_directory(dir=directory) as path:
                        self.assertEqual(path.name, "tmp" + "1" * 32)
                        self.assertEqual(stat.S_IMODE(path.stat().st_mode) & 0o077, 0)
                        (path / "partial").touch()
                        raise RuntimeError("failed")
                draw.assert_called_with(16)
            self.assertEqual(list(Path(directory).iterdir()), [occupied])

    def test_file_retries_occupied_name_and_uses_requested_width(self):
        with tempfile.TemporaryDirectory() as directory:
            occupied = Path(directory) / ("sample-" + "0" * 24 + ".tmp")
            occupied.write_bytes(b"original")
            with patch.object(tempfiles.secrets, "token_hex", side_effect=["0" * 24, "1" * 24]) as draw:
                fd, path = tempfiles.make_temp_file(dir=directory, prefix="sample-", suffix=".tmp", hex_chars=24)
            with os.fdopen(fd, "wb") as handle:
                handle.write(b"new")
            self.assertEqual(path.name, "sample-" + "1" * 24 + ".tmp")
            self.assertEqual(stat.S_IMODE(path.stat().st_mode) & 0o077, 0)
            self.assertEqual(occupied.read_bytes(), b"original")
            self.assertEqual(path.read_bytes(), b"new")
            draw.assert_called_with(12)
