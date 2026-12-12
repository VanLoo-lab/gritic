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

    def test_forced_permission_cleanup_skips_follow_symlinks_when_unsupported(self):
        with tempfile.TemporaryDirectory() as external_root:
            ext = Path(external_root)
            ext_file = ext / "outside.txt"
            ext_file.write_bytes(b"keep-me")
            ext_file.chmod(0o444)
            ext_dir = ext / "outside_dir"
            ext_dir.mkdir()
            ext_inner = ext_dir / "nested.txt"
            ext_inner.write_bytes(b"nested-keep")
            ext_dir.chmod(0o555)

            orig_chmod = Path.chmod
            orig_fchmod = os.fchmod
            real_rmtree = tempfiles.shutil.rmtree
            seen_calls = []

            def guarded_chmod(self, mode, *args, **kwargs):
                if "follow_symlinks" in kwargs and not kwargs["follow_symlinks"]:
                    raise NotImplementedError("chmod: follow_symlinks unavailable on this platform")
                seen_calls.append(("chmod", self, mode))
                return orig_chmod(self, mode)

            def spy_fchmod(fd, mode):
                seen_calls.append(("fchmod", fd, mode))
                return orig_fchmod(fd, mode)

            fail_once = {"done": False}

            def failing_rmtree(target, *args, **kwargs):
                if not fail_once["done"]:
                    fail_once["done"] = True
                    raise PermissionError("simulated read-only tree")
                return real_rmtree(target, *args, **kwargs)

            with patch.object(tempfiles.os, "supports_follow_symlinks", set()), \
                 patch.object(Path, "chmod", guarded_chmod), \
                 patch.object(tempfiles.os, "fchmod", spy_fchmod), \
                 patch.object(tempfiles.shutil, "rmtree", failing_rmtree):
                with tempfiles.temporary_directory() as directory:
                    readonly = directory / "readonly"
                    readonly.mkdir()
                    (directory / "file_link").symlink_to(ext_file)
                    (directory / "dir_link").symlink_to(ext_dir, target_is_directory=True)
                    (readonly / "inner").touch(mode=0o400)
                    orig_chmod(readonly, 0o500)
                self.assertFalse(directory.exists())

            self.assertGreaterEqual(len(seen_calls), 2)
            # Also exercise the non-POSIX fallback path where fchmod is absent.
            seen_fallback = []

            def spy_fallback_chmod(self, mode, *args, **kwargs):
                if "follow_symlinks" in kwargs and not kwargs["follow_symlinks"]:
                    raise NotImplementedError("chmod: follow_symlinks unavailable on this platform")
                seen_fallback.append((self, mode))
                return orig_chmod(self, mode)

            fail_once["done"] = False
            with patch.object(tempfiles.os, "supports_follow_symlinks", set()), \
                 patch.object(tempfiles.os, "fchmod", None), \
                 patch.object(Path, "chmod", spy_fallback_chmod), \
                 patch.object(tempfiles.shutil, "rmtree", failing_rmtree):
                with tempfiles.temporary_directory() as directory:
                    readonly = directory / "readonly"
                    readonly.mkdir()
                    (directory / "file_link").symlink_to(ext_file)
                    (directory / "dir_link").symlink_to(ext_dir, target_is_directory=True)
                    (readonly / "inner").touch(mode=0o400)
                    orig_chmod(readonly, 0o500)
                self.assertFalse(directory.exists())

            self.assertGreaterEqual(len(seen_fallback), 2)
            self.assertEqual(ext_file.read_bytes(), b"keep-me")
            self.assertEqual(stat.S_IMODE(ext_file.stat().st_mode), 0o444)
            self.assertEqual(ext_inner.read_bytes(), b"nested-keep")
            self.assertEqual(stat.S_IMODE(ext_dir.stat().st_mode), 0o555)
            orig_chmod(ext_dir, 0o755)
            orig_chmod(ext_file, 0o644)
