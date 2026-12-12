"""Exclusively created temporary paths with explicit hexadecimal token widths."""

from contextlib import contextmanager
import hashlib
import os
from pathlib import Path
import secrets
import shutil
import tempfile


def bounded_prefix(prefix: str, max_bytes: int) -> str:
    """Keep a readable prefix and its full-name fingerprint when space is tight."""
    encoded = os.fsencode(prefix)
    if len(encoded) <= max_bytes:
        return prefix
    # Keep the leading dot on hidden names and leave the random token distinct.
    if max_bytes < 35:
        raise ValueError("Shortening a temporary prefix requires at least 35 bytes")
    digest = hashlib.sha256(encoded).hexdigest()[:32]
    readable = encoded[:max_bytes - 34].decode("utf-8", errors="ignore")
    return f"{readable}~{digest}-"


def _candidates(dir, prefix, suffix, hex_chars):
    if hex_chars not in (8, 16, 24, 32):
        raise ValueError("Expected a hexadecimal token width of 8, 16, 24, or 32")
    parent = Path(tempfile.gettempdir() if dir is None else dir).absolute()
    prefix = bounded_prefix(prefix, 255 - hex_chars - len(os.fsencode(suffix)))
    for _ in range(tempfile.TMP_MAX):
        yield parent / (prefix + secrets.token_hex(hex_chars // 2) + suffix)
    raise FileExistsError(f"Could not reserve a temporary path in {parent}")


def make_temp_directory(*, dir=None, prefix="tmp", hex_chars=32):
    """Reserve a private directory. The caller owns its cleanup."""
    for path in _candidates(dir, prefix, "", hex_chars):
        try:
            path.mkdir(mode=0o700)
        except FileExistsError:
            continue
        return path


def _chmod_no_follow(target: Path, mode: int, *, is_dir: bool) -> None:
    """Restore owner permissions on ``target`` without following symlinks."""
    if os.chmod in os.supports_follow_symlinks:
        target.chmod(mode, follow_symlinks=False)
        return
    if target.is_symlink():
        return
    if hasattr(os, "O_NOFOLLOW") and callable(getattr(os, "fchmod", None)):
        flags = os.O_RDONLY | os.O_NOFOLLOW | (getattr(os, "O_DIRECTORY", 0) if is_dir else 0)
        try:
            fd = os.open(target, flags)
        except OSError as error:
            if target.is_symlink():
                return
            raise error
        try:
            os.fchmod(fd, mode)
        finally:
            os.close(fd)
        return
    target.chmod(mode)


@contextmanager
def temporary_directory(*, dir=None, prefix="tmp", hex_chars=32):
    """Remove the private directory on exit, including after a failed write."""
    path = make_temp_directory(dir=dir, prefix=prefix, hex_chars=hex_chars)
    try:
        yield path
    finally:
        try:
            shutil.rmtree(path)
        except FileNotFoundError:
            pass  # Some callers publish the entire directory via rename.
        except PermissionError:
            # A staged tree can contain read-only directories or Windows files.
            # Restore owner access top-down without following links out of it.
            _chmod_no_follow(path, 0o700, is_dir=True)
            for parent, directories, files in path.walk():
                for name in directories:
                    _chmod_no_follow(parent / name, 0o700, is_dir=True)
                if os.name == "nt":
                    for name in files:
                        _chmod_no_follow(parent / name, 0o600, is_dir=False)
            shutil.rmtree(path)


def make_temp_file(*, dir=None, prefix="tmp", suffix="", hex_chars=32):
    """Return an open binary descriptor and path for a new mode-0600 file."""
    flags = os.O_RDWR | os.O_CREAT | os.O_EXCL | getattr(os, "O_BINARY", 0)
    for path in _candidates(dir, prefix, suffix, hex_chars):
        try:
            fd = os.open(path, flags, 0o600)
        except FileExistsError:
            continue
        return fd, path
