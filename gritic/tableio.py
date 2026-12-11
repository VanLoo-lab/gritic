"""POSIX table streams and temporary paths for readers that reopen an input.

Local table paths accept a leading tilde for the home directory.
"""

from contextlib import contextmanager, ExitStack, nullcontext
import gzip
import io
import os
from pathlib import Path
import shutil
import stat
import sys

from gritic.tempfiles import temporary_directory


def _descriptor(path):
    path = Path(path)
    if path.parent in (Path('/dev/fd'), Path('/proc/self/fd')) and path.name.isdecimal():
        return int(path.name)
    return {'/dev/stdin': 0, '/dev/stdout': 1, '/dev/stderr': 2}.get(str(path))


def _is_standard_stream(path, fd):
    if not isinstance(path, (str, os.PathLike)):
        return False
    path = os.path.expanduser(path)
    return path == '-' or _descriptor(path) == fd


def is_stdin(path):
    return _is_standard_stream(path, 0)


def is_stdout(path):
    return _is_standard_stream(path, 1)


def _is_stream(path):
    if path is None:
        return False
    if hasattr(path, 'read') or hasattr(path, 'write'):
        return True
    path = os.path.expanduser(path)
    if path == '-' or _descriptor(path) is not None:
        return True
    try:
        mode = os.stat(path).st_mode
    except (FileNotFoundError, NotADirectoryError):
        return False
    return stat.S_ISFIFO(mode) or stat.S_ISCHR(mode) or stat.S_ISSOCK(mode)


is_input_stream = _is_stream
is_output_stream = _is_stream


def have_duplicate_input_streams(paths):
    """Detect CLI paths that would consume the same one-shot input twice."""
    streams = [path for path in paths if is_input_stream(path)]
    if len(streams) < 2:
        return False
    identities = set()
    for path in streams:
        path = os.path.expanduser(path)
        fd = 0 if path == '-' else _descriptor(path)
        key = os.fstat(fd) if fd is not None else os.stat(path)
        identity = (key.st_dev, key.st_ino)
        if identity in identities:
            return True
        identities.add(identity)
    return False


def input_path_label(path):
    """Describe an input in diagnostics without resolving transient file descriptors."""
    path = os.path.expanduser(path)
    fd = _descriptor(path)
    if path == '-' or fd == 0:
        return '-'
    return path if fd is not None else str(Path(path).resolve())


def open_table_input(path):
    """Open buffered binary input. Closing the result leaves shell descriptors open."""
    path = os.path.expanduser(path)
    fd = sys.stdin.fileno() if path == '-' else _descriptor(path)
    return os.fdopen(os.dup(fd), 'rb') if fd is not None else open(path, 'rb')


def open_table_output(path):
    """Open buffered binary output without truncating a redirected descriptor."""
    path = os.path.expanduser(path)
    fd = sys.stdout.fileno() if path == '-' else _descriptor(path)
    return os.fdopen(os.dup(fd), 'wb') if fd is not None else open(path, 'wb')


class _PrefixedReader(io.RawIOBase):
    """Replay inspected bytes before continuing with the original input."""

    def __init__(self, prefix, source):
        self.prefix = memoryview(prefix)
        self.source = source

    def readable(self):
        return True

    def readinto(self, target):
        if self.prefix:
            count = min(len(target), len(self.prefix))
            target[:count] = self.prefix[:count]
            self.prefix = self.prefix[count:]
            return count
        if hasattr(self.source, 'readinto'):
            return self.source.readinto(target)
        chunk = self.source.read(len(target))
        target[:len(chunk)] = chunk
        return len(chunk)


@contextmanager
def gzip_or_plain(raw, *, gzip_file=False):
    """Yield a binary table stream, detecting gzip even if pipe writes split its magic."""
    prefix = raw.read(2)
    if len(prefix) == 1:
        prefix += raw.read(1)
    with io.BufferedReader(_PrefixedReader(prefix, raw)) as stream:
        if gzip_file or prefix == b'\x1f\x8b':
            with gzip.GzipFile(fileobj=stream, mode='rb') as decompressed:
                yield decompressed
        else:
            yield stream


def nonblank_lines(lines, source):
    """Yield physical lines unchanged, including delimiter-only rows."""
    for number, line in enumerate(lines, 1):
        if line in ('\n', '\r\n', '\r'):
            raise ValueError(f'{source}:{number}: blank line in table')
        yield line


class _TableReader:
    """Check the chunks requested by pandas without splitting each row in Python."""

    def __init__(self, stream, source):
        self.stream = stream
        self.source = source
        self.line = 1
        self.at_line_start = True
        self.ended_with_cr = False

    def read(self, size=-1):
        chunk = self.stream.read(size)
        if not chunk:
            return chunk
        data = chunk.encode('utf-8') if isinstance(chunk, str) else chunk
        # Inspect normalized line endings but pass the original bytes/text to pandas.
        if self.ended_with_cr and data.startswith(b'\n'):
            data = data[1:]
        self.ended_with_cr = data.endswith(b'\r')
        if data:
            if b'\r' in data:
                data = data.replace(b'\r\n', b'\n').replace(b'\r', b'\n')
            if self.at_line_start and data.startswith(b'\n'):
                raise ValueError(f'{self.source}:{self.line}: blank line in table')
            blank = data.find(b'\n\n')
            if blank >= 0:
                number = self.line + data.count(b'\n', 0, blank) + 1
                raise ValueError(f'{self.source}:{number}: blank line in table')
            self.line += data.count(b'\n')
            self.at_line_start = data.endswith(b'\n')
        return chunk


@contextmanager
def pandas_table_input(path, *, source=None):
    """Open a table for pandas, checking blank physical lines during parsing."""
    with ExitStack() as stack:
        if hasattr(path, 'read'):
            raw = path
            source = source or getattr(path, 'name', 'input table')
        elif is_input_stream(path):
            raw = stack.enter_context(open_table_input(path))
            source = source or path
        else:
            # Keep the filename compression and archive-member rules of read_csv.
            from pandas.io.common import get_handle
            raw = stack.enter_context(get_handle(path, 'rb', compression='infer', is_text=False)).handle
            source = source or path
        if isinstance(raw.read(0), bytes):
            raw = stack.enter_context(gzip_or_plain(raw))
        yield _TableReader(raw, source)


def read_csv(path, *, source=None, **kwargs):
    """Read a complete DataFrame, reporting blank physical lines at their source."""
    import pandas as pd

    if kwargs.get('iterator') or kwargs.get('chunksize') is not None:
        raise ValueError('Use open_csv_reader() in a with block for iterator or chunksize reads')
    with pandas_table_input(path, source=source) as stream:
        return pd.read_csv(stream, **kwargs)


@contextmanager
def open_csv_reader(path, *, source=None, iterator=True, chunksize=None, **kwargs):
    """Keep the validated input open while consuming a pandas TextFileReader."""
    import pandas as pd

    if not iterator and chunksize is None:
        raise ValueError('open_csv_reader() requires iterator=True or a chunksize')
    with (
        pandas_table_input(path, source=source) as stream,
        pd.read_csv(stream, iterator=iterator, chunksize=chunksize, **kwargs) as reader,
    ):
        yield reader


@contextmanager
def seekable_input_path(path, *, filename=None):
    """Yield a local path, capturing a one-shot input once if it will be reopened."""
    if not is_input_stream(path):
        yield Path(os.path.expanduser(path))
        return
    stream = hasattr(path, 'read')
    name = filename or ('stdin' if stream or is_stdin(path) else Path(path).name)
    if Path(name).name != name or name in ('.', '..'):
        raise ValueError('Expected a filename without directory components')
    with temporary_directory() as directory:
        captured = directory / name
        with (nullcontext(path) if stream else open_table_input(path)) as source:
            if isinstance(source.read(0), str):
                with captured.open('w', encoding='utf-8', newline='') as destination:
                    shutil.copyfileobj(source, destination)
            else:
                with captured.open('wb') as destination:
                    shutil.copyfileobj(source, destination)
        yield captured
