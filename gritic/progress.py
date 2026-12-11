"""Line-oriented CLI progress shared by the GRITIC suite.

Use `with command("mutic"):` to opt into progress when calling a tool from Python.
Outside an active command, progress and detailed commentary are silent.
"""
from contextlib import contextmanager
from contextvars import ContextVar
import sys
import threading
from time import monotonic


def summary_text(text):
    """Keep a single diagnostic or cohort key to one short console line."""
    shortened = text if len(text) <= 500 else text[:497] + "..."
    return " ".join(shortened.splitlines())


def diagnostic(message):
    """Keep diagnostics off stdout, including when the host has no stderr."""
    stream = sys.stderr
    if stream is not None:
        try:
            stream.write(f"{message}\n")
            stream.flush()
        except (OSError, ValueError):
            # A closed stderr must not prevent returning the command's outcome.
            pass


_INTERVAL = 15.0
_active = ContextVar("suite_progress", default=None)
_SINGULAR_UNITS = {"directories": "directory", "batches": "batch", "entries": "entry",
                   "stages across schedulers": "stage across schedulers"}


def format_remaining(seconds):
    if round(seconds) < 60:
        return f"{seconds:.0f}s remaining"
    minutes = round(seconds / 60)
    if minutes < 60:
        return f"{minutes}m remaining"
    return f"{seconds / 3600:.0f}h remaining"


class Phase:
    """Thread-safe completed-unit counter and current item for a running phase."""

    def __init__(self, reporter=None, label="", total=None, unit=None, depth=0):
        self.reporter = reporter
        self.label = label
        self.total = total
        self.unit = unit
        self.depth = depth
        self.completed = 0
        self.current_item = ""
        self.started = monotonic()
        self.last_completion = self.started
        self.paused_total = 0.0
        self.paused_at_completion = 0.0
        self.paused_since = None

    def _paused_duration(self, now):
        paused = self.paused_total
        if self.paused_since is not None:
            paused += max(0.0, now - self.paused_since)
        return paused

    def pause(self, now):
        if self.paused_since is None:
            self.paused_since = now

    def resume(self, now):
        if self.paused_since is not None:
            self.paused_total += max(0.0, now - self.paused_since)
            self.paused_since = None

    def advance(self, count=1):
        if self.reporter is not None:
            with self.reporter.changed:
                self.completed += count
                if count:
                    now = monotonic()
                    self.last_completion = now
                    self.paused_at_completion = self._paused_duration(now)
                self.current_item = ""

    def detail(self, text):
        if self.reporter is not None:
            with self.reporter.changed:
                self.current_item = text

    def set_total(self, total):
        if self.reporter is not None:
            with self.reporter.changed:
                self.total = total

    def count(self, update):
        if self.total is None and not (update and self.unit):
            return ""
        count = self.completed if self.total is None else self.total
        amount = f"{self.completed}/{count}" if update and self.total is not None else str(count)
        unit = self.unit
        if unit and count == 1:
            unit = _SINGULAR_UNITS.get(unit, unit.removesuffix("s"))
        return f"{amount} {unit}" if unit else amount

    def facts(self, update, ending):
        count = self.count(update)
        facts = [count] if count else []
        if update:
            now = monotonic()
            elapsed = max(0.0, now - self.started)
            facts.append(f"{elapsed:.0f}s elapsed")
            if not ending and self.total is not None and 0 < self.completed < self.total:
                active_elapsed = max(0.0, elapsed - self._paused_duration(now))
                completed_time = max(0.0, (self.last_completion - self.started) - self.paused_at_completion)
                mean_duration = completed_time / self.completed
                pending = self.total - self.completed
                since_last = max(0.0, active_elapsed - completed_time)
                remaining = max(0.0, pending * mean_duration - min(mean_duration, since_last))
                facts.append(format_remaining(remaining))
            if self.current_item and not ending:
                facts.append(summary_text(str(self.current_item)))
        return facts


silent_phase = Phase()


class _Reporter:
    def __init__(self, name, interval, details=False):
        self.details = details
        self.name = name
        self.interval = interval
        self.stream = sys.stderr
        self.changed = threading.Condition()
        self.current = None
        self.stopped = False

    def write(self, *, update, ending=False):
        phase = self.current
        facts = phase.facts(update, ending)
        suffix = f" ({', '.join(facts)})" if facts else ""
        try:
            self.stream.write(f"[{self.name}] {'  ' * phase.depth}{summary_text(phase.label)}{suffix}\n")
            self.stream.flush()
        except (OSError, ValueError):
            # A closed progress stream must not interrupt a transaction.
            pass

    def start(self, phase, *, nested=False):
        with self.changed:
            if not nested:
                self.summarize()
            self.current = phase
            self.next_update = phase.started + self.interval
            self.write(update=False)
            self.changed.notify()
            return phase

    def enter(self, label, total, unit, *, nested=False):
        depth = self.current.depth + 1 if nested and self.current else 0
        return self.start(Phase(self, label, total, unit, depth), nested=nested)

    @contextmanager
    def nested(self, label, total=None, unit=None):
        """Temporarily replace the active phase, then restore the outer phase and update deadline."""
        with self.changed:
            parent = self.current
            deadline = self.next_update if parent is not None else None
            child = self.enter(label, total, unit, nested=True)
            if parent is not None:
                parent.pause(child.started)
        try:
            yield child
        finally:
            with self.changed:
                self.summarize()
                self.current = parent
                if parent is not None:
                    now = monotonic()
                    parent.resume(now)
                    self.next_update = deadline if deadline is not None and deadline > now else now + self.interval
                else:
                    self.next_update = None
                self.changed.notify()

    def summarize(self):
        # Record the last count and duration of long phases, including a
        # partially processed phase if the command returns early.
        if self.current is not None and monotonic() - self.current.started >= self.interval:
            self.write(update=True, ending=True)

    def heartbeat(self):
        with self.changed:
            while not self.stopped:
                if self.current is None:
                    self.changed.wait()
                    continue
                delay = self.next_update - monotonic()
                if delay > 0:
                    self.changed.wait(delay)
                    continue
                self.write(update=True)
                self.next_update = monotonic() + self.interval


@contextmanager
def command(name, *, details=False):
    """Enable stderr progress (and optionally per-item details) for this scope."""
    if sys.stderr is None:
        token = _active.set(None)
        try:
            yield
        finally:
            _active.reset(token)
        return
    reporter = _Reporter(name, _INTERVAL, details)
    thread = threading.Thread(target=reporter.heartbeat, name="gritic-progress", daemon=True)
    token = _active.set(reporter)
    try:
        thread.start()
        yield
    finally:
        _active.reset(token)
        try:
            with reporter.changed:
                reporter.stopped = True
                reporter.changed.notify()
                reporter.summarize()
        finally:
            if thread.ident is not None:
                thread.join()


def reporter_for(command=None):
    """Get the active reporter, optionally restricted to a command name."""
    reporter = _active.get()
    if command is not None and reporter is not None and reporter.name != command:
        return None
    return reporter


def phase(label, *, total=None, unit=None, command=None):
    """Start a phase and return its counter. A new phase closes the previous one."""
    reporter = reporter_for(command)
    return reporter.enter(label, total, unit) if reporter else silent_phase


@contextmanager
def nested_phase(label, *, total=None, unit=None, enabled=True, command=None):
    """Show a temporary nested phase, then resume the outer counter and heartbeat."""
    reporter = reporter_for(command)
    if not enabled or reporter is None:
        yield silent_phase
        return
    with reporter.nested(label, total, unit) as child:
        yield child


def detail(message, *, command=None):
    """Emit a line of commentary when details are enabled for this command."""
    reporter = reporter_for(command)
    if reporter and reporter.details:
        with reporter.changed:
            diagnostic(f"[{reporter.name}] {' '.join(str(message).splitlines())}")
