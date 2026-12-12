"""Console output shared by the scientific CLI and the pipeline."""
import threading

import pytest

from gritic import progress


@pytest.mark.parametrize(("total", "completed", "expected"), [
    (4, 1, "1/4 allocations, 15s elapsed, 45s remaining"),
    (9, 1, "1/9 allocations, 15s elapsed, 2m remaining"),
    (777, 11, "11/777 allocations, 15s elapsed, 17m remaining"),
    (241, 1, "1/241 allocations, 15s elapsed, 1h remaining"),
    (4, 0, "0/4 allocations, 15s elapsed"),
    (None, 1, "1 allocation, 15s elapsed"),
    (0, 0, "0/0 allocations, 15s elapsed"),
])
def test_periodic_report_estimates_remaining_from_phase_progress(monkeypatch, capsys, total, completed, expected):
    now = 100.0
    monkeypatch.setattr(progress, "monotonic", lambda: now)
    reporter = progress._Reporter("advance", 15)
    phase = reporter.enter("Submitting", None, "allocations")
    now += 15
    phase.advance(completed)
    phase.set_total(total)
    phase.detail("gritic/SP104984")
    reporter.write(update=True)
    assert capsys.readouterr().err.splitlines() == [
        "[advance] Submitting",
        f"[advance] Submitting ({expected}, gritic/SP104984)",
    ]


def test_remaining_time_counts_down_during_the_last_item(monkeypatch, capsys):
    now = 0.0
    monkeypatch.setattr(progress, "monotonic", lambda: now)
    reporter = progress._Reporter("advance", 1)
    phase = reporter.enter("Submitting", 2, "jobs")
    now = 10
    phase.advance()
    for now in (10, 15, 19):
        reporter.write(update=True)
    assert [line.split(", ")[-1] for line in capsys.readouterr().err.splitlines()[1:]] == [
        "10s remaining)", "5s remaining)", "1s remaining)"]


@pytest.mark.parametrize(("seconds", "expected"), [
    (59.49, "59s"), (59.5, "1m"), (60, "1m"),
    (3569.9, "59m"), (3570, "1h"), (3600, "1h"),
])
def test_remaining_time_promotes_rounded_units(seconds, expected):
    assert progress.format_remaining(seconds) == f"{expected} remaining"


@pytest.mark.parametrize("interruption", ["startup", "summary"])
def test_interruption_joins_heartbeat_and_restores_context(monkeypatch, interruption):
    if interruption == "startup":
        start = threading.Thread.start
        def interrupt(thread):
            start(thread)
            raise KeyboardInterrupt
        monkeypatch.setattr(threading.Thread, "start", interrupt)
    else:
        def interrupt(reporter):
            raise KeyboardInterrupt
        monkeypatch.setattr(progress._Reporter, "summarize", interrupt)
    with pytest.raises(KeyboardInterrupt), progress.command("status"):
        pass
    assert progress.reporter_for() is None
    assert all(thread.name != "gritic-progress" for thread in threading.enumerate())


def test_details_are_opt_in_and_scoped_to_the_tool(capsys):
    progress.detail("outside")
    with progress.command("mutic"):
        progress.detail("disabled")
    with progress.command("mutic", details=True):
        progress.detail("from another tool", command="gritic")
        progress.detail("First segment\nwith extra context", command="mutic")
    captured = capsys.readouterr()
    assert captured.out == ""
    assert captured.err == "[mutic] First segment with extra context\n"


def test_detail_uses_bound_reporter_stream_across_stderr_redirect(monkeypatch):
    import io
    bound = io.StringIO()
    other = io.StringIO()
    monkeypatch.setattr(progress.sys, "stderr", bound)
    with progress.command("gritic", details=True):
        monkeypatch.setattr(progress.sys, "stderr", other)
        progress.detail("stays on bound stream", command="gritic")
    assert bound.getvalue() == "[gritic] stays on bound stream\n"
    assert other.getvalue() == ""


def test_nested_phase_restores_parent_and_clamps_expired_deadline(monkeypatch, capsys):
    now = 0.0
    monkeypatch.setattr(progress, "monotonic", lambda: now)
    monkeypatch.setattr(progress, "_INTERVAL", 10.0)
    with progress.command("advance"):
        outer = progress.phase("Outer", total=2, unit="jobs")
        outer.advance()
        now = 25.0
        with progress.nested_phase("Inner", total=1, unit="items") as inner:
            inner.advance()
            now = 36.0
        assert outer.reporter.current is outer
        assert outer.reporter.next_update == pytest.approx(46.0)
        with pytest.raises(RuntimeError, match="boom"):
            with progress.nested_phase("Failing"):
                raise RuntimeError("boom")
        assert outer.reporter.current is outer
    lines = capsys.readouterr().err.splitlines()
    assert lines == [
        "[advance] Outer (2 jobs)",
        "[advance]   Inner (1 item)",
        "[advance]   Inner (1/1 item, 11s elapsed)",
        "[advance]   Failing",
        "[advance] Outer (1/2 jobs, 36s elapsed)",
    ]


def test_nested_phases_before_first_completion_excluded_from_outer_eta(monkeypatch, capsys):
    now = 0.0
    monkeypatch.setattr(progress, "monotonic", lambda: now)
    monkeypatch.setattr(progress, "_INTERVAL", 15.0)
    with progress.command("status"):
        outer = progress.phase("Inspecting mutic jobs", total=4, unit="jobs")
        with progress.nested_phase("Reading recorded job attempts", total=1, unit="jobs"):
            now = 30.0
        with progress.nested_phase("Checking which jobs need prerequisites", total=1, unit="jobs"):
            now = 90.0
        now = 105.0
        outer.advance()
        with outer.reporter.changed:
            outer.reporter.write(update=True)
    lines = capsys.readouterr().err.splitlines()
    assert "[status] Inspecting mutic jobs (1/4 jobs, 105s elapsed, 45s remaining)" in lines


def test_nested_phase_between_completions_excluded_from_outer_eta(monkeypatch, capsys):
    now = 0.0
    monkeypatch.setattr(progress, "monotonic", lambda: now)
    monkeypatch.setattr(progress, "_INTERVAL", 15.0)
    with progress.command("status"):
        outer = progress.phase("Inspecting mutic jobs", total=4, unit="jobs")
        now = 10.0
        outer.advance()
        now = 12.0
        with progress.nested_phase("Lookup", total=1, unit="items"):
            now = 112.0
        now = 115.0
        with outer.reporter.changed:
            outer.reporter.write(update=True)
        now = 120.0
        outer.advance()
        with outer.reporter.changed:
            outer.reporter.write(update=True)
    lines = capsys.readouterr().err.splitlines()
    assert "[status] Inspecting mutic jobs (1/4 jobs, 115s elapsed, 25s remaining)" in lines
    assert "[status] Inspecting mutic jobs (2/4 jobs, 120s elapsed, 20s remaining)" in lines


def test_multilevel_nested_phases_exclude_child_duration_independently(monkeypatch, capsys):
    now = 0.0
    monkeypatch.setattr(progress, "monotonic", lambda: now)
    monkeypatch.setattr(progress, "_INTERVAL", 15.0)
    with progress.command("status"):
        outer = progress.phase("Outer", total=2, unit="jobs")
        now = 10.0
        with progress.nested_phase("Middle", total=2, unit="steps") as middle:
            now = 15.0
            with progress.nested_phase("Inner", total=1, unit="items"):
                now = 35.0
            now = 40.0
            middle.advance()
            with middle.reporter.changed:
                middle.reporter.write(update=True)
        now = 50.0
        outer.advance()
        with outer.reporter.changed:
            outer.reporter.write(update=True)
    lines = capsys.readouterr().err.splitlines()
    assert "[status]   Middle (1/2 steps, 30s elapsed, 10s remaining)" in lines
    assert "[status] Outer (1/2 jobs, 50s elapsed, 20s remaining)" in lines


def test_failed_nested_phase_resumes_outer_pause_accounting(monkeypatch, capsys):
    now = 0.0
    monkeypatch.setattr(progress, "monotonic", lambda: now)
    monkeypatch.setattr(progress, "_INTERVAL", 15.0)
    with progress.command("status"):
        outer = progress.phase("Outer", total=4, unit="jobs")
        with pytest.raises(RuntimeError, match="boom"):
            with progress.nested_phase("Failing"):
                now = 50.0
                raise RuntimeError("boom")
        now = 60.0
        outer.advance()
        with outer.reporter.changed:
            outer.reporter.write(update=True)
    lines = capsys.readouterr().err.splitlines()
    assert "[status] Outer (1/4 jobs, 60s elapsed, 30s remaining)" in lines
