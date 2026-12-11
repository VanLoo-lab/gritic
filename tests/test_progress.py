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
