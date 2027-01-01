"""Measure one OSIRIS process and one thread on macOS or Linux."""

import argparse
import os
from pathlib import Path
from statistics import median
import subprocess
import sys
import tempfile
from time import perf_counter


def measure(binary, deck):
    env = os.environ.copy()
    for key in ("OSIRIS_WDIR", "OSIRIS_TEST", "OSIRIS_RESTART"):
        env.pop(key, None)
    env["OMP_NUM_THREADS"] = "1"
    with tempfile.TemporaryDirectory(prefix="osiris-bench-") as tmp:
        directory = Path(tmp)
        (directory / "os-stdin").write_bytes(deck)
        log = directory / "run.log"
        with log.open("wb") as output:
            start = perf_counter()
            with subprocess.Popen([str(binary)], cwd=tmp, env=env, stdout=output,
                                  stderr=subprocess.STDOUT) as process:
                # wait4 reports memory for this child only, even across repeated runs.
                _, status, usage = os.wait4(process.pid, 0)
                elapsed = perf_counter() - start
                process.returncode = (os.WEXITSTATUS(status) if os.WIFEXITED(status)
                                      else -os.WTERMSIG(status))
        tail = log.read_text(errors="replace")[-2000:]
        if process.returncode or "Osiris run completed normally" not in tail:
            raise RuntimeError(f"OSIRIS failed (status {process.returncode})\n{tail}")
        # macOS reports bytes. Linux reports KiB.
        peak = usage.ru_maxrss / (1024 ** 2 if sys.platform == "darwin" else 1024)
        events = {}
        for line in (directory / "TIMINGS/timings-final").read_text().splitlines()[2:]:
            if line.strip():
                name, value = line.rsplit(None, 1)
                events[name.strip()] = float(value)
        return elapsed, peak, events


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dim", type=int, choices=(1, 2, 3), default=3)
    parser.add_argument("--runs", type=int, default=3)
    parser.add_argument("--binary", type=Path, help="Executable to measure")
    parser.add_argument("--deck", type=Path, help="Self-contained input file")
    args = parser.parse_args()
    if args.runs < 1:
        parser.error("--runs must be positive")
    binary = (args.binary or Path(f"bin/osiris-{args.dim}D.e")).resolve()
    deck = args.deck or Path(__file__).resolve().parents[1] / f"decks/test/base-{args.dim}d"
    data = deck.read_bytes()
    print(f"Program  {binary}\nInput    {deck.resolve()}")
    print("    Run    Wall (s)    Loop (s)    Peak RSS (MiB)")
    results = []
    for i in range(args.runs):
        wall, peak, events = measure(binary, data)
        results.append((wall, peak, events))
        print(f"{i + 1:7d}{wall:12.6f}{events['loop']:12.6f}{peak:18.2f}", flush=True)
    walls, peaks, timings = zip(*results)
    times = {name: median(t[name] for t in timings) for name in timings[0]}
    print(f" Median{median(walls):12.6f}{times.pop('loop'):12.6f}{median(peaks):18.2f}")
    detail = ("particle momentum", "current deposition")
    if all(name in times for name in detail):
        print("\nMedian times within advance deposit (s)")
        for name in detail:
            print(f"{times[name]:12.6f}  {name}")
    print("\nLargest median event times (s). Events can overlap.")
    for name in sorted(times, key=times.get, reverse=True)[:5]:
        print(f"{times[name]:12.6f}  {name}")


if __name__ == "__main__":
    main()
