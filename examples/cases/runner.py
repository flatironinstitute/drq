"""Process, parsing and CSV helpers for the examples run by run.py.

The programs lap_bie and lap_green print one ``RESULT`` line followed by
indented lines of ``name=value`` fields.  run() executes one case, keeps
its raw output under examples/logs, and returns the parsed fields;
upsert() merges rows into a CSV file under examples/data.
"""

from __future__ import annotations

import csv
import os
import platform
import re
import subprocess
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "examples" / "data"
LOGS = ROOT / "examples" / "logs"

_FIELD = re.compile(
    r"([A-Za-z_][A-Za-z0-9_/]*)=\s*"
    r"([-+]?(?:\d+\.?\d*|\.\d+)(?:[EeDd][-+]?\d+)?|[A-Za-z_]\w*)"
)


def parse(text: str) -> dict[str, str]:
    """All name=value fields of a program's output; '/' in a name becomes
    '_over_' (dnode/delta -> dnode_over_delta)."""
    fields: dict[str, str] = {}
    for line in text.splitlines():
        for name, value in _FIELD.findall(line):
            fields[name.replace("/", "_over_")] = value
    return fields


def environment(threads: int) -> dict[str, str]:
    """Environment with threads OpenMP threads and single-thread BLAS."""
    env = os.environ.copy()
    env.update({
        "OMP_NUM_THREADS": str(threads),
        "OMP_DYNAMIC": "FALSE",
        "OPENBLAS_NUM_THREADS": "1",
        "MKL_NUM_THREADS": "1",
    })
    return env


def run(program: str, args: list[str], log: Path, threads: int = 1,
        core: int | None = None) -> dict[str, str]:
    """Run bin/program with args and return its fields plus the wall time.

    With core set, the process is pinned to that core (timing runs).
    Raises RuntimeError if the program fails or prints no RESULT line.
    """
    cmd = [str(ROOT / "bin" / program), *args]
    if core is not None:
        cmd = ["taskset", "-c", str(core), *cmd]
    t0 = time.time()
    proc = subprocess.run(cmd, env=environment(threads), capture_output=True,
                          text=True)
    wall = time.time() - t0
    text = proc.stdout + proc.stderr
    log.parent.mkdir(parents=True, exist_ok=True)
    header = (f"# command: {' '.join(cmd)}\n# threads: {threads}  core: {core}"
              f"  host: {platform.node()}  date: {time.strftime('%Y-%m-%d %H:%M:%S')}"
              f"  wall: {wall:.2f}\n")
    log.write_text(header + text)
    if proc.returncode != 0 or "RESULT" not in text:
        raise RuntimeError(f"{' '.join(cmd)} failed (exit {proc.returncode}); "
                           f"see {log}")
    fields = parse(text)
    fields["wall"] = f"{wall:.3f}"
    fields["threads"] = str(threads)
    return fields


def read_rows(path: Path) -> list[dict[str, str]]:
    if not path.exists():
        return []
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def upsert(path: Path, keys: tuple[str, ...], rows: list[dict[str, str]]) -> None:
    """Merge rows into the CSV at path, replacing rows with equal keys."""
    merged = {tuple(r.get(k, "") for k in keys): r for r in read_rows(path)}
    for r in rows:
        merged[tuple(r.get(k, "") for k in keys)] = r
    columns: list[str] = list(keys)
    for r in merged.values():
        columns += [c for c in r if c not in columns]
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=columns)
        writer.writeheader()
        for k in sorted(merged, key=lambda t: [_sortable(x) for x in t]):
            writer.writerow(merged[k])


def _sortable(x: str):
    try:
        return (0, float(x), "")
    except ValueError:
        return (1, 0.0, x)
