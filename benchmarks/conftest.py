"""Register the benchmark fixture and session hooks before pytest collection."""
import sys
from pathlib import Path

# A suite directory named xtrack or xcoll is also a Python namespace package.
# Keep it from hiding the editable installation that the cases must measure.
suite_parent = Path(__file__).resolve().parent
sys.path[:] = [path for path in sys.path if Path(path).resolve() != suite_parent]

from benchmarks.perf.pytest_hooks import (
    pytest_configure,
    pytest_sessionstart,
    pytest_benchmark_update_commit_info,
    pytest_benchmark_update_json,
)
