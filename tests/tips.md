# Compile for debug
export CFLAGS="-g3 -fsanitize=address -static-libasan "$CFLAGS
export LDFLAGS="-g3 -fsanitize=address -static-libasan "$LDFLAGS
export LD_PRELOAD=/home/fvanderv/miniforge3/envs/xcoll/lib/libasan.so.8
xsuite-prebuild r
gdb pytest test_adt.py::test_blow_up\[B1H-ContextCPU\]

# Prebuilding kernels & selecting contexts
xsuite-prebuild r --kind 'serial,openmp'
export XOBJECTS_TEST_CONTEXTS='ContextCupy'

# Only run absorber/Everest/FLUKA/Geant4 tests
pytest -n 12 -m black
pytest -n 12 -m everest
pytest -n 12 -m fluka
pytest -n 12 -m geant4

# Combining marks
pytest -n 12 -m "fluka or geant4"

# Run everything except FLUKA/Geant4
pytest -n 12 -m "not fluka and not geant4"

# Skip very long tests
pytest -n 12 -m "not longtest"

# Run other xcoll tests
pytest -n 12 -m xcother

# Run xaux tests
pytest -n 12 -m xaux

# Run with ipdb
pytest --pdb --pdbcls=IPython.terminal.debugger:Pdb

# Test memory profiling

Memory profiling is enabled by default (install the `tests` extra, which
includes `psutil`). If `psutil` is unavailable, profiling is automatically
disabled without affecting the tests. It measures the worker process's
resident set size (RSS) across fixture setup,
test execution and fixture teardown, and adds sortable columns to the HTML
report. The terminal summary ranks peak increases and retained increases.

```sh
pytest -n 12 --memory=10 --memory-min=50
pytest -n 4 --memory=0 --memory-min=0 --memory-interval=0.01
pytest -n 12 --no-memory
```

`--memory=0` shows all matching tests, `--memory-min` is in MiB, and
`--memory-interval` is in seconds (default: 0.02). Use `--no-memory` when
measuring execution time without profiling overhead.

Memory increase is peak minus initial RSS; retained memory is final minus
initial RSS (and can be negative). RSS includes native allocations but not child
processes, and is not the same as macOS's application memory footprint. Peaks
are sampled estimates; on Linux and macOS a new process-lifetime RSS peak also
contributes to the current test's peak. Short allocations below a previous
lifetime peak can still be missed, especially if the sampler cannot run while
native code holds the GIL. Shared/session fixture setup and teardown are
attributed to the tests that trigger them. Retained memory is not proof of a leak.

Optional cleanup between tests:

```sh
pytest -n 12 --memory-gc
pytest -n 12 --memory-trim
```

`--memory-gc` forces a full Python garbage collection. `--memory-trim`
implies garbage collection and also requests native allocator cleanup
(`malloc_trim(0)` on glibc/Linux or `malloc_zone_pressure_relief` on macOS).
If the native API is unavailable, it falls back to garbage collection alone.
Both options are off by default and inactive with `--no-memory` or without
`psutil`. Cleanup runs after the teardown report has been timed and after
memory sampling has stopped. The reported test durations and memory metrics
exclude the cleanup itself; total wall-clock time and subsequent test
performance can still change. Expanded HTML details show memory after cleanup
and memory recovered (final RSS minus RSS after cleanup). Neither operation
guarantees that all unused memory is released, and live objects and caches
are not forcibly freed.
