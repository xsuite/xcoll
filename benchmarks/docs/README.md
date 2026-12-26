# Benchmarks

We use [pytest-benchmark](https://pytest-benchmark.readthedocs.io/) to measure the performance of our code while developing, and to keep track of how it evolves over time. We also store physical observables, such that we can check that a change in performance does not come at the expense of the physics.

## Quick start

Assuming you have a working Xcoll installation (typically your local checkout in editable mode), install pytest-benchmark in the same environment:

```bash
pip install pytest-benchmark
cd benchmarks
pytest -m quick                # A quick check while developing
```

Alternatively, from the repository root, use `pip install -e '.[benchmarks]'` to install Xcoll and the benchmark dependencies.

Some useful commands (always from the `benchmarks` folder):

```bash
pytest                         # All benchmark suites
pytest xcoll                   # Only the Xcoll suite
pytest -m "not fluka and not geant4 and not gpu"  # All ordinary CPU benchmarks
pytest -m full                 # Only the expensive CPU cases (not the full suite!)
pytest -m fluka                # FLUKA benchmarks
pytest -m geant4               # Geant4/BDSIM benchmarks
pytest -m gpu                  # GPU benchmarks
pytest -k crystal              # Only cases with "crystal" in their name
pytest --collect-only -q       # List the benchmark cases
```

The results are saved automatically in `results/`. You can simply run the benchmarks again after changing your code and compare the two runs:

```bash
python -m perf.results list
python -m perf.results compare 2 1   # Second most recent vs most recent
```

The [online dashboard](https://xsuite.github.io/xcoll/) shows the automated runs.

**Note:** do not use pytest-xdist (`-n` or `--tx`) for benchmarks. We run the benchmark cases one at a time, to avoid interference between them. When measuring a small change, try to use the same machine, Python environment, compiler, and Xsuite versions. Close other heavy applications, and avoid changing the benchmark parameters between the two measurements.

## How it works

| Location | Contents |
| --- | --- |
| [xcoll/](../xcoll/) | Xcoll benchmark cases, physics helpers, engine setup, and [comparison configuration](../xcoll/metrics.toml) |
| [perf/](../perf/) | Shared pytest hooks, provenance, result storage, and terminal comparison tools |
| [pytest.ini](../pytest.ini), [conftest.py](../conftest.py) | Discovery and shared hook registration |
| [tests/](../tests/) | Infrastructure regression tests |
| [Workflow YAML](../../.github/workflows/) | Triggers, runner selection, permissions, artefacts, and step ordering |
| [Workflow scripts](../../.github/scripts/) and [CI Python helpers](../../.github/ci/) | Environment setup and cleanup, PR orchestration, and history publication |
| [Dashboard](../../.github/dashboard/) | HTML generator, its live HTML template, and historical date maintenance |

Pytest-benchmark runs the measurements and writes its native JSON to `benchmarks/results/`. The Xcoll fixture in `xcoll/conftest.py` preserves historical case IDs such as `bench_everest.py::bench_collimator_cfc_hit_1M` across the directory move.

### Adding a benchmark

Add a `bench_*` function in a `xcoll/bench_*.py` file. The discovery rules, marks, and pytest-benchmark options live in `benchmarks/pytest.ini`. Run `pytest --markers` from `benchmarks/` to list the available selections. Use a meaningful name, and give related cases the same group (e.g. `@pytest.mark.benchmark(group='Everest | tracking')`). Use `quick` for cases that are useful while developing, `full` for more expensive cases, and the appropriate engine or GPU marks for optional functionality.

As an example, using prepared `line` and `particles` fixtures:

```python
import numpy as np
import pytest

@pytest.mark.quick
@pytest.mark.benchmark(group='Tracking')
def bench_tracking(benchmark, line, particles):
    line.build_tracker()
    line.track(particles.copy(), num_turns=1)  # Warm-up, including compilation

    def setup():
        return (particles.copy(),), {}

    def track(p):
        line.track(p, num_turns=1)
        return p

    result = benchmark.pedantic(track, setup=setup, rounds=5)
    benchmark.extra_info.update(
        protocol=1, particles=len(particles.x), turns=1,
        lost_fraction=float(np.mean(result.state <= 0)),
    )
```

Here we measure tracking, not copying particles or compiling the kernel. If the purpose of a benchmark is to measure construction or compilation, then of course that belongs inside the timed section! The example assumes a fully populated particle array without secondaries; otherwise see the primary-ID diagnostic in `perf/particle_metrics.py`.

A few things to keep in mind:

- Write generated files (plots, input files, logs, etc.) to `tmp_path`, `results/`, or another Git-ignored location. Do not create or modify non-ignored files during a benchmark: the Git provenance safeguard will reject the run.
- Reset mutable state between rounds (particles, counters, RNG state where appropriate). Record the seeds for stochastic tracking.
- Record workload and physics diagnostics in `benchmark.extra_info`. Increase `protocol` when the workload or timed operation changes, so old measurements are not compared as if they were identical.
- Optional engines can skip when unavailable. If a configured engine fails to start or track, the benchmark should fail. Engine start-up and interface compilation are outside the tracking measurement.

### Defining compatibility and physics checks

`xcoll/metrics.toml` is the project-specific configuration. The `comparison.workload_fields` list defines which entries in `extra_info` describe the workload (number of particles, turns, geometry, seeds, protocol, etc.). An explicit `extra_info['workload']` dictionary can also be used. For like-for-like timing comparisons we additionally require the same recorded machine identity.

For input fingerprints, keep both `<input>_sha256` (raw file provenance) and `<input>_semantic_sha256` (canonical input content), plus `semantic_hash_version`. Semantic hashes determine equivalence only when both records have the same explicit version; otherwise use raw hashes. `comparison.raw_hash_aliases` records explicitly reviewed equivalent historical raw fingerprints. Unknown different raw hashes remain incompatible. The versioned `xcoll/input_hashes.py` parses LHC inputs independently of the loaders under test, preserving mapping and list order, YAML anchors and merge structure, and normalising only literal top-level emittance spelling. Unversioned historical semantic hashes are not used to establish equivalence.

Everest LHC physics snapshots use the same fingerprints, with raw `hashes` and `semantic_hashes` dictionaries keyed by filename and a `semantic_hash_version`. The physical workload version, initial-particle digest and all other physical inputs remain strict. If semantic hashes are missing or versions differ, identical raw hashes are required. A matching semantic fingerprint with different raw hashes is reported as informational, never a change to the archived provenance. Existing snapshots remain readable; backfill fingerprints using the original input bytes from their recorded generation commit rather than regenerating physics.

A paired PR or explicit same-machine set comparison shows valid timing ratios even when workloads differ. These are marked as informational (†) and excluded from like-for-like slowdown/speed-up counts. Automatic history references still require equivalent workloads. Physics checks remain `INCOMPATIBLE` for genuinely different inputs, and list the changed fields.

The `[observables.*]` sections define which physical quantities to compare and their tolerances. For instance:

```toml
[observables.lost_fraction]
source = 'lost_fraction'
absolute_tolerance = 0.01
binomial_sigmas = 4
trials_field = 'particles'
```

For a lost fraction we allow a statistical fluctuation (here up to four binomial standard deviations), or the absolute tolerance, whichever is larger. Other quantities can use absolute and relative tolerances, or be normalised by another field (e.g. losses per particle). See the existing `metrics.toml` for examples. The comparison tools do not need to know what a collimator or particle is.

The physical diagnostics are a screening of selected scalar observables, not a substitute for our physics tests. Missing quantities are not considered agreement. The statuses distinguish an actual change (`CHANGED`) from an incompatible workload (`INCOMPATIBLE`), missing observables (`UNVERIFIED`), no available reference (`NOT_CHECKED`), a first scheduled measurement (`BASELINE`), and agreement within tolerance (`OK`).

### Local results and comparisons

`conftest.py` adds provenance to the native pytest-benchmark output: Xsuite and external-engine versions, machine identity, testbed, and compiler information. The result itself contains the timing samples and the Git revision. Use `BENCHMARK_MACHINE_NAME` if you want to give your machine an explicit stable name.

Benchmark sessions that save results check the Git checkout at the beginning and immediately before saving. Uncommitted changes are allowed, but the commit, branch, staged and unstaged changes, and non-ignored untracked files (including their contents) must remain unchanged throughout the run. Do not edit, commit, or switch branches while benchmarks are running. Keep generated output in `results/`, another Git-ignored directory, or a temporary directory outside the checkout. An unchanged dirty tree is allowed for local development; commit hashes alone do not identify its changes. The check compares two snapshots, so changes made and reverted in between are not detected. Use an isolated checkout for reproducible runs.

The trusted history publisher also checks that the JSON's commit matches the commit recorded by the workflow before writing a permanent history record.

From `benchmarks/`:

```bash
python -m perf.results list
python -m perf.results tag 1 before-change
# Make a change and run the benchmark again
python -m perf.results tag 1 after-change
python -m perf.results compare before-change after-change
python -m perf.results untag before-change
```

The numbers refer to the listing (1 is the newest). Tags are local aliases in `results/.labels`, not Git tags; the JSON files are not renamed. Older files are archived automatically before pytest-benchmark reaches its four-digit file-number limit. To archive manually, use `python -m perf.results archive --force`.

The `compare` command runs pytest-benchmark's timing comparison and then the physics comparison. You can also use the standard pytest-benchmark CLI directly, or run just the physics check on two JSON files:

```bash
python -m perf.compare_physics old.json new.json
```

For a local HTML report, run `python ../.github/dashboard/report.py` from `benchmarks/` and open `results/dashboard.html`. Filter by branch, timeframe, or benchmark name; click a benchmark for its absolute runtimes, or use the comparison view to select two sets of measurements. The heatmap reference is selectable:

- **Previous scheduled (default):** the latest earlier compatible scheduled measurement, even outside the selected timeframe. Manual runs do not replace this reference. For local results without scheduled history, use the previous compatible measurement.
- **First, average, median:** use the compatible measurements in the selected timeframe, separately for each workload and machine. Average and median operate on the individual run medians.

Heatmap colours show changes in median runtime on a fixed logarithmic ratio scale: teal for faster, rust/red for slower, and neutral within ±3%. The strongest colours correspond to a fourfold speed-up (−75%) or slowdown (+300%); a white cross marks cells at or beyond these limits. Hover for the exact percentage, including changes outside the colour scale. The red corner separately flags a physics change.

The `vs first` column and absolute-runtime plot show longer-term evolution.

## Automated benchmarks and publication

The workflows are in `.github/workflows/`. There are three types of measurement:

| Workflow | What it runs | Where |
|---|---|---|
| `xcoll-performance.yml` | Full ordinary CPU suite daily (03:17 UTC); manual quick or full | Dedicated CERN VM for main; GitHub-hosted for other refs |
| `xcoll-performance-fluka.yml` | FLUKA daily (05:37 UTC) or manual | CERN VM |
| `xcoll-performance-geant4.yml` | Geant4/BDSIM daily (08:57 UTC) or manual | CERN VM |
| `xcoll-performance-pr.yml` | Full CPU main vs PR, sequentially on the same machine | GitHub-hosted |

GitHub schedules in UTC by default, and can start late. The CERN jobs share the same concurrency group, with a queue, to ensure that two benchmarks never run on the VM at the same time. The runner is restricted to reviewed main code. See [RUNNERS.md](RUNNERS.md) for the installation and security considerations. In particular, do not run arbitrary PR code on a persistent CERN runner.

Each CERN job directs Conda/Mamba, pip, and XDG caches to a run-specific directory under `RUNNER_TEMP`. It removes that directory after environment cleanup. The next CERN job clears cache directories left by interrupted runs. Each reference run creates a disposable Conda environment, installs released Xsuite and the current Xcoll checkout, and prebuilds the selected serial Xsuite kernels. FLUKA and Geant4 also compile their interfaces. The compiler-worker count (`0` for sequential compilation, `2` for two workers) is independent of the serial tracking context. Scheduled runs use `0`; manual runs can choose. The CPU workflow pins Conda GCC/G++ 16.2. We save the compiler and dependency versions and remove the environment afterwards. Released dependencies can change between days.

For FLUKA the machine needs a working installation (including system `tree` and `gfortran`), with the repository Actions variables `XCOLL_FLUKA_ROOT`, `XCOLL_FLUKA_SERVER`, `XCOLL_FLUKAIO_LIB`, `XCOLL_LINEBUILDER_ROOT`, and optionally `XCOLL_FLUKA_FEDB` pointing to the relevant paths. Geant4/BDSIM is installed in its Conda environment. The environment scripts in `.github/scripts/` specify the packages for each profile.

For PRs targeting main, we run the PR base revision first, then the PR merge commit on the **same** GitHub-hosted machine, in separate environments with shared dependency constraints and fresh kernels. This gives a direct performance comparison, unlike comparing to the CERN VM. The job summary and artefact contain timing changes and physics comparisons against both the paired main result and the scheduled CPU reference. New commits cancel older runs; draft PRs and `release/` PRs are skipped. Benchmark failures fail the job, while physics comparison flags are informational.

Successful paired comparisons are also saved under `pr-runs/<PR number>/` on `benchmark-results` and shown in the **Pull Requests** tab of the online dashboard. Open and closed/merged PRs are grouped separately, with unknown status retained if GitHub metadata is unavailable. Select a PR and a workflow run to inspect its saved comparison, including the workload parameters and physical observables. The results are frozen as measured: revisiting an old PR does not compare it again against today's physics baseline. The dashboard can recover previously suppressed timing ratios from the saved medians without changing the record or its physics checks. PR states are refreshed on dashboard deployment. The PR runner remains read-only; a separate, trusted `workflow_run` publisher validates the artefact, writes the compact record, and updates the website. The raw timing samples remain available only in the 90-day Actions artefact.

### Compiler experiment

The manually triggered [Xcoll compiler experiment](../../.github/workflows/xcoll-compiler-experiment.yml)
uses the same exclusive CERN runner and uploads an
Actions artefact (30-day retention). It never publishes to benchmark history.
The `original` mode compares system GCC with Conda GCC 16.2 (default
activation flags, stripped flags, and native architecture tuning).

The `follow-up` mode compares six configurations:

| Configuration | Compiler | Explicit optimisation |
| --- | --- | --- |
| `system` | System GCC | Xobjects default (-O3) |
| `conda-gcc14` | Conda GCC 14 | -O3 |
| `conda-gcc15` | Conda GCC 15 | -O3 |
| `conda-no-flags` | Conda GCC 16.2 | -O3 (reference) |
| `conda-gcc16-O2` | Conda GCC 16.2 | -O2 |
| `conda-gcc16-no-math-errno` | Conda GCC 16.2 | -O3 -fno-math-errno |

All six remove the Conda activation flags. GCC 14 and 15 have separate
compiler-only prefixes, while Python and the installed Xsuite releases are
shared. The compiler wrappers apply the diagnostic flags after Xobjects'
own flags. Compiler builds remain sequential, and timed sessions alternate
between forward and reverse configuration order. The follow-up measures
only CFC block, CFC collimator hit, silicon crystal channelling, and CFC
collimator miss (control). Use the same `xsuite_version` as the earlier
experiment if possible.

In the artefact, `summary.csv` contains median runtimes and speed-ups relative
to the mode's reference configuration. `physics-differences.txt` reports
differences in the recorded observables and the configured physics screening;
this is not a particle-by-particle physics validation. The raw JSON contains
individual timing rounds. Each configuration also records full compiler
commands, build time, binary hashes, and hashes of the generated C sources.
In follow-up mode, compiler defaults and linked libraries are also logged,
and the script rejects compilation through its wrappers during measurements
and checks that the prebuilt binary cache remains unchanged. Inspect
`source-comparison.txt` for unexpected differences in generated inputs before
attributing any performance changes to the toolchain. Different Conda
toolchains can still have different implicit compiler defaults and sysroots.
The `-fno-math-errno` option is diagnostic only; it changes the requirement
for libm calls to set errno. No production compiler flags are changed.

### What is stored, and what is the baseline?

There are two levels of storage:

- GitHub Actions artefacts contain the detailed pytest-benchmark JSON and the dependency manifests (90 days). This also applies to PRs.
- The `benchmark-results` branch contains permanent, compact JSON records under `runs/`, frozen PR comparisons under `pr-runs/<PR number>/`, and compressed rolling physics snapshots under `baselines/<physical-host>/`. These are written by the separate publication jobs, not by the benchmark runner. Individual timing samples and unnecessary bulky diagnostics are omitted from the permanent records.

Only the scheduled full CPU, FLUKA, and Geant4 runs replace their respective physics snapshots. The first successful run establishes a reference, and the next is compared to it before updating it. Published manual runs read the latest scheduled snapshot (quick CPU uses the full CPU reference), but do not modify it. The PR comparison reads the CPU snapshot too. The snapshots contain configured observables and workload information, not particle arrays. This is a rolling reference, not an immutable scientific validation target: an intentional physics change will also become the next scheduled reference.

Manual reference, FLUKA, and Geant4 runs upload their detailed artefacts but do not publish to permanent history by default. Enable the `publish_history` checkbox when dispatching a run to publish its compact record, compare to the scheduled physics snapshot, and redeploy the dashboard. Scheduled runs always publish on success (external engines must have measurements).

The website is regenerated from **all** permanent records. Scheduled profiles share one column only for the same host, UTC day, branch, tested commit, Xcoll release, and recorded common dependency versions (latest successful run per profile and configuration). Different configurations get separate columns, even on the same day. Engine-specific versions (FLUKA, LineBuilder, FlukaIO, Geant4, BDSIM) are retained per component rather than used to split compatible profiles. Published manual runs remain separate. Contributing revisions, timestamps, and versions are retained. History writes and deployments have separate concurrency queues. `xcoll-performance-publish.yml` is shared by the external engines; `xcoll-performance-dashboard.yml` deploys the existing history without running benchmarks. Pages must use **GitHub Actions** as its publishing source.

## Porting this to another Xsuite package

Use the maintained implementation as the starting point. The former `benchmarks/templates/xcoll-performance-cern.yml` was an inactive copy of an earlier Xcoll workflow. The live workflow and the scripts it calls are the reference for a port.

1. To add a suite here, create a sibling such as `benchmarks/xtrack/` with its own `bench_*.py` files and `metrics.toml`. Leave the suite directory without an `__init__.py` so running from `benchmarks/` can still import the installed Xsuite package. Use distinct benchmark module filenames across suites. Pytest discovers the directory automatically, and `pytest xtrack` selects it. New suites keep their directory prefix in saved case IDs.
2. To port this layout to another repository, copy `perf/`, `conftest.py`, and `pytest.ini` alongside the new suite. The default comparison configuration is `benchmarks/<project.name>/metrics.toml`, using the project name in `pyproject.toml`. For another suite in the same repository, pass its file to `perf.compare_physics --config`.
3. For automation, start from [the CPU reference workflow](../../.github/workflows/xcoll-performance.yml) and its [scripts](../../.github/scripts/). Adapt the repository guard, runner group and labels, shared concurrency group, physical host, dependency setup, kernel selection, and marker expressions.
4. To keep permanent history, adapt the [publisher helpers](../../.github/ci/) and the imports of the target package's comparison code. For a website, copy [the dashboard directory](../../.github/dashboard/) including `dashboard.html`, which the generator reads at runtime. Adapt the Xcoll profile grouping, repository links, and baseline selection.
5. Configure the target repository's history branch and Pages publisher if needed. Start with a manual measurement and check its artefact before enabling publication or schedules.

Finally, keep the infrastructure tests. These check the storage, metadata, comparison, dashboard, and workflow logic without needing an external physics engine. Adapt the tests that refer to Xcoll-specific cases or workflow names. To run them (PyYAML is needed for the workflow tests; Node.js is optional for the JavaScript policy test):

```bash
pip install pytest pyyaml
cd benchmarks/tests
python -m pytest
```

The separate `benchmarks/tests/pytest.ini` makes pytest collect `test_*`, not `bench_*`. This tests the infrastructure, not the performance of Xcoll.
