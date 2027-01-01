#!/usr/bin/env bash
# Controlled, unpublished Xcoll CPU compiler comparison on the CERN VM.
# Run via the dedicated Actions workflow (recommended), or during an EXCLUSIVE
# maintenance window with the runner stopped and no remaining runner jobs.
set -euo pipefail

usage() {
    cat <<'EOF'
Usage: bash .github/scripts/compiler_experiment.sh --exclusive --output DIR [options]
  --repo DIR       Clean, reviewed Xcoll checkout (default: current directory)
  --conda FILE     Conda executable (default: /home/xcollrunner/miniforge3/bin/conda)
  --repeats N      Timed pytest sessions per configuration (default: 2)
  --mode MODE      original (default) or follow-up (GCC versions and flags)
  --xsuite VERSION Optional exact Xsuite release; otherwise resolve latest once
  --exclusive     Confirm exclusive use of the VM. Required for direct execution.
Results are local JSON and compiler logs; no history publication or git pushes.
EOF
}
repo=$PWD
conda=/home/xcollrunner/miniforge3/bin/conda
repeats=2
mode=original
xsuite_version=""
output=""
exclusive=0
while (($#)); do
    case "$1" in
        --repo) repo=$2; shift 2;;
        --conda) conda=$2; shift 2;;
        --repeats) repeats=$2; shift 2;;
        --mode) mode=$2; shift 2;;
        --xsuite) xsuite_version=$2; shift 2;;
        --output) output=$2; shift 2;;
        --exclusive) exclusive=1; shift;;
        -h|--help) usage; exit 0;;
        *) usage >&2; exit 2;;
    esac
done
[[ $exclusive == 1 && -n $output && $repeats =~ ^[1-9][0-9]*$ ]] || { usage >&2; exit 2; }
[[ $mode == original || $mode == follow-up ]] || { usage >&2; exit 2; }
[[ $(uname -s) == Linux ]] || { echo 'Linux VM required' >&2; exit 2; }
repo=$(realpath "$repo")
conda=$(realpath "$conda")
[[ -x $conda ]] || { echo "Missing conda: $conda" >&2; exit 2; }
[[ -z $(git -C "$repo" status --porcelain) ]] || { echo 'Require a clean checkout' >&2; exit 2; }
[[ -f "$repo/benchmarks/perf/prebuild_cpu.py" ]] || { echo 'Missing benchmark harness' >&2; exit 2; }
if grep -q 'time.sleep(10)' "$repo/benchmarks/xcoll/bench_everest.py"; then
    echo 'Apply and commit the CFC debugging-code fix first.' >&2; exit 2
fi
output=$(realpath -m "$output")
case "$output/" in "$repo/"*) echo 'Output must be outside the checkout' >&2; exit 2;; esac
[[ ! -e $output ]] || { echo 'Output directory must not already exist' >&2; exit 2; }
mkdir -p "$output"
scratch=$(mktemp -d "${RUNNER_TEMP:-${TMPDIR:-/tmp}}/xcoll-compiler-experiment.XXXXXXXX")
envdir="$scratch/env"
cleanup() {
    set +e
    # Remove the compiler-only prefixes too, even after a failed build.
    local prefix
    for prefix in "$scratch/gcc14" "$scratch/gcc15" "$envdir"; do
        if [[ -d "$prefix/conda-meta" ]]; then
            "$conda" env remove --yes --prefix "$prefix" >/dev/null 2>&1 || true
        fi
    done
    rm -rf -- "$scratch"
}
trap cleanup EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
exec > >(tee -a "$output/experiment.log") 2>&1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONNOUSERSITE=1
# Keep generated Python-side kernel ordering reproducible.
export PYTHONHASHSEED=0
# For direct invocation, also avoid writing into the runner's shared caches.
export CONDA_PKGS_DIRS="${CONDA_PKGS_DIRS:-$scratch/conda-pkgs}"
export PIP_CACHE_DIR="${PIP_CACHE_DIR:-$scratch/pip-cache}"
export XDG_CACHE_HOME="${XDG_CACHE_HOME:-$scratch/xdg-cache}"
unset PYTHONPATH || true
export XCOLL_PATH="$scratch/xcoll-state"
export BENCHMARK_TESTBED=cern-compiler-experiment
export BENCHMARK_PHYSICAL_HOST=cern-openstack-xcoll-vm-v1

{
    date -u --iso-8601=seconds
    git -C "$repo" rev-parse HEAD
    printf 'mode=%s\n' "$mode"
    uname -a
    lscpu
    /usr/bin/gcc --version
    /usr/bin/g++ --version
    df -h "$scratch"
} > "$output/host.txt"

# One Python/dependency environment for all configurations. This matches
# the current reference workflow's compiler packages. Never modify an existing
# runner environment, checkout, or kernel cache.
"$conda" create --yes --prefix "$envdir" --override-channels --channel conda-forge \
    python=3.12 pip make cmake 'gcc_linux-64=16.2' 'gxx_linux-64=16.2'
set +u
source "$(dirname "$conda")/../etc/profile.d/conda.sh"
conda activate "$envdir"
set -u
python -m pip install --upgrade pip
if [[ -n $xsuite_version ]]; then
    python -m pip install "xsuite==$xsuite_version"
else
    python -m pip install xsuite
fi
python -m pip install -e "$repo[benchmarks]" cython
python -m pip check
python -m pip freeze > "$output/pip-freeze.txt"
"$conda" list --prefix "$envdir" --explicit > "$output/conda-spec.txt"
python --version > "$output/python.txt"

# Retain the activated Conda flags exactly, including linker settings. Both
# GCC variants use the SAME Python interpreter and installed libraries.
conda_cc=$(command -v "${CC:?Conda did not configure CC}")
conda_cxx=$(command -v "${CXX:?Conda did not configure CXX}")
# Older toolchains are installed in independent prefixes, without activation.
# The Python environment and installed Xsuite wheels remain unchanged.
if [[ $mode == follow-up ]]; then
    for major in 14 15; do
        prefix="$scratch/gcc$major"
        "$conda" create --yes --prefix "$prefix" --no-default-packages \
            --override-channels --channel conda-forge \
            "gcc_linux-64=$major" "gxx_linux-64=$major"
        "$conda" list --prefix "$prefix" --explicit > "$output/conda-gcc$major-spec.txt"
        for compiler in gcc g++; do
            executable="$prefix/bin/x86_64-conda-linux-gnu-$compiler"
            [[ -x $executable ]]
            version=$("$executable" -dumpfullversion)
            [[ $version == "$major".* ]] || { echo "Unexpected compiler: $executable $version" >&2; exit 1; }
        done
        df -h "$scratch"
    done
fi
flag_names=(CFLAGS CPPFLAGS CXXFLAGS LDFLAGS)
for flag in "${flag_names[@]}"; do
    printf '%s=%q\n' "$flag" "${!flag-}"
done > "$output/conda-flags.txt"

# The cache must live inside our disposable environment. Do not clear any
# user's installed or global cache. Save/restore the full prebuilt directory
# so no variant accidentally reuses another variant's compiled binaries.
cache=$(python - <<'PY'
from pathlib import Path
import sys
from xsuite.prebuild_kernels import PREBUILT_KERNELS_LOCATION
p = Path(PREBUILT_KERNELS_LOCATION).resolve()
assert p != Path(sys.prefix).resolve() and p.is_relative_to(Path(sys.prefix).resolve()), p
assert p.is_dir(), p
print(p)
PY
)
mkdir -p "$scratch/wrappers" "$scratch/kernels"
# Use the same wrapper for C and C++. It logs the actual arguments after
# Xobjects has added its own optimisation level.
install -m 755 "$repo/.github/scripts/compiler_experiment_wrapper.sh" "$scratch/wrappers/cc"
ln -s cc "$scratch/wrappers/cxx"

# Isolate flags in a subshell on each build and timed run. In the native case,
# replace (rather than append after) Conda's generic architecture tuning.
# Xobjects adds its own -O3; the logged compiler invocations are authoritative.
configure() {
    local variant=$1 flag value
    export REAL_CC="$conda_cc" REAL_CXX="$conda_cxx"
    unset EXPERIMENT_CFLAG SOURCE_TRACE NO_COMPILATION
    case "$variant" in
        system)
            export REAL_CC=/usr/bin/gcc REAL_CXX=/usr/bin/g++
            unset CFLAGS CPPFLAGS CXXFLAGS LDFLAGS;;
        conda-default) ;;
        conda-no-flags) unset CFLAGS CPPFLAGS CXXFLAGS LDFLAGS;;
        conda-gcc14|conda-gcc15)
            local prefix="$scratch/${variant#conda-}"
            export REAL_CC="$prefix/bin/x86_64-conda-linux-gnu-gcc"
            export REAL_CXX="$prefix/bin/x86_64-conda-linux-gnu-g++"
            unset CFLAGS CPPFLAGS CXXFLAGS LDFLAGS;;
        conda-gcc16-O2)
            unset CFLAGS CPPFLAGS CXXFLAGS LDFLAGS
            export EXPERIMENT_CFLAG=-O2;;
        conda-gcc16-no-math-errno)
            unset CFLAGS CPPFLAGS CXXFLAGS LDFLAGS
            export EXPERIMENT_CFLAG=-fno-math-errno;;
        conda-native)
            for flag in CFLAGS CXXFLAGS; do
                value=${!flag-}
                # Standard Conda flags are whitespace-delimited tokens.
                value=$(printf '%s\n' "$value" | sed -E 's/(^|[[:space:]])-m(arch|tune)=[^[:space:]]+//g')
                printf -v "$flag" '%s -march=native -mtune=native' "$value"
                export "$flag"
            done;;
        *) echo "Unknown variant $variant" >&2; exit 2;;
    esac
    export CC="$scratch/wrappers/cc" CXX="$scratch/wrappers/cxx"
    # No inherited prebuild-disable switches or alternative compiler caches.
    unset XSUITE_FORCE_KERNEL_COMPILATION XSUITE_SKIP_KERNEL_BUILD XSUITE_ALLOW_NO_PREBUILT_KERNELS || true
    export TMPDIR="$scratch/tmp-$variant"
    mkdir -p "$TMPDIR"
}
variants=(system conda-default conda-no-flags conda-native)
baseline=conda-default
cases=(xcoll/bench_everest.py xcoll/bench_geometry.py xcoll/bench_blowup.py)
if [[ $mode == follow-up ]]; then
    # Compare versions with the same explicit flags. GCC 16.2 without
    # activation flags is the control for the two optimisation experiments.
    variants=(system conda-gcc14 conda-gcc15 conda-no-flags
              conda-gcc16-O2 conda-gcc16-no-math-errno)
    baseline=conda-no-flags
    cases=(xcoll/bench_everest.py::bench_block_cfc_1M
           xcoll/bench_everest.py::bench_collimator_cfc_hit_1M
           xcoll/bench_everest.py::bench_crystal_silicon_channeling_1M
           xcoll/bench_everest.py::bench_collimator_cfc_miss_1M)
fi
printf '%s\n' "${variants[@]}" > "$output/variants.txt"
for variant in "${variants[@]}"; do
    mkdir -p "$output/$variant"
    (
        configure "$variant"
        export COMPILER_TRACE="$output/$variant/compile-commands.log"
        export SOURCE_TRACE="$output/$variant/compile-source-hashes.txt"
        : > "$SOURCE_TRACE"
        {
            printf 'REAL_CC=%s\nREAL_CXX=%s\n' "$REAL_CC" "$REAL_CXX"
            "$REAL_CC" --version
            "$REAL_CXX" --version
            printf 'EXPERIMENT_CFLAG=%s\n' "${EXPERIMENT_CFLAG-}"
            "$REAL_CC" -dumpmachine
            "$REAL_CC" -print-sysroot
            "$REAL_CC" -print-prog-name=as
            "$REAL_CC" -print-prog-name=ld
            "$REAL_CC" -v 2>&1
            for flag in "${flag_names[@]}" GCC_EXEC_PREFIX COMPILER_PATH LIBRARY_PATH \
                    CPATH C_INCLUDE_PATH CPLUS_INCLUDE_PATH CONDA_BUILD_SYSROOT LD_LIBRARY_PATH; do
                printf '%s=%q\n' "$flag" "${!flag-}"
            done
            date -u --iso-8601=seconds
        } > "$output/$variant/config.txt"
        # Record effective target and optimisation defaults for the stripped
        # variants. The full compile trace is still authoritative.
        if [[ $mode == follow-up ]]; then
            "$REAL_CC" -O3 ${EXPERIMENT_CFLAG:+"$EXPERIMENT_CFLAG"} \
                -Q --help=target --help=optimizers -x c -c /dev/null -o "$TMPDIR/probe.o" \
                > "$output/$variant/compiler-options.txt" 2>&1
        fi
        cd "$repo"
        # Same selected serial kernel set as the regular reference workflow.
        start=$SECONDS
        python -m benchmarks.perf.prebuild_cpu --skip-tpsa --skip-synrad \
            --n-threads 0 --clear-existing 2>&1 | tee "$output/$variant/prebuild.log"
        printf '%s\n' "$((SECONDS - start))" > "$output/$variant/build-seconds.txt"
        cp -a "$cache" "$scratch/kernels/$variant"
        find "$cache" -maxdepth 1 -type f -name '*.so' -print0 | \
            sort -z | xargs -0 -r sha256sum > "$output/$variant/kernel-hashes.txt"
        [[ -s "$output/$variant/kernel-hashes.txt" ]] || { echo 'No compiled kernels' >&2; exit 1; }
        if [[ $mode == follow-up ]]; then
            [[ -s "$SOURCE_TRACE" ]] || { echo 'No compiler source fingerprints' >&2; exit 1; }
            # Show text/data sizes and dynamically linked runtime libraries.
            for kernel in "$cache"/*.so; do
                echo "=== $(basename "$kernel") ==="
                if command -v size >/dev/null; then size "$kernel"; fi
                ldd "$kernel"
            done > "$output/$variant/kernel-binaries.txt"
        fi
    )
done

# Balanced order: alternate forward and reverse to limit thermal/time drift.
# Each session is a new process. Restore exactly that variant's saved kernels.
# Benchmark warmup, setup and sample counts are the normal benchmark protocol.
for ((repeat=1; repeat<=repeats; repeat++)); do
    order=("${variants[@]}")
    if ((repeat % 2 == 0)); then
        order=()
        for ((i=${#variants[@]}-1; i>=0; i--)); do order+=("${variants[i]}"); done
    fi
    for variant in "${order[@]}"; do
        echo "=== $variant, repetition $repeat, $(date -u --iso-8601=seconds) ==="
        (
            configure "$variant"
            export COMPILER_TRACE="$output/$variant/measurement-$repeat-compiler.log"
            if [[ $mode == follow-up ]]; then
                export NO_COMPILATION=1
            fi
            rm -rf -- "$cache"
            cp -a "$scratch/kernels/$variant" "$cache"
            cd "$repo/benchmarks"
            # Exclude autosave: results belong only to this experiment.
            # Override addopts completely because the normal config autosaves.
            python -m pytest -c pytest.ini -o addopts='' --strict-markers -ra \
                --benchmark-only --benchmark-save-data \
                --benchmark-json="$output/$variant/measurement-$repeat.json" \
                "${cases[@]}" \
                2>&1 | tee "$output/$variant/measurement-$repeat.log"
            if [[ $mode == follow-up ]]; then
                # Detect attempted compilation even if a caller caught the
                # wrapper error. The metadata probe writes one trailing space.
                if [[ -f $COMPILER_TRACE ]] && grep -qvE ' --version $' "$COMPILER_TRACE"; then
                    echo 'Unexpected compiler invocation during measurements' >&2
                    exit 1
                fi
                # Reject a changed prebuilt cache, even if a compiler call
                # bypassed our wrappers.
                find "$cache" -maxdepth 1 -type f -name '*.so' -print0 | \
                    sort -z | xargs -0 -r sha256sum > "$TMPDIR/measured-kernel-hashes.txt"
                diff -u "$output/$variant/kernel-hashes.txt" "$TMPDIR/measured-kernel-hashes.txt"
            fi
        )
    done
done

# Compare median of session medians; retain individual rounds in raw JSON.
# Emit the physics observables alongside the timings and highlight mismatches.
python - "$output" "$repo" "$baseline" "$repeats" "${variants[@]}" <<'PY'
import csv, json, statistics, sys
from pathlib import Path
sys.path.insert(0, sys.argv[2])
from benchmarks.perf.metrics import load_config, observables
from benchmarks.perf.compare_physics import compare_entry
config = load_config()
root = Path(sys.argv[1])
baseline = sys.argv[3]
repeats = int(sys.argv[4])
variants = sys.argv[5:]
runs = {}
for variant in variants:
    runs[variant] = []
    for path in sorted((root / variant).glob('measurement-*.json')):
        data = json.loads(path.read_text())
        runs[variant].append({b['fullname']: b for b in data['benchmarks']})
    if len(runs[variant]) != repeats:
        raise ValueError(f'Expected {repeats} measurements for {variant}')
names = set(runs[baseline][0])
assert names, 'No measured benchmarks'
if baseline == 'conda-no-flags':
    expected = {
        'bench_block_cfc_1M', 'bench_collimator_cfc_hit_1M',
        'bench_crystal_silicon_channeling_1M', 'bench_collimator_cfc_miss_1M',
    }
    assert {name.rsplit('::', 1)[-1] for name in names} == expected, 'Missing follow-up benchmark'
assert all(set(session) == names for v in variants for session in runs[v]), 'Benchmark inventories differ'
with (root/'summary.csv').open('w', newline='') as f, (root/'physics-differences.txt').open('w') as physics:
    writer = csv.writer(f)
    writer.writerow(['benchmark', *[f'{v}_seconds' for v in variants],
                     *[f'{v}_speedup_vs_{baseline.replace("-", "_")}' for v in variants],
                     'physics_observables_equal', 'physics_screening'])
    for name in sorted(names):
        med = {v: statistics.median(s[name]['stats']['median'] for s in runs[v]) for v in variants}
        obs = {v: [observables(s[name], config) for s in runs[v]] for v in variants}
        same = all(o == obs[baseline][0] for v in variants for o in obs[v])
        reference = runs[baseline][0][name]
        checks = [compare_entry(reference, session[name], config)
                  for v in variants for session in runs[v]]
        screening = ', '.join(sorted({check.status for check in checks}))
        if not same or screening != 'OK':
            physics.write(f'{name}: {json.dumps(obs, sort_keys=True)}\n')
            for check in checks:
                if check.status != 'OK':
                    physics.write(f'  {check.status}: {check.summary} {check.differences}\n')
        writer.writerow([name, *[med[v] for v in variants],
                         *[med[baseline]/med[v] for v in variants], same, screening])
# Compare the multiset of source hashes, ignoring temporary file paths.
# A difference may be generated module naming; inspect before attributing
# timing changes solely to the compiler.
def source_hashes(variant):
    return sorted(line.split()[0] for line in
                  (root / variant / 'compile-source-hashes.txt').read_text().splitlines())

reference_hashes = source_hashes(baseline)
with (root / 'source-comparison.txt').open('w') as f:
    for variant in variants:
        hashes = source_hashes(variant)
        status = ('MATCH' if hashes and hashes == reference_hashes else 'CHECK')
        f.write(f'{variant}: {status} ({len(hashes)} sources) vs {baseline}\n')
print(f'Summary: {root / "summary.csv"}')
print(f'Physics differences (exact and tolerance-based screening): {root / "physics-differences.txt"}')
PY
