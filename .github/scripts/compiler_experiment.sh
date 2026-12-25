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
  --xsuite VERSION Optional exact Xsuite release; otherwise resolve latest once
  --exclusive     Confirm exclusive use of the VM. Required for direct execution.
Results are local JSON and compiler logs; no history publication or git pushes.
EOF
}
repo=$PWD
conda=/home/xcollrunner/miniforge3/bin/conda
repeats=2
xsuite_version=""
output=""
exclusive=0
while (($#)); do
    case "$1" in
        --repo) repo=$2; shift 2;;
        --conda) conda=$2; shift 2;;
        --repeats) repeats=$2; shift 2;;
        --xsuite) xsuite_version=$2; shift 2;;
        --output) output=$2; shift 2;;
        --exclusive) exclusive=1; shift;;
        -h|--help) usage; exit 0;;
        *) usage >&2; exit 2;;
    esac
done
[[ $exclusive == 1 && -n $output && $repeats =~ ^[1-9][0-9]*$ ]] || { usage >&2; exit 2; }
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
    "$conda" env remove --yes --prefix "$envdir" >/dev/null 2>&1 || true
    rm -rf -- "$scratch"
}
trap cleanup EXIT
trap 'exit 130' INT
trap 'exit 143' TERM
exec > >(tee -a "$output/experiment.log") 2>&1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONNOUSERSITE=1
unset PYTHONPATH || true
export XCOLL_PATH="$scratch/xcoll-state"
export BENCHMARK_TESTBED=cern-compiler-experiment
export BENCHMARK_PHYSICAL_HOST=cern-openstack-xcoll-vm-v1

{
    date -u --iso-8601=seconds
    git -C "$repo" rev-parse HEAD
    uname -a
    lscpu
    /usr/bin/gcc --version
    /usr/bin/g++ --version
    df -h "$scratch"
} > "$output/host.txt"

# One Python/dependency environment for all four configurations. This matches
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
cat > "$scratch/wrappers/cc" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
{ printf '%q ' "$REAL_CC" "$@"; printf '\n'; } >> "$COMPILER_TRACE"
exec "$REAL_CC" "$@"
EOF
cat > "$scratch/wrappers/cxx" <<'EOF'
#!/usr/bin/env bash
set -euo pipefail
{ printf '%q ' "$REAL_CXX" "$@"; printf '\n'; } >> "$COMPILER_TRACE"
exec "$REAL_CXX" "$@"
EOF
chmod +x "$scratch/wrappers/cc" "$scratch/wrappers/cxx"

# Isolate flags in a subshell on each build and timed run. In the native case,
# replace (rather than append after) Conda's generic architecture tuning.
# Xobjects adds its own -O3; the logged compiler invocations are authoritative.
configure() {
    local variant=$1 flag value
    export REAL_CC="$conda_cc" REAL_CXX="$conda_cxx"
    case "$variant" in
        system)
            export REAL_CC=/usr/bin/gcc REAL_CXX=/usr/bin/g++
            unset CFLAGS CPPFLAGS CXXFLAGS LDFLAGS;;
        conda-default) ;;
        conda-no-flags) unset CFLAGS CPPFLAGS CXXFLAGS LDFLAGS;;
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
for variant in "${variants[@]}"; do
    mkdir -p "$output/$variant"
    (
        configure "$variant"
        export COMPILER_TRACE="$output/$variant/compile-commands.log"
        {
            printf 'REAL_CC=%s\nREAL_CXX=%s\n' "$REAL_CC" "$REAL_CXX"
            "$REAL_CC" --version
            "$REAL_CXX" --version
            for flag in "${flag_names[@]}"; do printf '%s=%q\n' "$flag" "${!flag-}"; done
            date -u --iso-8601=seconds
        } > "$output/$variant/config.txt"
        cd "$repo"
        # Same selected serial kernel set as the regular reference workflow.
        python -m benchmarks.perf.prebuild_cpu --skip-tpsa --skip-synrad \
            --n-threads 0 --clear-existing 2>&1 | tee "$output/$variant/prebuild.log"
        cp -a "$cache" "$scratch/kernels/$variant"
        find "$cache" -maxdepth 1 -type f -name '*.so' -print0 | \
            sort -z | xargs -0 -r sha256sum > "$output/$variant/kernel-hashes.txt"
        [[ -s "$output/$variant/kernel-hashes.txt" ]] || { echo 'No compiled kernels' >&2; exit 1; }
    )
done

# Balanced order: alternate forward and reverse to limit thermal/time drift.
# Each session is a new process. Restore exactly that variant's saved kernels.
# Benchmark warmup, setup and sample counts are the normal benchmark protocol.
for ((repeat=1; repeat<=repeats; repeat++)); do
    order=("${variants[@]}")
    if ((repeat % 2 == 0)); then order=(conda-native conda-no-flags conda-default system); fi
    for variant in "${order[@]}"; do
        echo "=== $variant, repetition $repeat, $(date -u --iso-8601=seconds) ==="
        (
            configure "$variant"
            export COMPILER_TRACE="$output/$variant/measurement-$repeat-compiler.log"
            rm -rf -- "$cache"
            cp -a "$scratch/kernels/$variant" "$cache"
            cd "$repo/benchmarks"
            # Include all standalone Everest workloads and two inexpensive
            # controls. Exclude autosave: results belong only to this experiment.
            # Override addopts completely because the normal config autosaves.
            python -m pytest -c pytest.ini -o addopts='' --strict-markers -ra \
                --benchmark-only --benchmark-save-data \
                --benchmark-json="$output/$variant/measurement-$repeat.json" \
                xcoll/bench_everest.py xcoll/bench_geometry.py xcoll/bench_blowup.py \
                2>&1 | tee "$output/$variant/measurement-$repeat.log"
        )
    done
done

# Compare median of session medians; retain individual rounds in raw JSON.
# Emit the physics observables alongside the timings and highlight mismatches.
python - "$output" "$repo" <<'PY'
import csv, json, statistics, sys
from pathlib import Path
sys.path.insert(0, sys.argv[2])
from benchmarks.perf.metrics import load_config, observables
from benchmarks.perf.compare_physics import compare_entry
config = load_config()
root = Path(sys.argv[1])
variants = ('system', 'conda-default', 'conda-no-flags', 'conda-native')
runs = {}
for variant in variants:
    runs[variant] = []
    for path in sorted((root / variant).glob('measurement-*.json')):
        data = json.loads(path.read_text())
        runs[variant].append({b['fullname']: b for b in data['benchmarks']})
    if not runs[variant]:
        raise ValueError(f'No measurements for {variant}')
names = set(runs['conda-default'][0])
assert all(set(session) == names for v in variants for session in runs[v]), 'Benchmark inventories differ'
with (root/'summary.csv').open('w', newline='') as f, (root/'physics-differences.txt').open('w') as physics:
    writer = csv.writer(f)
    writer.writerow(['benchmark', *[f'{v}_seconds' for v in variants],
                     *[f'{v}_speedup_vs_conda_default' for v in variants],
                     'physics_observables_equal', 'physics_screening'])
    for name in sorted(names):
        med = {v: statistics.median(s[name]['stats']['median'] for s in runs[v]) for v in variants}
        obs = {v: [observables(s[name], config) for s in runs[v]] for v in variants}
        same = all(o == obs['conda-default'][0] for v in variants for o in obs[v])
        baseline = runs['conda-default'][0][name]
        checks = [compare_entry(baseline, session[name], config)
                  for v in variants for session in runs[v]]
        screening = ', '.join(sorted({check.status for check in checks}))
        if not same or screening != 'OK':
            physics.write(f'{name}: {json.dumps(obs, sort_keys=True)}\n')
            for check in checks:
                if check.status != 'OK':
                    physics.write(f'  {check.status}: {check.summary} {check.differences}\n')
        writer.writerow([name, *[med[v] for v in variants],
                         *[med['conda-default']/med[v] for v in variants], same, screening])
print(f'Summary: {root / "summary.csv"}')
print(f'Physics differences (exact and tolerance-based screening): {root / "physics-differences.txt"}')
PY
