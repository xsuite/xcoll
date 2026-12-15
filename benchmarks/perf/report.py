"""Build a self-contained, chronological benchmark dashboard from JSON results.

From the benchmarks directory:
    python -m perf.report results -o results/dashboard.html

The input may be a JSON file, a directory, or a list of paths. Paths are
resolved from the invoking directory; project defaults live in perf.paths.

Normal/local reports retain one column per JSON file. ``--online`` merges
scheduled full/FLUKA/Geant4/BDSIM runs from the same physical CERN VM and UTC day
only when their tested revision, release, and common dependency versions match.
Each component retains its own revision, timestamp, and dependency versions.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import subprocess
from warnings import warn
from collections import defaultdict
from pathlib import Path

from .compare_physics import compare_documents
from .dependencies import EXTERNAL_NAMES
from .metrics import (load_config, limits, observables, workload,
                      comparison_signature, workload_differences)
from .paths import results_dir
from . import results as result_selection


ONLINE_PROFILES = frozenset({'full', 'fluka', 'geant4', 'bdsim'})


def _files(paths):
    files = []
    for item in paths:
        item = Path(item)
        if item.is_dir():
            files.extend(p for p in item.rglob('*.json') if p.is_file())
        elif item.is_file():
            files.append(item)
        else:
            raise FileNotFoundError(f'No results found at {item}')
    return sorted(set(files))


def _hardware(machine, testbed, physical_host, explicit_name=None):
    cpu = machine.get('cpu') or {}
    processor = (machine.get('processor') or cpu.get('brand_raw') or
                 cpu.get('brand') or 'unknown CPU')
    # Prefer the configured OS computer name captured when the benchmark ran.
    if isinstance(explicit_name, str) and explicit_name.strip():
        return explicit_name.strip()
    if physical_host:
        return physical_host
    if testbed.startswith('cern-openstack-xcoll-'):
        return 'cern-openstack-xcoll-vm-v1'
    # Exclude the volatile network host name: a laptop may move networks.
    return f"{machine.get('system', '?')} | {processor}"


def read_runs(paths, config=None, *, online=False):
    config = config or load_config()
    runs = []
    for path in _files(paths):
        data = json.loads(path.read_text(encoding='utf-8'))
        if not isinstance(data, dict) or not isinstance(data.get('benchmarks'), list):
            # An arbitrary JSON (e.g., another tool's manifest) is not a run.
            continue
        machine = data.get('machine_info') or {}
        ci = data.get('ci') or {}
        commit = data.get('commit_info') or {}
        testbed = data.get('testbed') or 'unlabelled-local'
        physical_host = (ci.get('physical_host') or
                         ('cern-openstack-xcoll-vm-v1' if testbed.startswith('cern-openstack-xcoll-') else ''))
        machine_key = _hardware(machine, testbed, physical_host, data.get('machine_name'))
        sha = ci.get('source_sha') or commit.get('id') or 'unknown'
        branch = ci.get('source_branch') or commit.get('branch') or 'unknown'
        stamp = str(data.get('datetime') or '')
        profile = ci.get('profile') or ''
        # Xcoll release/version is stored by pytest-benchmark's metadata hook.
        release = str(ci.get('release') or (data.get('xsuite_versions') or {}).get('xcoll') or 'unknown')
        entries = []
        for b in data['benchmarks']:
            stats = b.get('stats') or {}
            try:
                median = float(stats['median'])
            except (KeyError, TypeError, ValueError):
                continue
            if not math.isfinite(median) or median <= 0:
                continue
            extra = b.get('extra_info') or {}
            obs = observables(b, config)
            entries.append({
                'name': b.get('fullname') or b.get('name') or 'unnamed',
                'group': b.get('group') or 'Ungrouped',
                'median': median, 'stddev': stats.get('stddev'),
                'rounds': stats.get('rounds'),
                'signature': comparison_signature(workload(b, config), config),
                'observables': obs, 'tolerances': limits(config, obs),
                # Only compact physics status, never detailed particle arrays.
                'physics': extra.get('physics_check'),
                'extra': {k: v for k, v in extra.items() if k not in {'physics', 'raw_physics', 'particle_data'}},
                'sha': sha, 'profile': profile, 'datetime': stamp,
                'compiler': data.get('compiler') or {},
            })
        if entries:
            runs.append({
                'id': f"{ci['run_id']}-{ci.get('run_attempt', '')}" if ci.get('run_id') else path.name,
                'datetime': stamp, 'sha': sha, 'branch': branch,
                'release': release, 'machine': machine_key, 'testbed': testbed,
                'host': '', 'physical_host': physical_host,
                'trigger': ci.get('trigger') or '',
                'versions': data.get('xsuite_versions') or {},
                'profile': profile, 'entries': entries,
                'components': [{'profile': profile, 'sha': sha, 'datetime': stamp,
                                'release': release, 'versions': data.get('xsuite_versions') or {}}],
            })
    runs.sort(key=lambda r: (r['datetime'], r['id']))
    return merge_daily(runs) if online else runs


def _common_versions(run):
    """Comparable Python dependencies; engine-specific versions stay per component."""
    return tuple(sorted((name, version) for name, version in run['versions'].items()
                        if name not in EXTERNAL_NAMES and version is not None))


def merge_daily(runs):
    """Group scheduled CERN profiles only for a matching software configuration."""
    buckets = defaultdict(list)
    singles = []
    for run in runs:
        if (run['trigger'] == 'schedule' and run['profile'] in ONLINE_PROFILES and
                run['physical_host'] and run['branch'] == 'main' and
                len(run['datetime']) >= 10 and run['sha'] != 'unknown'):
            key = (run['datetime'][:10], run['physical_host'], run['branch'],
                   run['sha'], run['release'], _common_versions(run))
            buckets[key].append(run)
        else:
            singles.append(run)
    for (date, host, branch, sha, release, versions), matches in buckets.items():
        # One result per profile and configuration; retain the latest successful retry.
        most_recent = {r['profile']: r for r in sorted(matches, key=lambda r: (r['datetime'], r['id']))}
        chosen = sorted(most_recent.values(), key=lambda r: (r['datetime'], r['profile']))
        entries = []
        components = []
        for r in chosen:
            entries.extend(r['entries'])
            components.extend(r['components'])
        fingerprint = hashlib.sha256(json.dumps([release, versions]).encode('utf-8')).hexdigest()
        singles.append({
            'id': f'daily:{date}:{host}:{branch}:{sha}:{fingerprint}',
            'datetime': max(r['datetime'] for r in chosen),
            'sha': sha, 'branch': branch, 'release': release,
            'machine': chosen[-1]['machine'], 'testbed': 'cern-daily',
            'host': '', 'physical_host': host, 'trigger': 'schedule',
            'versions': dict(versions), 'profile': 'daily',
            'components': components, 'entries': entries,
        })
    return sorted(singles, key=lambda r: (r['datetime'], r['id']))


def read_pr_records(paths):
    """Read compact PR comparisons from the permanent history branch."""
    if paths is None or not Path(paths).exists():
        return []
    records = []
    for path in _files([paths]):
        obj = json.loads(path.read_text(encoding='utf-8'))
        if obj.get('schema') != 1 or not isinstance(obj.get('rows'), list):
            continue
        records.append(obj)
    return sorted(records, key=lambda r: (r['datetime'], r['run_id'], r['attempt']))


def prepare_pr_records(records, config):
    """Recover suppressed timing ratios for display, not in immutable history.

    Do not rerun or relabel historical physics checks. For legacy timing rows
    report the current workload assessment separately from the saved status.
    """
    prepared = []
    for record in records:
        if record.get('kind') == 'physics':
            prepared.append(record)
            continue
        rows = []
        for original in record['rows']:
            row = dict(original)
            a, b = row.get('base_workload'), row.get('candidate_workload')
            if a is not None and b is not None:
                row['workload_differences'] = list(workload_differences(a, b, config))
            left, right = row.get('base'), row.get('candidate')
            if (row.get('delta') is None and row.get('timing_status') == 'Incompatible workload'
                    and all(isinstance(v, (int, float)) and not isinstance(v, bool)
                            and math.isfinite(v) and v > 0 for v in (left, right))):
                row['saved_timing_status'] = row['timing_status']
                row['delta'] = 100 * (right / left - 1)
            # Reassess historical timing classifications with the current
            # fingerprint policy, without rewriting the archived records.
            if (a is not None and b is not None and row.get('delta') is not None
                    and row.get('timing_status') in ('Comparable', 'Incompatible workload')):
                status = ('Incompatible workload' if row['workload_differences'] else
                          'Equivalent workload (recovered)' if row['timing_status'] == 'Incompatible workload'
                          else 'Comparable')
                if status != row['timing_status']:
                    row.setdefault('saved_timing_status', row['timing_status'])
                    row['timing_status'] = status
            rows.append(row)
        prepared.append({**record, 'rows': rows})
    return prepared


def add_pr_titles(records):
    """Enrich dashboard records with current PR titles and states from GitHub."""
    numbers = sorted({r['pr'] for r in records})
    metadata = {}
    for number in numbers:
        try:
            result = subprocess.run(
                ['gh', 'api', f'repos/xsuite/xcoll/pulls/{number}', '--jq',
                 '{title, state, merged}'],
                check=True, capture_output=True, text=True, timeout=10)
            pr = json.loads(result.stdout)
            state = 'merged' if pr.get('merged') else pr.get('state')
            metadata[number] = {'title': pr.get('title') or '',
                                'pr_state': state if state in ('open', 'closed', 'merged') else 'unknown'}
        except (OSError, subprocess.SubprocessError, ValueError) as err:
            warn(f'Could not fetch metadata for PR #{number}: {err}', stacklevel=2)
            # A missing gh executable cannot be fixed by retrying other PRs.
            if isinstance(err, FileNotFoundError):
                break
    return [{**record, **metadata.get(record['pr'], {'title': '', 'pr_state': 'unknown'})}
            for record in records]


def local_comparison_runs(paths, config):
    """Compare two local JSON runs without modifying their saved data.

    The later run is always the candidate, regardless of the order in which
    run numbers or tags were entered. Keep dashboard chronology meaningful.
    """
    files = _files(paths)
    if len(files) != 2:
        raise ValueError('A local comparison requires exactly two distinct result files')
    pair = []
    for path in files:
        runs = read_runs([path], config=config)
        if len(runs) != 1:
            raise ValueError(f'Not a valid benchmark run: {path}')
        pair.append((runs[0], json.loads(path.read_text(encoding='utf-8'))))
    pair.sort(key=lambda item: (item[0]['datetime'], item[0]['id']))
    (baseline, before), (candidate, after) = pair
    checks = {r.name: r for r in compare_documents(before, after, config)}
    for entry in candidate['entries']:
        check = checks.get(entry['name'])
        if check is not None:
            entry['physics'] = {'status': check.status, 'summary': check.summary,
                                'details': list(check.differences)}
    return [baseline, candidate]


def create_dashboard(paths, output, config=None, *, online=False, pr_runs=None,
                     local_compare=False, fetch_pr_titles=False):
    config = config or load_config()
    runs = (local_comparison_runs(paths, config) if local_compare
            else read_runs(paths, config=config, online=online))
    if not runs:
        raise ValueError('No valid benchmark results found')
    template = (Path(__file__).resolve().parent / 'templates' / 'dashboard.html').read_text(encoding='utf-8')
    # Only insert JSON in JS source, never raw HTML. Escaping '<' prevents
    # values such as '</script>' in benchmark extra_info closing the script.
    serialized = json.dumps(runs, ensure_ascii=True, separators=(',', ':')).replace('<', '\\u003c')
    html = template.replace('/*__BENCHMARK_DATA__*/null', serialized)
    pr_records = prepare_pr_records(read_pr_records(pr_runs), config)
    if fetch_pr_titles:
        pr_records = add_pr_titles(pr_records)
    pr_data = json.dumps(pr_records, ensure_ascii=True,
                         separators=(',', ':')).replace('<', '\\u003c')
    html = html.replace('/*__PR_DATA__*/null', pr_data)
    if '/*__BENCHMARK_DATA__*/null' in html or '/*__PR_DATA__*/null' in html:
        raise RuntimeError('Dashboard template missing a data placeholder')
    output = Path(output)
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(html, encoding='utf-8')
    return output


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('paths', nargs='*', help='Result paths, run numbers, or local tags')
    p.add_argument('-o', '--output', type=Path, default=results_dir() / 'dashboard.html')
    p.add_argument('--results', type=Path, default=results_dir(),
                   help='Result directory for run numbers and tags')
    p.add_argument('--config', type=Path)
    p.add_argument('--online', action='store_true', help='Group scheduled CERN profiles per UTC day and software configuration')
    p.add_argument('--pr-runs', type=Path, help='Optional permanent PR comparison directory')
    p.add_argument('--fetch-pr-titles', action='store_true',
                   help='Look up current PR titles using the authenticated GitHub CLI')
    a = p.parse_args(argv)
    try:
        saved = a.results.resolve()
        rows = result_selection.entries(saved)
        tags = result_selection._load_labels(saved)
        paths = []
        for selection in a.paths or [str(saved)]:
            if Path(selection).is_dir():
                paths.append(Path(selection))
            else:
                paths.append(result_selection.resolve(selection, saved, rows, tags))
        pair = len(a.paths) == 2 and not a.online
        output = create_dashboard(paths, a.output, load_config(a.config),
                                  online=a.online, pr_runs=a.pr_runs,
                                  local_compare=pair, fetch_pr_titles=a.fetch_pr_titles)
    except (FileNotFoundError, ValueError) as err:
        p.error(str(err))
    print(f'Dashboard: {output}')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
