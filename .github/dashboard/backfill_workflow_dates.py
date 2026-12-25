"""Recover workflow creation dates without altering archived measurements.

Run in the benchmark-results worktree, using an authenticated gh CLI:
    python /path/to/xcoll/.github/dashboard/backfill_workflow_dates.py runs
Review and commit only runs/workflow-dates.json. Safe to rerun.
"""
import argparse
import json
import subprocess
from datetime import datetime, timezone
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('runs', type=Path)
    parser.add_argument('--repo', default='xsuite/xcoll')
    args = parser.parse_args()
    output = args.runs / 'workflow-dates.json'
    dates = json.loads(output.read_text()) if output.exists() else {}
    missing = []
    for path in sorted(args.runs.glob('run-*.json')):
        ci = json.loads(path.read_text()).get('ci', {})
        if ci.get('trigger') != 'schedule' or ci.get('workflow_created_at'):
            continue
        run_id = str(ci.get('run_id', ''))
        if not run_id.isdigit() or run_id in dates:
            continue
        try:
            stamp = subprocess.check_output(
                ['gh', 'api', f'repos/{args.repo}/actions/runs/{run_id}',
                 '--jq', '.created_at'], text=True).strip()
            created = datetime.fromisoformat(stamp.replace('Z', '+00:00'))
            if created.tzinfo is None:
                raise ValueError('Missing timezone')
            dates[run_id] = created.astimezone(timezone.utc).isoformat()
        except (subprocess.CalledProcessError, ValueError) as exc:
            missing.append(run_id)
            print(f'{run_id}: {exc}')
    tmp = output.with_suffix('.tmp')
    tmp.write_text(json.dumps(dates, indent=2, sort_keys=True) + '\n')
    tmp.replace(output)
    print(f'{len(dates)} dates written to {output}; unavailable: {missing}')
    return bool(missing)


if __name__ == '__main__':
    raise SystemExit(main())
