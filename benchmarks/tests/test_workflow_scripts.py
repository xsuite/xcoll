"""Workflow entry points and disposable caches on the shared runner."""
import os
from pathlib import Path
import shlex
import subprocess

import pytest
import yaml


ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = ROOT / '.github/scripts'
WORKFLOWS = sorted((ROOT / '.github/workflows').glob('*.yml'))


@pytest.mark.parametrize('workflow', WORKFLOWS, ids=lambda path: path.stem)
def test_step_scripts_come_from_a_checkout(workflow):
    jobs = yaml.load(workflow.read_text(), Loader=yaml.BaseLoader)['jobs']
    workspace = Path('/workspace')
    for job in jobs.values():
        checkouts = set()
        scripts = []
        steps = job.get('steps', [])
        for step in steps:
            if step.get('uses', '').startswith('actions/checkout@'):
                checkouts.add(workspace / step.get('with', {}).get('path', ''))
            if 'run' not in step:
                continue
            command = shlex.split(step['run'])
            assert command[0] == 'bash'
            cwd = step.get('working-directory', job.get('defaults', {}).get('run', {})
                           .get('working-directory', ''))
            path = Path(os.path.normpath(workspace / cwd / command[1].replace(
                '$GITHUB_WORKSPACE', str(workspace))))
            assert path.parent.parent.parent in checkouts
            assert path.parent.parts[-2:] == ('.github', 'scripts')
            assert (SCRIPTS / path.name).is_file()
            scripts.append(path.name)

        if isinstance(job.get('runs-on'), dict) and 'self-hosted' in job['runs-on']['labels']:
            # Stale cache sweeping relies on mutually exclusive CERN jobs.
            assert job['concurrency']['group'] == 'xcoll-cern-benchmark-cpu'
            start = scripts.index('init_package_caches.sh')
            creates = {'create_cpu_env.sh', 'create_external_env.sh',
                       'run_external_pr.sh', 'compiler_experiment.sh'}
            creation, = [i for i, script in enumerate(scripts) if script in creates]
            assert start < creation
            assert scripts[-1] == 'remove_package_caches.sh'
            assert steps[-1]['if'] == 'always()'
        else:
            assert 'init_package_caches.sh' not in scripts
            assert 'remove_package_caches.sh' not in scripts


def test_disposable_package_caches(tmp_path):
    runner = tmp_path / 'runner temp'
    stale = runner / 'xcoll-job-cache-12-1'
    stale.mkdir(parents=True)
    (stale / 'package').touch()
    keep = runner / 'xcoll-unrelated'
    keep.mkdir()
    github_env = tmp_path / 'env'
    env = dict(os.environ, RUNNER_TEMP=str(runner), GITHUB_RUN_ID='42',
               GITHUB_RUN_ATTEMPT='2', GITHUB_ENV=str(github_env))
    subprocess.run(['bash', SCRIPTS / 'init_package_caches.sh'], env=env, check=True)
    cache = runner / 'xcoll-job-cache-42-2'
    paths = dict(line.split('=', 1) for line in github_env.read_text().splitlines())
    assert paths == {key: str(cache / subdir) for key, subdir in [
        ('CONDA_PKGS_DIRS', 'conda'), ('PIP_CACHE_DIR', 'pip'), ('XDG_CACHE_HOME', 'xdg')]}
    assert all(Path(path).is_dir() for path in paths.values())
    assert not stale.exists()

    other_attempt = runner / 'xcoll-job-cache-42-3'
    other_attempt.mkdir()
    subprocess.run(['bash', SCRIPTS / 'remove_package_caches.sh'], env=env, check=True)
    assert not cache.exists()
    assert keep.is_dir() and other_attempt.is_dir()
