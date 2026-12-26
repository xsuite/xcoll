"""Compiler wrapper behaviour without installing the experimental toolchains."""

import hashlib
import os
from pathlib import Path
import shlex
import shutil
import subprocess

import yaml


ROOT = Path(__file__).resolve().parents[2]


def _compiler(tmp_path):
    wrapper = tmp_path / 'cc'
    shutil.copyfile(ROOT / '.github/scripts/compiler_experiment_wrapper.sh', wrapper)
    wrapper.chmod(0o755)
    cxx = tmp_path / 'cxx'
    cxx.symlink_to(wrapper)
    gcc = tmp_path / 'mock-gcc'
    gcc.write_text('#!/bin/bash\nexit 0\n')
    gcc.chmod(0o755)
    gxx = tmp_path / 'mock-g++'
    gxx.write_text('#!/bin/bash\nexit 0\n')
    gxx.chmod(0o755)
    env = dict(os.environ, REAL_CC=str(gcc), REAL_CXX=str(gxx),
               COMPILER_TRACE=str(tmp_path / 'commands.log'),
               SOURCE_TRACE=str(tmp_path / 'sources.log'))
    for key in ('NO_COMPILATION', 'EXPERIMENT_CFLAG'):
        env.pop(key, None)
    return wrapper, cxx, env


def test_compiler_override_follows_xobjects_flags(tmp_path):
    for flag in ('-O2', '-fno-math-errno'):
        directory = tmp_path / flag
        directory.mkdir()
        cc, cxx, env = _compiler(directory)
        env['EXPERIMENT_CFLAG'] = flag
        source = directory / 'generated source.c'
        source.write_text('double f(double x) { return x * x; }\n')
        args = ['-c', str(source), '-O3', '-std=c99', '-o', 'kernel.o']
        subprocess.run([cc, *args], env=env, check=True)
        subprocess.run([cxx, '-shared', 'kernel.o', '-o', 'kernel.so'], env=env, check=True)
        subprocess.run([cc, '--version'], env=env, check=True)
        commands = [shlex.split(line) for line in Path(env['COMPILER_TRACE']).read_text().splitlines()]
        assert commands == [
            [env['REAL_CC'], *args, flag],
            [env['REAL_CXX'], '-shared', 'kernel.o', '-o', 'kernel.so'],
            [env['REAL_CC'], '--version'],
        ]
        assert Path(env['SOURCE_TRACE']).read_text().split()[0] == hashlib.sha256(source.read_bytes()).hexdigest()


def test_no_compilation_during_follow_up_measurement(tmp_path):
    cc, _, env = _compiler(tmp_path)
    env['NO_COMPILATION'] = '1'
    subprocess.run([cc, '--version'], env=env, check=True)
    result = subprocess.run([cc, '-c', 'unexpected.c'], env=env, capture_output=True)
    assert result.returncode != 0
    assert b'Unexpected compiler invocation' in result.stderr
    assert '-c unexpected.c' in Path(env['COMPILER_TRACE']).read_text()


def test_follow_up_is_optional_and_uses_same_workflow():
    path = ROOT / '.github/workflows/xcoll-compiler-experiment.yml'
    workflow = yaml.load(path.read_text(), Loader=yaml.BaseLoader)
    assert list(workflow['on']) == ['workflow_dispatch']
    mode = workflow['on']['workflow_dispatch']['inputs']['mode']
    assert mode['options'] == ['original', 'follow-up']
    assert mode['default'] == 'original'
    job = workflow['jobs']['experiment']
    assert job['concurrency']['group'] == 'xcoll-cern-benchmark-cpu'
    assert workflow['permissions'] == {'contents': 'read'}
    step, = [s for s in job['steps'] if 'compiler_experiment.sh' in s.get('run', '')]
    assert step['env']['EXPERIMENT_MODE'] == '${{ inputs.mode }}'
    assert '--mode "$EXPERIMENT_MODE"' in step['run']
