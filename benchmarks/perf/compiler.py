"""Record compiler provenance for an Xsuite benchmark session."""
import os
import shlex
import shutil
import subprocess
import sysconfig


def first_output_line(command: list[str]) -> str | None:
    """Read a short version string, never failing the benchmark session."""
    try:
        proc = subprocess.run(
            command, capture_output=True, text=True, check=False, timeout=3,
        )
    except (OSError, ValueError, subprocess.TimeoutExpired):
        return None
    if proc.returncode != 0:
        return None
    for line in proc.stdout.splitlines():
        line = line.strip()
        if line:
            return line[:256]
    return None


def compiler_metadata() -> dict:
    """Compiler command/version and configured flags (not a full command trace)."""
    command = os.environ.get('CC') or sysconfig.get_config_var('CC') or 'cc'
    try:
        argv = shlex.split(command)
    except ValueError:
        argv = []
    flags = ('CFLAGS', 'CPPFLAGS', 'CXXFLAGS', 'LDFLAGS')
    return {
        'command': command,
        'executable': shutil.which(argv[0]) if argv else None,
        'version': first_output_line([*argv, '--version']) if argv else None,
        'environment_flags': {key: os.environ.get(key) for key in flags},
        'python_build_flags': {key: sysconfig.get_config_var(key) for key in flags},
    }
