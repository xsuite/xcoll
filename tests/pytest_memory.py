# copyright ############################### #
# This file is part of the Xcoll package.   #
# Copyright (c) CERN, 2026.                 #
# ######################################### #

"""Per-test worker RSS profiling, including fixture setup and teardown."""

import gc
import math
import sys
from threading import Event, Thread

import pytest


_MIB = 2**20


def _high_water_rss():
    # ru_maxrss is a lifetime peak, not a per-test peak. It is useful only
    # when the current test establishes a new high-water mark.
    if sys.platform == 'darwin' or sys.platform.startswith('linux'):
        import resource
        rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        return rss if sys.platform == 'darwin' else rss * 1024
    return 0


def _native_memory_trimmer(platform):
    """Return a best-effort allocator cleanup function, if supported."""
    if platform != 'darwin' and not platform.startswith('linux'):
        return None
    import ctypes

    try:
        if platform == 'darwin':
            libc = ctypes.CDLL('/usr/lib/libSystem.B.dylib')
            relief = libc.malloc_zone_pressure_relief
            relief.argtypes = [ctypes.c_void_p, ctypes.c_size_t]
            relief.restype = ctypes.c_size_t
            # NULL selects all malloc zones; zero requests maximal relief.
            return lambda: relief(None, 0)
        # Look up the glibc extension in the process's existing C library.
        # Other Linux allocators/libcs need not expose malloc_trim.
        libc = ctypes.CDLL(None)
        trim = libc.malloc_trim
        trim.argtypes = [ctypes.c_size_t]
        trim.restype = ctypes.c_int
        return lambda: trim(0)
    except (OSError, AttributeError):
        return None


class _MemorySampler:
    def __init__(self, process, interval):
        self.process = process
        self.interval = interval
        self.stop_event = Event()
        self.initial = self._rss()
        self.peak = self.initial
        self.high_water = _high_water_rss()
        self.thread = Thread(target=self._sample, daemon=True)
        self.thread.start()

    def _rss(self):
        return self.process.memory_info().rss

    def _sample(self):
        while not self.stop_event.wait(self.interval):
            self.peak = max(self.peak, self._rss())

    def stop(self):
        self.stop_event.set()
        self.thread.join()
        final = self._rss()
        peak = max(self.peak, final)
        high_water = _high_water_rss()
        if high_water > self.high_water:
            peak = max(peak, high_water)
        return {'initial': self.initial, 'peak': peak, 'final': final,
                'increase': peak - self.initial, 'retained': final - self.initial}


def pytest_addoption(parser):
    group = parser.getgroup('xcoll memory profiling')
    group.addoption('--memory', type=int, default=10, metavar='N',
                    help='Show the N largest per-test memory increases and retained '
                         'memory changes (0: all).')
    group.addoption('--memory-min', type=float, default=50, metavar='MiB',
                    help='Minimum memory increase or retained memory to report in the summary.')
    group.addoption('--memory-interval', type=float, default=0.02, metavar='SECONDS',
                    help='Memory sampling interval per worker (default: 0.02 s).')
    group.addoption('--memory-gc', action='store_true',
                    help='Run full Python garbage collection after each test, outside its timings.')
    group.addoption('--memory-trim', action='store_true',
                    help='Run garbage collection and request native allocator memory release '
                         'after each test, outside its timings.')
    group.addoption('--no-memory', action='store_true',
                    help='Disable memory profiling and its report columns.')


def pytest_configure(config):
    if config.getoption('--no-memory'):
        return
    count = config.getoption('--memory')
    minimum = config.getoption('--memory-min')
    interval = config.getoption('--memory-interval')
    if count < 0 or not math.isfinite(minimum) or minimum < 0:
        raise pytest.UsageError('--memory and --memory-min must be non-negative.')
    if not math.isfinite(interval) or interval <= 0:
        raise pytest.UsageError('--memory-interval must be finite and positive.')
    try:
        import psutil
    except ImportError:
        config._xcoll_memory_unavailable = True
        return
    trim_requested = config.getoption('--memory-trim')
    collect = config.getoption('--memory-gc') or trim_requested
    trimmer = _native_memory_trimmer(sys.platform) if trim_requested else None
    if trim_requested and trimmer is None:
        config._xcoll_memory_trim_unavailable = True
    config.pluginmanager.register(
        _MemoryPlugin(psutil.Process(), interval, count, minimum,
                      collect=collect, trimmer=trimmer), 'xcoll-memory-profiler')


def pytest_report_header(config):
    if getattr(config, '_xcoll_memory_unavailable', False):
        return 'Memory profiling disabled: psutil is not installed or could not be imported.'
    if getattr(config, '_xcoll_memory_trim_unavailable', False):
        return 'Native memory cleanup unavailable; using Python garbage collection only.'


class _MemoryPlugin:
    def __init__(self, process, interval, count, minimum, *, collect=False, trimmer=None):
        self.process = process
        self.interval = interval
        self.count = count
        self.minimum = minimum * _MIB
        self.sampler = None
        self.collect = collect
        self.trimmer = trimmer
        self.results = {}
        self.worker_peaks = {}

    @pytest.hookimpl(hookwrapper=True, tryfirst=True)
    def pytest_runtest_protocol(self, item, nextitem):
        self.sampler = _MemorySampler(self.process, self.interval)
        try:
            yield
        finally:
            # Normally stopped while making the teardown report. Also clean up
            # on interruption or if another plugin aborts the test protocol.
            if self.sampler is not None:
                self.sampler.stop()
                self.sampler = None

    @pytest.hookimpl(hookwrapper=True, tryfirst=True)
    def pytest_runtest_makereport(self, item, call):
        outcome = yield
        report = outcome.get_result()
        if report.when == 'teardown' and self.sampler is not None:
            # Public TestReport serialization (also used by xdist) preserves
            # custom attributes consisting of JSON-compatible values.
            report.xcoll_memory = self.sampler.stop()
            self.sampler = None
            # The teardown CallInfo has already been timed and its report
            # constructed. Stop sampling before cleanup so neither its time
            # nor its temporary allocations enter the test's measurements.
            # Do this before logreport so xdist and HTML receive the results.
            if self.collect:
                gc.collect()
                if self.trimmer is not None:
                    self.trimmer()
                memory = report.xcoll_memory
                memory['after_cleanup'] = self.process.memory_info().rss
                memory['recovered'] = memory['final'] - memory['after_cleanup']

    @pytest.hookimpl(tryfirst=True)
    def pytest_runtest_logreport(self, report):
        memory = getattr(report, 'xcoll_memory', None)
        if memory is None:
            return
        worker = getattr(report, 'worker_id', 'master')
        self.results[report.nodeid] = memory
        self.worker_peaks[worker] = max(self.worker_peaks.get(worker, 0), memory['peak'])

    def pytest_terminal_summary(self, terminalreporter):
        if not self.results:
            return
        for key, heading in (('increase', 'largest memory increases'),
                             ('retained', 'largest retained memory increases')):
            ranked = sorted(self.results.items(), key=lambda pair: pair[1][key], reverse=True)
            ranked = [(nodeid, mem) for nodeid, mem in ranked if mem[key] >= self.minimum]
            if self.count:
                ranked = ranked[:self.count]
            if not ranked:
                continue
            terminalreporter.write_sep('=', f'{heading} (MiB)')
            for nodeid, mem in ranked:
                terminalreporter.write_line(
                    f'{mem[key] / _MIB:+9.1f}  '
                    f'(peak {mem["peak"] / _MIB:8.1f})  {nodeid}')
        terminalreporter.write_sep('=', 'peak memory per worker (MiB)')
        for worker, peak in sorted(self.worker_peaks.items()):
            terminalreporter.write_line(f'{peak / _MIB:9.1f}  {worker}')

    @pytest.hookimpl(optionalhook=True)
    def pytest_html_results_table_header(self, cells):
        for key, label in (('peak', 'Peak memory'), ('increase', 'Memory increase'),
                           ('retained', 'Retained memory')):
            cells.append(f'<th class="sortable {key}" data-column-type="{key}">'
                         f'{label} (MiB)</th>')

    @pytest.hookimpl(optionalhook=True)
    def pytest_html_results_table_row(self, report, cells):
        # pytest-html renders the test's reports after receiving teardown.
        # Earlier reports need not contain the final measurement themselves.
        memory = self.results.get(report.nodeid)
        for key in ('peak', 'increase', 'retained'):
            cells.append(_html_cell(key, memory[key] if memory is not None else None))

    @pytest.hookimpl(optionalhook=True)
    def pytest_html_results_table_html(self, report, data):
        memory = self.results.get(report.nodeid)
        if memory is not None:
            data.append('\nMemory (MiB): '
                        f'initial {memory["initial"] / _MIB:.1f}, '
                        f'peak {memory["peak"] / _MIB:.1f}, '
                        f'final {memory["final"] / _MIB:.1f}, '
                        f'increase {memory["increase"] / _MIB:+.1f}, '
                        f'retained {memory["retained"] / _MIB:+.1f}\n')
            if 'after_cleanup' in memory:
                data.append(f'After memory cleanup (MiB): '
                            f'{memory["after_cleanup"] / _MIB:.1f}, '
                            f'recovered {memory["recovered"] / _MIB:+.1f}\n')


def _html_cell(key, value):
    if value is None:
        return f'<td class="col-{key}"></td>'
    # pytest-html 4.x sorts custom columns lexicographically by cell contents.
    # Prefix with a hidden, fixed-width, biased integer so signed byte values
    # sort numerically, without modifying pytest-html's JavaScript.
    sort_key = f'{value + 2**63:020d}'
    display = f'{value / _MIB:+.1f}' if key == 'retained' else f'{value / _MIB:.1f}'
    return (f'<td class="col-{key}"><span hidden>{sort_key}</span>{display}</td>')
