# copyright ############################### #
# This file is part of the Xcoll package.   #
# Copyright (c) CERN, 2026.                 #
# ######################################### #

import sys
from types import SimpleNamespace

import pytest

import pytest_memory as pm


@pytest.mark.xcother
@pytest.mark.parametrize('new_high_water, expected_peak', [(300, 200), (500, 500)])
def test_memory_sampler(monkeypatch, new_high_water, expected_peak):
    # Simulate a test below an earlier lifetime peak, or setting a new one.
    rss = iter([100, 150])
    process = SimpleNamespace(memory_info=lambda: SimpleNamespace(rss=next(rss)))
    high_water = iter([300, new_high_water])
    monkeypatch.setattr(pm, '_high_water_rss', lambda: next(high_water))
    sampler = pm._MemorySampler(process, interval=60)
    sampler.peak = 200  # Simulate a sample taken during the test.
    assert sampler.stop() == dict(initial=100, final=150, peak=expected_peak,
                                  increase=expected_peak - 100, retained=50)


@pytest.mark.xcother
def test_memory_report():
    plugin = pm._MemoryPlugin(None, interval=0.02, count=10, minimum=0)
    report = SimpleNamespace(nodeid='test_example', when='teardown', worker_id='gw2',
                             xcoll_memory=dict(initial=100, peak=300, final=50,
                                               increase=200, retained=-50))
    plugin.pytest_runtest_logreport(report)
    assert plugin.results == {'test_example': report.xcoll_memory}
    headings = []
    terminal = SimpleNamespace(write_sep=lambda sep, heading: headings.append(heading),
                               write_line=lambda line: None)
    plugin.pytest_terminal_summary(terminal)
    assert headings == ['largest memory increases (MiB)']
    # A call report from another process does not carry the teardown data.
    call_report = SimpleNamespace(nodeid='test_example', when='call')
    headers, cells, details = [], [], []
    plugin.pytest_html_results_table_header(headers)
    plugin.pytest_html_results_table_row(call_report, cells)
    plugin.pytest_html_results_table_html(call_report, details)
    assert len(headers) == len(cells) == 3
    assert cells == [pm._html_cell(k, report.xcoll_memory[k])
                     for k in ('peak', 'increase', 'retained')]
    assert 'initial' in details[0] and 'final' in details[0]
    # HTML custom columns use lexical sorting, including signed values.
    values = [-100 * pm._MIB, -2 * pm._MIB, 0, 9 * pm._MIB, 100 * pm._MIB]
    html = [pm._html_cell('retained', value) for value in values]
    assert html == sorted(html)


@pytest.mark.xcother
def test_memory_without_psutil(monkeypatch):
    monkeypatch.setitem(sys.modules, 'psutil', None)
    options = {'--no-memory': False, '--memory': 10, '--memory-min': 50,
               '--memory-interval': 0.02}
    registered = []
    config = SimpleNamespace(getoption=options.__getitem__,
                             pluginmanager=SimpleNamespace(register=lambda *args: registered.append(args)))
    pm.pytest_configure(config)
    assert not registered
    assert 'Memory profiling disabled' in pm.pytest_report_header(config)


@pytest.mark.xcother
@pytest.mark.parametrize('mode', ['off', 'gc', 'trim'])
def test_memory_cleanup(monkeypatch, mode):
    events = []
    memory = dict(initial=100, peak=300, final=200, increase=200, retained=100)
    report = SimpleNamespace(when='teardown', duration=0.123)
    process = SimpleNamespace(memory_info=lambda: SimpleNamespace(rss=120))
    monkeypatch.setattr(pm.gc, 'collect', lambda: events.append('gc'))
    trimmer = (lambda: events.append('trim')) if mode == 'trim' else None
    plugin = pm._MemoryPlugin(process, interval=0.02, count=10, minimum=0,
                              collect=mode != 'off', trimmer=trimmer)

    def stop():
        events.append('stop')
        return memory.copy()

    plugin.sampler = SimpleNamespace(stop=stop)
    # The hook resumes only after the timed teardown report is constructed.
    hook = plugin.pytest_runtest_makereport(None, None)
    next(hook)
    assert not events
    with pytest.raises(StopIteration):
        hook.send(SimpleNamespace(get_result=lambda: report))
    assert report.duration == 0.123
    assert plugin.sampler is None
    assert events == {'off': ['stop'], 'gc': ['stop', 'gc'],
                      'trim': ['stop', 'gc', 'trim']}[mode]
    expected = memory if mode == 'off' else dict(memory, after_cleanup=120, recovered=80)
    assert report.xcoll_memory == expected
    report.nodeid = 'test_example'
    plugin.pytest_runtest_logreport(report)
    details = []
    plugin.pytest_html_results_table_html(report, details)
    assert any('After memory cleanup' in d for d in details) == (mode != 'off')


@pytest.mark.xcother
@pytest.mark.parametrize('platform, library, symbol, args', [
    ('linux', None, 'malloc_trim', (0,)),
    ('darwin', '/usr/lib/libSystem.B.dylib', 'malloc_zone_pressure_relief', (None, 0)),
], ids=['linux', 'macos'])
def test_native_memory_trimmer(monkeypatch, platform, library, symbol, args):
    import ctypes
    calls = []

    def native(*values):
        calls.append(values)

    def load(name):
        assert name == library
        return SimpleNamespace(**{symbol: native})

    monkeypatch.setattr(ctypes, 'CDLL', load)
    trim = pm._native_memory_trimmer(platform)
    assert callable(trim)
    trim()
    assert calls == [args]
    assert native.argtypes and native.restype


@pytest.mark.xcother
def test_native_memory_trimmer_unavailable(monkeypatch):
    import ctypes
    monkeypatch.setattr(ctypes, 'CDLL', lambda name: SimpleNamespace())
    assert pm._native_memory_trimmer('linux') is None
    assert pm._native_memory_trimmer('darwin') is None
    assert pm._native_memory_trimmer('win32') is None


@pytest.mark.xcother
def test_memory_trim_fallback(monkeypatch):
    monkeypatch.setitem(sys.modules, 'psutil', SimpleNamespace(Process=lambda: None))
    monkeypatch.setattr(pm, '_native_memory_trimmer', lambda platform: None)
    options = {'--no-memory': False, '--memory': 10, '--memory-min': 50,
               '--memory-interval': 0.02, '--memory-gc': False, '--memory-trim': True}
    registered = []
    config = SimpleNamespace(getoption=options.__getitem__,
                             pluginmanager=SimpleNamespace(register=lambda *args: registered.append(args)))
    pm.pytest_configure(config)
    plugin, name = registered[0]
    assert name == 'xcoll-memory-profiler'
    assert plugin.collect and plugin.trimmer is None
    assert 'Native memory cleanup unavailable' in pm.pytest_report_header(config)
