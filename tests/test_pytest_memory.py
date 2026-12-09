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
    assert plugin.worker_peaks == {'gw2': 300}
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
