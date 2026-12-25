"""Xcoll benchmark IDs and external-engine provenance."""
import pytest

from benchmarks.xcoll.dependencies import external_versions


@pytest.fixture
def benchmark(benchmark):
    """Keep the original pytest-benchmark IDs used by saved runs and baselines."""
    benchmark.fullname = benchmark.fullname.removeprefix('xcoll/')
    return benchmark


@pytest.hookimpl(optionalhook=True, trylast=True)
def pytest_benchmark_update_json(output_json):
    versions, sources = external_versions()
    output_json['xsuite_versions'].update(versions)
    output_json['external_version_sources'] = sources
