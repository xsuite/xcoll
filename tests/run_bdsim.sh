#!/bin/bash
# The serial test runs BDSIM in-process (no rpyc), which can only be done once per
# process: run it on its own, before the others
pytest test_bdsim_serial.py
if [ $? -ne 0 ]; then
    echo "BDSIM serial test failed"
    exit 1
fi
pytest --html="pytest_bdsim_results.html" -vv -n "${XCOLL_TEST_WORKERS:-12}" -m "bdsim and not serial"
