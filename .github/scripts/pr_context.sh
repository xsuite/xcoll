#!/usr/bin/env bash
set -euo pipefail

PYTHONPATH=.github python -m ci.pr_extra "$1"
