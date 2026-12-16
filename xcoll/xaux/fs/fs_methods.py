# copyright ############################### #
# This file is part of the Xaux Package.    #
# Copyright (c) CERN, 2024.                 #
# ######################################### #

import os
from decimal import Decimal
from shutil import which
import re


# Discover commands without running them at import time.
_xrdcp_installed = which('xrdcp') is not None


# The class os.stat_result can only be initialised with a Tuple,
# however, the contents of this Tuple can change between python versions.
# This is a rather contrived way of finding the Tuple indices that correspond
# to certain fields.
_stat_n_fields = os.stat_result.n_fields
_stat_idx = {k: [] for k in os.stat_result.__dict__ if k.startswith('st_')}
for i in range(os.stat_result.n_sequence_fields, _stat_n_fields):
    _stat_def = os.stat_result(tuple(range(i)))
    for k in _stat_def.__dir__():
        if k.startswith('st_'):
            val = getattr(_stat_def, k, None)
            if val is not None and val not in _stat_idx[k]:
                _stat_idx[k] += [val]
# Sanity check; if this fails, that certain indices are used for different fields
assert len(sum(_stat_idx.values(), [])) == len(set(sum(_stat_idx.values(), [])))

# Make a stat_result from the fields directly
def make_stat_result(stat_dict):
    """Build an os.stat_result from available named fields without inventing metadata."""
    stats = [None for _ in range(_stat_n_fields)]
    for key, val in stat_dict.items():
        if key in _stat_idx and val is not None:
            for st in _stat_idx[key]:
                stats[st] = int(val) if st < os.stat_result.n_sequence_fields else val
    return os.stat_result(tuple(stats))


def size_expand(size, binary=False):
    """Convert a size with an optional K/M/G/T suffix into bytes.

    Decimal values are accepted; binary=True uses powers of 1024.
    """
    match = re.fullmatch(r'\s*(\d+(?:\.\d+)?)\s*([kmgt]?)b?\s*',
                         str(size), flags=re.IGNORECASE)
    if match is None:
        raise ValueError(f"Invalid size {size!r}")
    amount, suffix = match.groups()
    exponent = ['', 'k', 'm', 'g', 't'].index(suffix.lower())
    return int(Decimal(amount) * (1024 if binary else 1000)**exponent)
