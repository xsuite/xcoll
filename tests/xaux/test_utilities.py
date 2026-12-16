# copyright ############################### #
# This file is part of the Xcoll Package.   #
# Copyright (c) CERN, 2026.                 #
# ######################################### #

from math import ceil
import random

import pytest
from xcoll.xaux import ranID, count_required_arguments

pytestmark = pytest.mark.xaux

def test_ranID():
    rans = [ranID(length=l+1) for l in range(40)]
    print(rans)
    for i, ran in enumerate(rans):
        assert len(ran) == int(ceil((i+1)/4)*4)

    rans = [ranID(length=20) for _ in range(1000)]
    for ran in rans:
        base64_safe = 'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789-_'
        assert all([c in base64_safe for c in ran])

    rans = [ranID(length=20, only_alphanumeric=True) for _ in range(1000)]
    for ran in rans:
        alnum = 'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789'
        assert all([c in alnum for c in ran])

    rans = ranID(length=20, size=1000)
    for ran in rans:
        base64_safe = 'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789-_'
        assert all([c in base64_safe for c in ran])

    rans = ranID(length=20, size=1000, only_alphanumeric=True)
    for ran in rans:
        alnum = 'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789'
        assert all([c in alnum for c in ran])



def _func_test_1():
    pass


def _func_test_2(b):
    pass


def _func_test_3(b, c):
    pass


def _func_test_4(c=3):
    pass


def _func_test_5(a, c=7):
    pass


def _func_test_6(*args):
    pass


def _func_test_7(a, b, c, *args):
    pass


def _func_test_8(*args, c=3, d=6):
    pass


def _func_test_9(a, b, *args, c=3, d=6):
    pass


def _func_test_10(**kwargs):
    pass


def _func_test_11(a, b, **kwargs):
    pass


def _func_test_12(*args, **kwargs):
    pass


def _func_test_13(a=43, **kwargs):
    pass


def _func_test_14(a, *args, **kwargs):
    pass


def _func_test_15(a, b, c=-93, **kwargs):
    pass


def _func_test_16(*args, a=23, b=-78, **kwargs):
    pass


def _func_test_17(a, b, c, *args, d=3, e=89, f=897, g=-0.8, **kwargs):
    pass


def _func_test_18(a, /):
    pass


def _func_test_19(a, /, b=4.31):
    pass


def _func_test_20(a, /, b, c, *args, d=3, e=89, f=897, g=-0.8, **kwargs):
    pass


def _func_test_21(a, /, b, c, *, d=3, e=89, f=897, g=-0.8, **kwargs):
    pass


def test_count_required_arguments():
    assert count_required_arguments(_func_test_1) == 0
    assert count_required_arguments(_func_test_2) == 1
    assert count_required_arguments(_func_test_3) == 2
    assert count_required_arguments(_func_test_4) == 0
    assert count_required_arguments(_func_test_5) == 1
    assert count_required_arguments(_func_test_6) == 0
    assert count_required_arguments(_func_test_7) == 3
    assert count_required_arguments(_func_test_8) == 0
    assert count_required_arguments(_func_test_9) == 2
    assert count_required_arguments(_func_test_10) == 0
    assert count_required_arguments(_func_test_11) == 2
    assert count_required_arguments(_func_test_12) == 0
    assert count_required_arguments(_func_test_13) == 0
    assert count_required_arguments(_func_test_14) == 1
    assert count_required_arguments(_func_test_15) == 2
    assert count_required_arguments(_func_test_16) == 0
    assert count_required_arguments(_func_test_17) == 3
    assert count_required_arguments(_func_test_18) == 1
    assert count_required_arguments(_func_test_19) == 1
    assert count_required_arguments(_func_test_20) == 3
    assert count_required_arguments(_func_test_21) == 3



def test_required_keyword_only_is_not_positional():
    def f(a, *, b):
        pass
    assert count_required_arguments(f) == 1


def test_ranid_does_not_change_python_random_state():
    state = random.getstate()
    ranID(size=20)
    assert random.getstate() == state


@pytest.mark.parametrize('kwargs', [{'length': 0}, {'size': 0}, {'length': -1}, {'size': -1}])
def test_ranid_invalid_values(kwargs):
    with pytest.raises(ValueError):
        ranID(**kwargs)
