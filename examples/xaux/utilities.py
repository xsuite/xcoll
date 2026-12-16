# copyright ############################### #
# This file is part of the Xcoll Package.   #
# Copyright (c) CERN, 2026.                 #
# ######################################### #

"""Random identifiers, callable signatures and Xcoll's constants helper."""
from xcoll.xaux import ranID, count_required_arguments
from xcoll.xaux.xoconstants import Constants, constant


def f(x, /, y, z=0, *, verbose=False):
    return x + y + z

print(ranID(length=12, only_alphanumeric=True))
assert count_required_arguments(f) == 2


class ExampleConstants(Constants):
    _category_ = 'example_constant'
    _c_prefix_ = 'EXAMPLE'
    ANSWER = constant(42, 'Example integer constant')

print(ExampleConstants.ANSWER)
