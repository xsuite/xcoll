# copyright ############################### #
# This file is part of the Xcoll Package.   #
# Copyright (c) CERN, 2026.                 #
# ######################################### #

import base64
import inspect
import operator
import os


def ranID(*, length=12, size=1, only_alphanumeric=False):
    """Generate URL-safe random IDs using the operating system's RNG.

    Parameters
    ----------
    length : int
        Minimum number of characters, rounded up to a multiple of four.
    size : int
        Number of IDs. A single ID is returned as a string, otherwise a list.
    only_alphanumeric : bool
        Exclude the two non-alphanumeric URL-safe Base64 characters.
    """
    length = operator.index(length)
    size = operator.index(size)
    if length < 1:
        raise ValueError("Length must be greater than 0!")
    if size < 1:
        raise ValueError("Size must be greater than 0!")
    if size > 1:
        return [ranID(length=length, only_alphanumeric=only_alphanumeric)
                for _ in range(size)]
    blocks = (length + 3) // 4
    if not only_alphanumeric:
        return base64.urlsafe_b64encode(os.urandom(3*blocks)).decode('ascii')
    result = []
    for _ in range(blocks):
        while True:
            block = ranID(length=4)
            if block.isalnum():
                result.append(block)
                break
    return ''.join(result)


def count_required_arguments(func):
    """Count required positional parameters in a callable's signature.

    Positional-only and positional-or-keyword parameters without a default
    are counted. Required keyword-only parameters and variadic parameters
    are deliberately excluded, preserving the original Xaux contract.
    inspect.signature errors propagate for unsupported callables.
    """
    return sum(param.kind in (inspect.Parameter.POSITIONAL_ONLY,
                              inspect.Parameter.POSITIONAL_OR_KEYWORD)
               and param.default is inspect.Parameter.empty
               for param in inspect.signature(func).parameters.values())
