# copyright ############################### #
# This file is part of the Xcoll Package.   #
# Copyright (c) CERN, 2026.                 #
# ######################################### #

import pytest

import xcoll as xc
from xcoll._xobjects import get_build_info
from xcoll.xaux import FsPath


@pytest.mark.xcother
def test_build_hook_does_not_load_fluka(monkeypatch, tmp_path):
    def fail():
        raise AssertionError('The build hook must not initialise FLUKA!')

    monkeypatch.setattr(xc.fluka, '_lazy_load_interface', fail)
    lib_dir = FsPath(tmp_path / 'lib')
    monkeypatch.setattr(xc.fluka._interface_cls, '_lib_dir', lib_dir)
    info = get_build_info()
    assert info['include_dirs'] == [xc._pkg_root.parent]
    assert info['libraries'] == []
    assert info['library_dirs'] == []
    assert not lib_dir.exists()

    # A library installed later in the same process must be discovered.
    lib_dir.mkdir()
    (lib_dir / 'libflukaio.a').write_bytes(b'!<arch>\n')
    info = get_build_info()
    assert info['libraries'] == ['flukaio']
    assert info['library_dirs'] == [lib_dir]
