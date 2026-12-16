# copyright ############################### #
# This file is part of the Xcoll Package.   #
# Copyright (c) CERN, 2026.                 #
# ######################################### #

"""Local and CERN filesystem paths, copies and safe moves."""
from tempfile import TemporaryDirectory
from xcoll.xaux.fs import FsPath, cp, mv

with TemporaryDirectory() as tmp:
    root = FsPath(tmp)
    source = root / 'source.txt'
    source.write_text('Xcoll\n')
    cp(source, root / 'copy.txt', method='mount')
    mv(root / 'copy.txt', root / 'moved.txt', method='mount')
    assert (root / 'moved.txt').read_text() == source.read_text()

# Construction alone does not require credentials or an EOS client.
eos = FsPath('root://eosuser.cern.ch//eos/user/a/account/data.txt')
print(eos.eos_path, eos.mgm, eos.eos_path_full)
# For a real transfer with valid credentials, use:
# cp(eos, FsPath.cwd(), method='xrdcp')
