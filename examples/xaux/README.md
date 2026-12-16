# Xcoll auxiliary filesystem utilities

The filesystem classes were imported from Xaux at commit
`f0e1e0091d649083092f9ecea3478953b1512bdc` (CERN, Apache-2.0).
Xcoll always uses its own implementation, regardless of whether Xaux is
installed. The unrelated release tooling still uses `xaux.dev_tools`.

```python
from xcoll.xaux import FsPath, ranID, count_required_arguments, FileLock
from xcoll.xaux.fs import LocalPath, AfsPath, EosPath, cp, mv
from xcoll.xaux.xoconstants import Constants, constant, group
```

`FsPath` has pathlib's lexical equality and hash semantics. Compare
`path.resolve()` for a resolved spelling, or `path.samefile(other)` for
mounted file identity. Constructing a path does not validate permissions.
The final symlink is classified by the filesystem that stores it; a joined
path can change filesystem class. Direct `open`, `read_text`, `write_text`,
`glob`, and other standard pathlib operations require an accessible mount.
EOS namespace paths and CERN `root://eosINSTANCE.cern.ch//eos/...` URLs are
recognised. `eos_path` is the canonical namespace name; `os.fspath(path)`
is the local mounted spelling. Set `XCOLL_AFS_ROOT` before import for a
non-standard AFS root.

`cp` and `mv` accept `method='mount'`, `'xrdcp'`, or `'eoscmd'` (EOS only).
The default tries available remote backends followed by a mounted transfer.
Command detection is passive, not a credential check. A failed transfer
raises and never authorises deletion of its source. Recursive copies can
merge into an existing directory and preserve empty directories when the
source is mounted; remote-only recursive copies are supported only in the
xrdcp EOS-to-local case. Remote-only symlink resolution and symlink-preserving
remote transfers are deliberately not emulated. Use a mount for operations
whose semantics depend on native filesystem support, including exclusive
file creation, ACLs, and atomic rename/locking. A multi-file move is not a
transaction; for atomic publication use the staged I/O helpers in `fileio`.
`FileLock` requires cooperating clients and working cross-host advisory locks;
there is no unsafe local-only fallback.

Examples live in `examples/xaux/`. Filesystem integration tests run only
when explicit writable scratch parents are supplied, for example:

```bash
cd tests
pytest -n 4 xaux
pytest -n 0 xaux --afs-test-dir /afs/.../scratch --eos-test-dir /eos/.../scratch
```

The tests create uniquely named children of the supplied directories and
remove only those children. Real remote tests require valid credentials.
Do not use production directories for these tests.
