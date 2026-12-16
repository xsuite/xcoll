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
Command and mount discovery is lazy and cached; path construction and local
copies do not probe remote clients. The `afs_accessible` and `eos_accessible`
flags indicate potential access, not valid credentials or support for every
operation. Set `EOS_CELL` in `xcoll.xaux.fs.eos_methods` before constructing
paths for another EOS cell. The `_force_xrdcp`, `_force_eoscmd`,
`_skip_afs_software`, `_skip_eos_software` and `_xrdcp_use_ipv4` flags in
`xcoll.xaux.fs` are read at runtime. Start a new process after changing PATH
or mount availability if the relevant discovery results have been cached.

The original bulk-transfer optimisations are used for recursive xrdcp
transfers to local destinations and `eos cp -r` with EOS clients >= 9.0.0.
EOS version and `oldfind` detection are also lazy. Older clients and
unsupported recursive transfers use a per-file walk. A mounted source can
be scanned for symlinks and empty directories; a bulk transfer to a mounted
destination is checked for the expected file layout and sizes. A failed
transfer raises and never authorises deletion of its source.

Remote EOS copies verify the destination's type and file size through
server metadata, even when an EOS FUSE mount is available. This avoids
mistaking a stale negative mount lookup for an unsuccessful transfer.
If the mounted view disagrees, Xcoll tries a read-only parent-directory
`eos.ttime` attribute query and listing, then checks the mount again.
There is no unconditional sleep, privileged cache reset, or repeat copy
on mount visibility failure. Not all FUSE versions refresh the kernel's
negative cache on these operations. If the server confirms success but the
mount still disagrees, a warning is emitted; direct Python I/O may still
see stale metadata or contents. Use `method='mount'` for workflows that
need to stay within the native mounted filesystem. Recursive remote copies
also check server directory listings rather than trusting cached listings
that might omit files. A remote move does not fall back to a
potentially stale mounted EOS source after a failed remote transfer.

With only XRootD clients installed, `xrdfs stat` can supply target metadata
for `xrdcp` transfers to/from unmounted EOS. An explicitly configured AFS
XRootD export can be used in the same way: set `XCOLL_AFS_XROOTD_URL` to the
server's `root://host[:port]` URL (it must export the absolute AFS namespace).
The AFS cell name alone does not identify an XRootD server. The `fs` tool
continues to provide native AFS-specific operations, e.g. ACL access.

Unmounted XRootD-only sources support copies but not moves: XRootD stat
cannot reliably distinguish symlinks from their targets. Remote-only
recursive downloads using xrdcp delegate enumeration to the client;
without a mounted source we cannot independently verify every copied file
or guarantee that empty directories are retained. Remote-only symlink
resolution and symlink-preserving transfers still require a mount. Use a
mount for native operations such as exclusive creation and atomic rename
or locking. A multi-file move is not a transaction; for atomic publication
use the staged I/O helpers in `fileio`.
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
