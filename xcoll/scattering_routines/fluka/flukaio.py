# copyright ############################### #
# This file is part of the Xcoll Package.   #
# Copyright (c) CERN, 2025.                 #
# ######################################### #

# Pure-Python client for the FlukaIO protocol (version 3), replacing the
# f2py/Fortran layer (pyflukaf) and the FlukaIO C library on the Xcoll side.
#
# Every FlukaIO message is a packed C struct in host byte order, prefixed by a
# 3-byte header (uint16 total size, uint8 type). See Message.h and
# ParticleInfo.h in the FlukaIO sources. The FLUKA server (flukaserver) expects,
# in this order: handshake, NPART, BRHO; then any number of batches
# (IPT, PART x n, EOB), each answered by (PART x m, EOB); and finally END,
# which it echoes before closing the connection.

import socket
import struct
from time import monotonic

import numpy as np


FLUKAIO_MAJOR_VERSION = 3
FLUKAIO_MINOR_VERSION = 1
HANDSHAKE_KEY         = 123141

# Message types (flukaio_message_type_e)
N_ERR  = 0x00
N_PART = 0x01
N_EOB  = 0x02
N_END  = 0x03
N_CONF = 0x04
N_IPT  = 0x05
N_HSK  = 0x06
N_INT  = 0x07
N_DBLE = 0x08

# Variable ids carried by N_INT and N_DBLE messages
N_NPART  = 0x0
N_BRHONO = 0x0

_header   = struct.Struct('=HB')       # size, type
_msg_ipt  = struct.Struct('=HBIH')     # turn, ipt
_msg_hsk  = struct.Struct('=HBHHI')    # major, minor, key
_msg_int  = struct.Struct('=HBHi')     # id, value
_msg_dble = struct.Struct('=HBHd')     # id, value

# A full N_PART message: header followed by particle_info_t (packed, no padding)
particle_message_dtype = np.dtype([
    ('size', '=u2'), ('type', 'u1'),
    ('id',   '=u4'), ('gen',  '=u4'),
    ('x',    '=f8'), ('y',    '=f8'), ('z',  '=f8'),    # [cm]
    ('tx',   '=f8'), ('ty',   '=f8'), ('tz', '=f8'),    # director cosines
    ('m',    '=f8'),                                    # [GeV/c^2]
    ('pc',   '=f8'),                                    # [GeV], total energy (despite the name)
    ('t',    '=f8'),                                    # [s]
    ('sx',   '=f8'), ('sy',   '=f8'), ('sz', '=f8'),
    ('pdgid', '=i4'), ('q', '=i2'),
    ('weight', '=f8'),
])
assert particle_message_dtype.itemsize == 121   # 3 (header) + 118 (particle_info_t)

CLIGHT = 299792458.0  # [m/s], same value as in the Fortran coupling


class FlukaIOError(RuntimeError):
    pass


class FlukaIOConnection:
    """Client side of a FlukaIO connection to a running flukaserver.

    Parameters
    ----------
    host, port : str, int
        Where the flukaserver listens (as written by it in network.nfo).
    timeout : float
        Maximum time in seconds to wait without receiving or sending any data.
    is_alive : callable, optional
        Called while waiting for data or for the server to read; if it returns False, the wait is aborted
        instead of running into the full timeout.
    poll_interval : float
        How often (in seconds) `is_alive` is checked while waiting.
    """

    def __init__(self, host, port, *, timeout=36000, is_alive=None, poll_interval=5.):
        self.timeout = timeout
        self.is_alive = is_alive
        self.poll_interval = poll_interval
        self._buffer = bytearray()
        try:
            self._sock = socket.create_connection((host, int(port)), timeout=min(timeout, 60))
        except OSError as error:
            raise FlukaIOError(f"Cannot connect to the FLUKA server at {host}:{port} "
                             + f"({error}).") from error
        self._sock.setsockopt(socket.IPPROTO_TCP, socket.TCP_NODELAY, 1)
        self._sock.settimeout(min(self.timeout, self.poll_interval))
        self._handshake()

    def __repr__(self):
        return f"<FlukaIOConnection ({'open' if self.connected else 'closed'})>"

    @property
    def connected(self):
        return self._sock is not None


    # ======================
    # === Public methods ===
    # ======================

    def send_npart(self, npart):
        """Send the maximum particle ID. Mandatory, as first message after the handshake."""
        self._send(_msg_int.pack(_msg_int.size, N_INT, N_NPART, int(npart)))

    def send_brho(self, brho):
        """Send the reference magnetic rigidity. Mandatory, as second message after the
        handshake. In units of [GeV/c / e], as in the Fortran coupling."""
        self._send(_msg_dble.pack(_msg_dble.size, N_DBLE, N_BRHONO, float(brho)))

    def send_batch(self, turn, ipt, particles):
        """Send an insertion point, all particles, and an end of batch, in one go.

        `particles` is an array of dtype `particle_message_dtype`.
        """
        particles = np.asarray(particles, dtype=particle_message_dtype)
        if np.any(particles['size'] != particle_message_dtype.itemsize) \
        or np.any(particles['type'] != N_PART):
            raise FlukaIOError("Malformed particle messages (wrong size or type field).")
        self._send(_msg_ipt.pack(_msg_ipt.size, N_IPT, int(turn), int(ipt))
                 + particles.tobytes()
                 + _header.pack(_header.size, N_EOB))

    def receive_batch(self):
        """Wait for all particles returned by FLUKA, up to the end of batch.

        Returns an array of dtype `particle_message_dtype`.
        """
        batches = []
        while True:
            self._ensure(_header.size)
            size, mtype = _header.unpack_from(self._buffer)
            if mtype == N_PART:
                batches.append(self._pop_particles())
            elif mtype == N_EOB:
                self._pop_message()
                break
            else:
                self._fail(f"Unexpected message of type {mtype} while waiting for "
                         + f"particles from FLUKA.")
        if len(batches) == 0:
            return np.zeros(0, dtype=particle_message_dtype)
        return np.concatenate(batches)

    def close(self):
        """Send end of computation, wait for the server to echo it, and disconnect.

        Returns True if the server acknowledged the end of computation.
        """
        if self._sock is None:
            return False
        try:
            self._send(_header.pack(_header.size, N_END))
            while True:
                mtype, _ = self._pop_message()
                if mtype == N_END:
                    return True
        except (FlukaIOError, OSError):
            return False  # The server might already have closed the connection
        finally:
            self._disconnect()


    # =======================
    # === Private methods ===
    # =======================

    def _handshake(self):
        self._send(_msg_hsk.pack(_msg_hsk.size, N_HSK, FLUKAIO_MAJOR_VERSION,
                                 FLUKAIO_MINOR_VERSION, HANDSHAKE_KEY))
        mtype, payload = self._pop_message()
        if mtype != N_HSK or len(payload) != _msg_hsk.size - _header.size:
            self._fail(f"Invalid handshake reply from FLUKA server (message type {mtype}).")
        major, minor, key = struct.unpack('=HHI', payload)
        if major != FLUKAIO_MAJOR_VERSION or key != HANDSHAKE_KEY:
            self._fail(f"Incompatible FlukaIO server (version {major}.{minor}, "
                     + f"expected {FLUKAIO_MAJOR_VERSION}.x).")

    def _send(self, data):
        # The socket times out every poll_interval (to check is_alive). FLUKA reads one particle
        # at a time and simulates it before reading the next, so sending a batch larger than the
        # socket buffers can block much longer: wait like _ensure does, up to the full timeout
        if self._sock is None:
            raise FlukaIOError("Not connected to the FLUKA server.")
        view = memoryview(data)
        last_sent = monotonic()
        while view:
            try:
                sent = self._sock.send(view)
            except socket.timeout:
                if self.is_alive is not None and not self.is_alive():
                    self._fail("The FLUKA server died while sending data.")
                if monotonic() - last_sent > self.timeout:
                    self._fail(f"Timed out after {self.timeout}s while sending data "
                             + f"to the FLUKA server.")
                continue
            except OSError as error:
                self._fail(f"Failed to send data to the FLUKA server ({error}).", error)
            view = view[sent:]
            last_sent = monotonic()

    def _ensure(self, nbytes):
        # Read from the socket until the buffer holds at least nbytes
        if self._sock is None:
            raise FlukaIOError("Not connected to the FLUKA server.")
        last_data = monotonic()
        while len(self._buffer) < nbytes:
            try:
                chunk = self._sock.recv(max(1 << 16, nbytes - len(self._buffer)))
            except socket.timeout:
                if self.is_alive is not None and not self.is_alive():
                    self._fail("The FLUKA server died while waiting for data.")
                if monotonic() - last_data > self.timeout:
                    self._fail(f"Timed out after {self.timeout}s while waiting for data "
                             + f"from the FLUKA server.")
                continue
            except OSError as error:
                self._fail(f"Failed to receive data from the FLUKA server ({error}).", error)
            if len(chunk) == 0:
                self._fail("The FLUKA server closed the connection unexpectedly.")
            self._buffer += chunk
            last_data = monotonic()

    def _pop_message(self):
        self._ensure(_header.size)
        size, mtype = _header.unpack_from(self._buffer)
        if size < _header.size:
            self._fail(f"Corrupt message from FLUKA server (size {size}).")
        self._ensure(size)
        payload = bytes(self._buffer[_header.size:size])
        del self._buffer[:size]
        return mtype, payload

    def _pop_particles(self):
        # Take all consecutive N_PART messages currently available (at least one)
        itemsize = particle_message_dtype.itemsize
        self._ensure(itemsize)
        n = len(self._buffer) // itemsize
        # Copy out of the buffer at once: a live numpy view would block resizing it
        parts = np.frombuffer(bytes(self._buffer[:n*itemsize]), dtype=particle_message_dtype)
        # The first record that is not a particle (typically the EOB) ends the run.
        # Records after it are not aligned with message boundaries and are ignored.
        not_part = parts['type'] != N_PART
        if np.any(not_part):
            n = int(np.argmax(not_part))
            parts = parts[:n]
        if np.any(parts['size'] != itemsize):
            self._fail("Corrupt particle message from FLUKA server (wrong size). "
                     + "Is the server using the same FlukaIO version?")
        del self._buffer[:n*itemsize]
        return parts.copy()

    def _fail(self, message, error=None):
        # Any protocol error leaves the stream in an unknown state: drop the connection
        self._disconnect()
        raise FlukaIOError(message) from error

    def _disconnect(self):
        if self._sock is not None:
            try:
                self._sock.close()
            finally:
                self._sock = None
                self._buffer = bytearray()


# ========================
# === Unit conversions ===
# ========================
# The arrays prepared in track.py use the SixTrack units of the Fortran coupling
# ([mm], [1e-3], [MeV]). The conversions below are the same as in mod_fluka.f90.

def to_flukaio(data, npart, beta0):
    """Convert the first `npart` entries of the track.py data arrays into FlukaIO
    particle messages."""
    msg = np.zeros(npart, dtype=particle_message_dtype)
    msg['size']   = particle_message_dtype.itemsize
    msg['type']   = N_PART
    msg['id']     = data['pid'][:npart]
    msg['gen']    = data['ppid'][:npart]
    msg['weight'] = data['weight'][:npart]
    msg['x']      = data['x'][:npart] * 1.e-1     # [mm] -> [cm]
    msg['y']      = data['y'][:npart] * 1.e-1
    tx            = data['xp'][:npart] * 1.e-3    # [1e-3] -> director cosine
    ty            = data['yp'][:npart] * 1.e-3
    msg['tx']     = tx
    msg['ty']     = ty
    msg['tz']     = np.sqrt(1. - tx**2 - ty**2)
    msg['m']      = data['m'][:npart] * 1.e-3     # [MeV] -> [GeV]
    msg['pc']     = data['e'][:npart] * 1.e-3     # [MeV] -> [GeV], total energy
    msg['t']      = -data['zeta'][:npart] * 1.e-3 / (beta0*CLIGHT)   # [mm] -> [s]
    msg['pdgid']  = data['pdg_id'][:npart]
    msg['q']      = data['q'][:npart]
    msg['sx']     = data['spin_x'][:npart]
    msg['sy']     = data['spin_y'][:npart]
    msg['sz']     = data['spin_z'][:npart]
    return msg


def from_flukaio(msg, length, beta0):
    """Convert FlukaIO particle messages back into track.py data arrays.

    `length` is the full length of the FLUKA insertion in [m].
    """
    return {
        'x':      msg['x'] * 1.e1,                # [cm] -> [mm]
        'xp':     msg['tx'] * 1.e3,               # director cosine -> [1e-3]
        'y':      msg['y'] * 1.e1,
        'yp':     msg['ty'] * 1.e3,
        'zeta':   (length - beta0*(msg['t']*CLIGHT)) * 1.e3,   # [s] -> [mm]
        'e':      msg['pc'] * 1.e3,               # [GeV] -> [MeV]
        'm':      msg['m'] * 1.e3,
        'q':      msg['q'].astype(np.int16),
        'pdg_id': msg['pdgid'].astype(np.int32),
        'pid':    msg['id'].astype(np.int32),
        'ppid':   msg['gen'].astype(np.int32),
        'weight': msg['weight'].astype(np.float64),
        'spin_x': msg['sx'].astype(np.float64),
        'spin_y': msg['sy'].astype(np.float64),
        'spin_z': msg['sz'].astype(np.float64),
    }
