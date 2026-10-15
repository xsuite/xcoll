# copyright ############################### #
# This file is part of the Xcoll package.   #
# Copyright (c) CERN, 2026.                 #
# ######################################### #

# Tests of the pure-Python FlukaIO client against a fake FLUKA server.
# These need neither FLUKA nor a compiler. The fake server decodes messages with
# its own struct formats (from Message.h / ParticleInfo.h in the FlukaIO
# sources), independently of the numpy dtype used by the client.

import socket
import struct
import threading
import time

import numpy as np
import pytest

from xcoll.scattering_routines.fluka.flukaio import (FlukaIOConnection, FlukaIOError,
                                                     to_flukaio, from_flukaio, CLIGHT)


HEADER = struct.Struct('=HB')
PART   = struct.Struct('=HBII12dihd')   # header, id, gen, x y z tx ty tz m pc t sx sy sz, pdgid, q, weight
FIELDS = ['id', 'gen', 'x', 'y', 'z', 'tx', 'ty', 'tz', 'm', 'pc', 't',
          'sx', 'sy', 'sz', 'pdgid', 'q', 'weight']


class FakeFlukaServer:
    """Follows the message sequence of flukaserver. `on_batch(particles)` returns the
    list of particle dicts to send back; returning None closes the connection.
    `pause`: seconds without reading after the first particle of each batch, like FLUKA
    simulating showers (it reads one particle per call of SOURCE); with a small receive
    buffer, so that the client cannot write a large batch before the server reads again."""

    def __init__(self, on_batch=None, hsk_major=3, reply_hsk=True, pause=0.):
        self.on_batch = on_batch if on_batch is not None else (lambda parts: parts)
        self.hsk_major = hsk_major
        self.reply_hsk = reply_hsk
        self.pause = pause
        self.received = {'npart': None, 'brho': None, 'ipt': [], 'batches': [], 'end': False}
        self._listener = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
        if pause:
            self._listener.setsockopt(socket.SOL_SOCKET, socket.SO_RCVBUF, 4096)
        self._listener.bind(('localhost', 0))
        self._listener.listen(1)
        self.port = self._listener.getsockname()[1]
        self._thread = threading.Thread(target=self._serve, daemon=True)
        self._thread.start()

    def join(self):
        self._thread.join(timeout=10)

    def _recv_exact(self, conn, n):
        data = b''
        while len(data) < n:
            chunk = conn.recv(n - len(data))
            if not chunk:
                raise ConnectionError
            data += chunk
        return data

    def _recv_message(self, conn):
        header = self._recv_exact(conn, HEADER.size)
        size, mtype = HEADER.unpack(header)
        return mtype, header + self._recv_exact(conn, size - HEADER.size)

    def _serve(self):
        conn, _ = self._listener.accept()
        try:
            mtype, msg = self._recv_message(conn)
            assert mtype == 6
            _, _, major, minor, key = struct.unpack('=HBHHI', msg)
            if not self.reply_hsk:
                return
            conn.sendall(struct.pack('=HBHHI', 11, 6, self.hsk_major, 1, key))
            mtype, msg = self._recv_message(conn)
            assert mtype == 7
            self.received['npart'] = struct.unpack('=HBHi', msg)[3]
            mtype, msg = self._recv_message(conn)
            assert mtype == 8
            self.received['brho'] = struct.unpack('=HBHd', msg)[3]
            batch = []
            while True:
                mtype, msg = self._recv_message(conn)
                if mtype == 5:
                    self.received['ipt'].append(struct.unpack('=HBIH', msg)[2:])
                    batch = []
                elif mtype == 1:
                    batch.append(dict(zip(FIELDS, PART.unpack(msg)[2:])))
                    if self.pause and len(batch) == 1:
                        time.sleep(self.pause)
                elif mtype == 2:
                    self.received['batches'].append(batch)
                    reply = self.on_batch(batch)
                    if reply is None:
                        return
                    out = b''.join(PART.pack(PART.size, 1, *[p[f] for f in FIELDS])
                                   for p in reply if isinstance(p, dict))
                    out += b''.join(p for p in reply if isinstance(p, bytes))
                    conn.sendall(out + HEADER.pack(3, 2))
                elif mtype == 3:
                    self.received['end'] = True
                    conn.sendall(HEADER.pack(3, 3))
                    return
        except ConnectionError:
            pass
        finally:
            conn.close()
            self._listener.close()


def _make_data(n, seed=0):
    rng = np.random.default_rng(seed)
    data = {'x': rng.normal(0, 1, n), 'xp': rng.normal(0, .01, n),
            'y': rng.normal(0, 1, n), 'yp': rng.normal(0, .01, n),
            'zeta': rng.normal(0, 10, n), 'e': rng.normal(6.8e6, 1e3, n),
            'm': np.full(n, 938.27208816), 'q': np.ones(n, dtype=np.int16),
            'pdg_id': np.full(n, 2212, dtype=np.int32),
            'pid': np.arange(1, n+1, dtype=np.int32), 'weight': rng.uniform(.5, 1, n),
            'spin_x': np.zeros(n), 'spin_y': np.zeros(n), 'spin_z': np.zeros(n)}
    data['ppid'] = data['pid'].copy()
    return data


@pytest.mark.parametrize('num_part', [1, 300, 5000])
def test_session(num_part):
    beta0 = 0.99999999
    length = 1.2
    def on_batch(parts):
        # Every particle loses 1 GeV and moves 1 cm; the first one creates a neutron
        reply = [{**p, 'x': p['x'] + 1., 'pc': p['pc'] - 1.} for p in parts]
        reply.append({**parts[0], 'id': 10_000 + len(parts), 'gen': parts[0]['id'],
                      'm': 0.93956542, 'pc': 1., 'pdgid': 2112, 'q': 0, 'weight': .5})
        return reply

    server = FakeFlukaServer(on_batch)
    conn = FlukaIOConnection('localhost', server.port, timeout=10)
    conn.send_npart(num_part)
    conn.send_brho(6800.)
    data = _make_data(num_part)
    for turn in [1, 2]:
        conn.send_batch(turn, 7, to_flukaio(data, num_part, beta0))
        back = from_flukaio(conn.receive_batch(), length, beta0)
        assert len(back['x']) == num_part + 1
        assert np.allclose(back['x'][:-1], data['x'] + 10., rtol=0, atol=1e-12)
        assert np.allclose(back['e'][:-1], data['e'] - 1000., rtol=1e-15, atol=0)
        assert np.allclose(back['zeta'][:-1], data['zeta'] + length*1000., rtol=0, atol=1e-9)
        for kk in ['y', 'xp', 'yp', 'm', 'weight']:
            assert np.allclose(back[kk][:-1], data[kk], rtol=1e-15, atol=0)
        for kk in ['q', 'pdg_id', 'pid', 'ppid']:
            assert np.array_equal(back[kk][:-1], data[kk])
        assert back['pid'][-1] == 10_000 + num_part
        assert back['ppid'][-1] == 1
        assert back['pdg_id'][-1] == 2112
        assert back['q'][-1] == 0
    assert conn.close()
    server.join()

    rec = server.received
    assert rec['npart'] == num_part
    assert rec['brho'] == 6800.
    assert rec['ipt'] == [(1, 7), (2, 7)]
    assert rec['end']
    first = rec['batches'][0][0]
    assert first['id'] == 1 and first['gen'] == 1
    assert first['x'] == data['x'][0] * 0.1
    assert first['tx'] == data['xp'][0] * 1.e-3
    assert np.isclose(first['tx']**2 + first['ty']**2 + first['tz']**2, 1., rtol=1e-15)
    assert first['pc'] == data['e'][0] * 1.e-3
    assert first['t'] == -data['zeta'][0] * 1.e-3 / (beta0*CLIGHT)
    assert first['pdgid'] == 2212 and first['q'] == 1


def test_empty_return():
    server = FakeFlukaServer(lambda parts: [])  # everything absorbed
    conn = FlukaIOConnection('localhost', server.port, timeout=10)
    conn.send_npart(10)
    conn.send_brho(1.)
    conn.send_batch(1, 1, to_flukaio(_make_data(10), 10, 0.9))
    assert len(conn.receive_batch()) == 0
    assert conn.close()
    server.join()


def test_incompatible_version():
    server = FakeFlukaServer(hsk_major=2)
    with pytest.raises(FlukaIOError, match='Incompatible FlukaIO server'):
        FlukaIOConnection('localhost', server.port, timeout=10)
    server.join()


def test_connection_refused():
    sock = socket.socket()
    sock.bind(('localhost', 0))
    port = sock.getsockname()[1]
    sock.close()
    with pytest.raises(FlukaIOError, match='Cannot connect'):
        FlukaIOConnection('localhost', port, timeout=10)


def test_server_closes_during_batch():
    server = FakeFlukaServer(lambda parts: None)
    conn = FlukaIOConnection('localhost', server.port, timeout=10)
    conn.send_npart(10)
    conn.send_brho(1.)
    conn.send_batch(1, 1, to_flukaio(_make_data(10), 10, 0.9))
    with pytest.raises(FlukaIOError, match='closed the connection'):
        conn.receive_batch()
    assert not conn.connected
    assert not conn.close()
    server.join()


def test_unexpected_message():
    ipt = struct.pack('=HBIH', 9, 5, 1, 1)
    server = FakeFlukaServer(lambda parts: parts[:2] + [ipt])
    conn = FlukaIOConnection('localhost', server.port, timeout=10)
    conn.send_npart(10)
    conn.send_brho(1.)
    conn.send_batch(1, 1, to_flukaio(_make_data(10), 10, 0.9))
    with pytest.raises(FlukaIOError, match='Unexpected message of type 5'):
        conn.receive_batch()
    assert not conn.connected


def test_dead_server_and_timeout():
    hang = threading.Event()
    def on_batch(parts):
        hang.wait(10)  # never answers in time
        return None
    # The server process "dies": detected at the next poll, without waiting for the timeout
    alive = [True]
    server = FakeFlukaServer(on_batch)
    conn = FlukaIOConnection('localhost', server.port, timeout=100, poll_interval=0.1,
                             is_alive=lambda: alive[0])
    conn.send_npart(10)
    conn.send_brho(1.)
    conn.send_batch(1, 1, to_flukaio(_make_data(10), 10, 0.9))
    alive[0] = False
    with pytest.raises(FlukaIOError, match='died'):
        conn.receive_batch()
    hang.set()
    server.join()

    # Plain timeout
    hang.clear()
    server = FakeFlukaServer(on_batch)
    conn = FlukaIOConnection('localhost', server.port, timeout=0.5, poll_interval=0.1)
    conn.send_npart(10)
    conn.send_brho(1.)
    conn.send_batch(1, 1, to_flukaio(_make_data(10), 10, 0.9))
    with pytest.raises(FlukaIOError, match='Timed out'):
        conn.receive_batch()
    hang.set()
    server.join()


def test_slow_server_large_batch():
    # A batch larger than the socket buffers, to a server that stops reading for longer than
    # poll_interval: sending must wait for it (up to the timeout), not fail after poll_interval
    num_part = 100_000   # 12 MB
    server = FakeFlukaServer(lambda parts: parts[:3], pause=1.)
    conn = FlukaIOConnection('localhost', server.port, timeout=10, poll_interval=0.1)
    conn.send_npart(num_part)
    conn.send_brho(1.)
    conn.send_batch(1, 1, to_flukaio(_make_data(num_part), num_part, 0.9))
    assert len(conn.receive_batch()) == 3
    assert conn.close()
    server.join()
    assert len(server.received['batches'][0]) == num_part


def test_dead_server_and_timeout_while_sending():
    num_part = 100_000
    # The server process "dies" while the client is still sending
    alive = [True]
    server = FakeFlukaServer(pause=10.)
    conn = FlukaIOConnection('localhost', server.port, timeout=100, poll_interval=0.1,
                             is_alive=lambda: alive[0])
    conn.send_npart(num_part)
    conn.send_brho(1.)
    threading.Timer(0.5, lambda: alive.__setitem__(0, False)).start()
    with pytest.raises(FlukaIOError, match='died'):
        conn.send_batch(1, 1, to_flukaio(_make_data(num_part), num_part, 0.9))
    assert not conn.connected

    # Plain timeout: no progress for longer than timeout
    server = FakeFlukaServer(pause=10.)
    conn = FlukaIOConnection('localhost', server.port, timeout=0.5, poll_interval=0.1)
    conn.send_npart(num_part)
    conn.send_brho(1.)
    with pytest.raises(FlukaIOError, match='Timed out'):
        conn.send_batch(1, 1, to_flukaio(_make_data(num_part), num_part, 0.9))


def test_conversion_roundtrip():
    beta0 = 0.9999
    data = _make_data(1000, seed=3)
    msg = to_flukaio(data, 1000, beta0)
    back = from_flukaio(msg, 0., beta0)
    for kk in ['x', 'xp', 'y', 'yp', 'zeta', 'e', 'm', 'weight']:
        assert np.allclose(back[kk], data[kk], rtol=1e-14, atol=1e-14)
    for kk in ['q', 'pdg_id', 'pid', 'ppid']:
        assert np.array_equal(back[kk], data[kk])
