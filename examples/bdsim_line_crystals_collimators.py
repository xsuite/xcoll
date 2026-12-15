# copyright ############################### #
# This file is part of the Xcoll package.   #
# Copyright (c) CERN, 2025.                 #
# ######################################### #

# Four BDSIM crystals (one per direction) followed by a horizontal and a
# vertical BDSIM tungsten collimator, all in one Xsuite line.
#
#   1 m drift | 4 crystals (2 mm Si) | 10 m drift | H coll (1 m W) | V coll (1 m W)
#
# The crystals are 2 mm wide and 2 mm high, so they form a cross that does not
# overlap in the transverse plane:
#   crystal_xp: x in [+1, +3] mm, |y| < 1 mm, bends towards +x
#   crystal_xm: x in [-3, -1] mm, |y| < 1 mm, bends towards -x
#   crystal_yp: y in [+1, +3] mm, |x| < 1 mm, bends towards +y
#   crystal_ym: y in [-3, -1] mm, |x| < 1 mm, bends towards -y
#
# Two bunches are tracked (BDSIM can only be started once per Python process,
# so both are tracked with the same engine):
#   1. a uniform beam covering all crystals, with zero angle
#   2. four beamlets, one at the center of each crystal, with an angular
#      spread from -70 to +70 urad in the bending plane (angular scan)

import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

import xtrack as xt
import xcoll as xc


np.random.seed(1336)

p_ref = xt.Particles(pdg_id=2212, p0c=6.8e12)

L_drift_1     = 1.0      # m, drift before the crystals
L_drift_2     = 10.0     # m, drift between crystals and collimators
crystal_len   = 0.002    # m
crystal_width = 0.002    # m, along the bending plane
crystal_height= 0.002    # m, perpendicular to the bending plane
crystal_jaw   = 0.001    # m, distance of the inner crystal face from the axis
bending_angle = 50e-6    # rad
coll_len      = 1.0      # m
coll_jaw      = 0.001    # m, half gap


# ============================================================================
# Line
# ============================================================================

def make_crystal(angle, side):
    return xc.BdsimCrystal(length=crystal_len, material='Si', lattice='strip',
                           bending_angle=bending_angle, width=crystal_width,
                           height=crystal_height, angle=angle, side=side,
                           jaw=crystal_jaw if side == 'left' else -crystal_jaw)

elements = {
    'drift_1':    xt.Drift(length=L_drift_1),
    'crystal_xp': make_crystal(angle=0,  side='left'),    # x = +1 mm, bends to +x
    'crystal_xm': make_crystal(angle=0,  side='right'),   # x = -1 mm, bends to -x
    'crystal_yp': make_crystal(angle=90, side='left'),    # y = +1 mm, bends to +y
    'crystal_ym': make_crystal(angle=90, side='right'),   # y = -1 mm, bends to -y
    'drift_2':    xt.Drift(length=L_drift_2),
    'coll_h':     xc.BdsimCollimator(length=coll_len, jaw=coll_jaw, angle=0,  material='W'),
    'coll_v':     xc.BdsimCollimator(length=coll_len, jaw=coll_jaw, angle=90, material='W'),
}
line = xt.Line(elements=list(elements.values()), element_names=list(elements.keys()))
line.particle_ref = p_ref
line.build_tracker()

# Crystals automatically select the 'completechannellingfastsimregular' physics list
xc.bdsim.engine.start(line=line, particle_ref=p_ref)


# ============================================================================
# Tracking
# ============================================================================

def track(part, npart):
    """Track through the line, and record the angles of the primaries just
    after the crystals (before the 10 m drift).

    Rows get reordered and secondaries get added during tracking, so all
    results are indexed by particle_id (primaries have particle_id < npart).
    """
    # Crystals
    line.track(part, ele_stop='drift_2')
    after_crystals = _primaries(part, npart)

    # 10 m drift and collimators
    line.track(part, ele_start='drift_2')
    return after_crystals, _primaries(part, npart)


def _primaries(part, npart):
    """Copy of the primary data, indexed by particle_id."""
    mask = (part.particle_id >= 0) & (part.particle_id < npart)
    pid  = part.particle_id[mask]
    out  = {}
    for nn in ['x', 'y', 'px', 'py', 'state', 'at_element']:
        arr = np.full(npart, np.nan if nn in ['x', 'y', 'px', 'py'] else -1)
        arr[pid] = getattr(part, nn)[mask]
        out[nn] = arr
    out['alive'] = out['state'] > 0
    return out


def build_particles(x, px, y, py):
    npart = len(x)
    return xt.Particles(x=x, px=px, y=y, py=py, zeta=np.zeros(npart),
                        delta=np.zeros(npart), p0c=p_ref.p0c[0],
                        pdg_id=p_ref.pdg_id[0], _capacity=5*npart)


# ---- Bunch 1: uniform beam over all crystals, no angle ---------------------
npart_1 = 20_000
half_size = crystal_jaw + crystal_width + 0.5e-3    # 3.5 mm
x1 = np.random.uniform(-half_size, half_size, npart_1)
y1 = np.random.uniform(-half_size, half_size, npart_1)
part1 = build_particles(x=x1, px=np.zeros(npart_1), y=y1, py=np.zeros(npart_1))
init1 = _primaries(part1, npart_1)

print(f"Tracking bunch 1 ({npart_1} particles)...")
crys1, end1 = track(part1, npart_1)


# ---- Bunch 2: one beamlet per crystal, angular scan -------------------------
npart_per_beamlet = 5_000
theta_max  = 70e-6      # rad
spread     = 1e-6       # m, negligible spot size
center     = crystal_jaw + crystal_width/2   # 2 mm, middle of the crystal

# (x, y) of the crystal center, and the plane of the angular scan
beamlets = {
    'crystal_xp': ( center,  0.,     'x'),
    'crystal_xm': (-center,  0.,     'x'),
    'crystal_yp': ( 0.,      center, 'y'),
    'crystal_ym': ( 0.,     -center, 'y'),
}

x2, px2, y2, py2, beamlet_of = [], [], [], [], []
for ii, (name, (xc_, yc_, plane)) in enumerate(beamlets.items()):
    n      = npart_per_beamlet
    theta  = np.random.uniform(-theta_max, theta_max, n)
    px_    = theta if plane == 'x' else np.zeros(n)
    py_    = theta if plane == 'y' else np.zeros(n)
    # Aim at the crystal center at the crystal entrance (after the 1 m drift)
    x2.append(xc_ - px_*L_drift_1 + np.random.normal(0, spread, n))
    y2.append(yc_ - py_*L_drift_1 + np.random.normal(0, spread, n))
    px2.append(px_)
    py2.append(py_)
    beamlet_of.append(np.full(n, ii))
x2, px2, y2, py2 = (np.concatenate(v) for v in (x2, px2, y2, py2))
beamlet_of = np.concatenate(beamlet_of)   # indexed by particle_id
npart_2 = len(x2)
part2 = build_particles(x=x2, px=px2, y=y2, py=py2)
init2 = _primaries(part2, npart_2)

print(f"Tracking bunch 2 ({npart_2} particles)...")
crys2, end2 = track(part2, npart_2)

xc.bdsim.engine.stop()


# ============================================================================
# Plots
# ============================================================================

# ---- Angular scan: outgoing vs incoming angle, just after the crystals -----
fig, axs = plt.subplots(2, 2, figsize=(12, 10))
for ii, (ax, (name, (_, _, plane))) in enumerate(zip(axs.flat, beamlets.items())):
    angle  = 'px' if plane == 'x' else 'py'
    mask   = (beamlet_of == ii) & crys2['alive']
    th_in  = init2[angle][mask]*1e6
    th_out = crys2[angle][mask]*1e6
    lim = theta_max*1e6
    ax.hist2d(th_in, th_out, bins=[140, 200],
              range=[[-lim, lim], [-lim - 80, lim + 80]], norm=mpl.colors.LogNorm())
    ax.plot([-lim, lim], [-lim, lim], 'k--', lw=0.5)   # no deflection
    ax.set_xlabel(rf'$\theta_{{{plane},in}}$ [$\mu$rad]')
    ax.set_ylabel(rf'$\theta_{{{plane},out}}$ [$\mu$rad]')
    ax.set_title(f'{name} ({mask.sum()} of {npart_per_beamlet} survived)')
fig.suptitle('Angular scan, angles just after the crystals')
fig.tight_layout()


# ---- Alive vs lost on an (x, y) map, after the collimators ------------------
def draw_layout(ax):
    """Outline the crystals (at the crystal location) and the collimator gap."""
    w, h, j = crystal_width*1e3, crystal_height*1e3, crystal_jaw*1e3
    for x0, y0, dx, dy in [( j, -h/2, w, h), (-j-w, -h/2, w, h),
                           (-h/2,  j, h, w), (-h/2, -j-w, h, w)]:
        ax.add_patch(Rectangle((x0, y0), dx, dy, fill=False, ec='C0', lw=1))
    g = coll_jaw*1e3
    ax.add_patch(Rectangle((-g, -g), 2*g, 2*g, fill=False, ec='k', ls='--', lw=1))

def plot_fate(init, end, title):
    names = np.array(line.element_names)
    lost  = ~end['alive']
    fig, axs = plt.subplots(1, 2, figsize=(14, 6.5))

    # Left: initial position of each primary, colored by where it ended up
    ax = axs[0]
    ax.scatter(init['x'][~lost]*1e3, init['y'][~lost]*1e3, s=1, c='green',
               label=f'alive ({(~lost).sum()})')
    for nn in np.unique(end['at_element'][lost]):
        mask = lost & (end['at_element'] == nn)
        ax.scatter(init['x'][mask]*1e3, init['y'][mask]*1e3, s=1,
                   label=f'lost in {names[int(nn)]} ({mask.sum()})')
    draw_layout(ax)
    ax.set_title('Initial position, by fate after the collimators')

    # Right: position at the end of the line of the surviving primaries
    ax = axs[1]
    ax.scatter(end['x'][~lost]*1e3, end['y'][~lost]*1e3, s=1, c='green',
               label=f'alive ({(~lost).sum()})')
    draw_layout(ax)
    ax.set_title('Surviving primaries after the collimators')

    for ax in axs:
        ax.set_xlabel('x [mm]')
        ax.set_ylabel('y [mm]')
        ax.set_aspect('equal')
        ax.legend(markerscale=8, fontsize=8, loc='upper right')
    fig.suptitle(title)
    fig.tight_layout()

plot_fate(init1, end1, 'Bunch 1: uniform beam')
plot_fate(init2, end2, 'Bunch 2: angular-scan beamlets')

plt.show()


####

alive = crys1['alive']
px_f  = crys1['px'][alive]*1e6
py_f  = crys1['py'][alive]*1e6

fig, axs = plt.subplots(1, 3, figsize=(16, 4.5))

axs[0].hist(px_f, bins=200, histtype='step', label=r"$p_x$")
axs[0].hist(py_f, bins=200, histtype='step', label=r"$p_y$")
axs[0].set_xlabel(r'final angle [$\mu$rad]')
axs[0].set_ylabel('count')
axs[0].set_yscale('log')
axs[0].legend()

h = axs[1].hist2d(px_f, py_f, bins=200, norm=mpl.colors.LogNorm())
fig.colorbar(h[3], ax=axs[1])
axs[1].set_xlabel(r'$p_x$ [$\mu$rad]')
axs[1].set_ylabel(r'$p_y$ [$\mu$rad]')
axs[1].set_aspect('equal')

# Final angle vs initial position: shows which part of the beam got which kick
sc = axs[2].scatter(init1['x'][alive]*1e3, init1['y'][alive]*1e3, s=1,
                    c=np.hypot(px_f, py_f), cmap='viridis')
fig.colorbar(sc, ax=axs[2], label=r'$|\theta|$ [$\mu$rad]')
draw_layout(axs[2])
axs[2].set_xlabel('initial x [mm]')
axs[2].set_ylabel('initial y [mm]')
axs[2].set_aspect('equal')

fig.suptitle(f'Bunch 1: final angles of the surviving primaries ({alive.sum()})')
fig.tight_layout()
plt.show()

#####

import os, sys, ctypes, contextlib

@contextlib.contextmanager
def bdsim_to_log(logfile='/tmp/bdsim_output.log'):
    """Send everything written to the process stdout (Geant4/BDSIM C++ output
    included) to `logfile` while inside the block."""
    libc = ctypes.CDLL(None)
    sys.stdout.flush(); libc.fflush(None)
    saved = os.dup(1)
    with open(logfile, 'a') as f:
        os.dup2(f.fileno(), 1)
        try:
            yield
        finally:
            sys.stdout.flush(); libc.fflush(None)
            os.dup2(saved, 1)
            os.close(saved)

def channeling_stats(order, label):
    x, px, y, py, which = [], [], [], [], []
    for name in order:
        xc_, yc_, plane = beamlets[name]
        n     = npart_per_beamlet
        theta = np.random.uniform(-theta_max, theta_max, n)
        px_   = theta if plane == 'x' else np.zeros(n)
        py_   = theta if plane == 'y' else np.zeros(n)
        x.append(xc_ - px_*L_drift_1 + np.random.normal(0, spread, n))
        y.append(yc_ - py_*L_drift_1 + np.random.normal(0, spread, n))
        px.append(px_); py.append(py_); which.append(np.full(n, name))
    x, px, y, py, which = (np.concatenate(v) for v in (x, px, y, py, which))
    part = build_particles(x=x, px=px, y=y, py=py)
    init = _primaries(part, len(x))
    with bdsim_to_log():
        crys, _ = track(part, len(x))

    lines = [f"{label}: beamlet order in the bunch = {order}"]
    for name in beamlets:
        _, _, plane = beamlets[name]
        ang  = 'px' if plane == 'x' else 'py'
        sel  = which == name
        m    = sel & crys['alive']
        sign = 1 if name.endswith('p') else -1
        dth  = sign*(crys[ang][m] - init[ang][m])*1e6
        th   = sign*init[ang][m]*1e6
        chan = np.sum((np.abs(th) < 2) & (dth > 40) & (dth < 60))
        vr   = np.sum((th > -40) & (th < -10) & (dth < -5))
        lines.append(f"  {name}: alive {m.sum():4d}/{sel.sum()}, "
                     f"NaN angles {np.isnan(crys[ang][sel]).sum():4d}, "
                     f"channeled {chan:4d}, volume reflected {vr:4d}, "
                     f"median dth {np.median(dth) if m.any() else np.nan:+.2f} urad")
    return '\n'.join(lines), crys

npart_per_beamlet = 500
theta_max  = 7e-6      # rad
spread     = 1e-6       # m, negligible spot size
center     = crystal_jaw + crystal_width/2   # 2 mm, middle of the crystal

report0, crys00 = channeling_stats(['crystal_xp', 'crystal_xm', 'crystal_yp', 'crystal_ym'], 'Original')
report1, crys01 = channeling_stats(['crystal_ym', 'crystal_yp', 'crystal_xm', 'crystal_xp'], 'Reversed')
print(report0)
print(report1)

bins = np.linspace(-150, 150, 301)   # urad

runs = {'example run (crys2)': crys2, 'original order (crys00)': crys00,
        'reversed order (crys01)': crys01}

fig, axs = plt.subplots(1, 2, figsize=(14, 5), sharey=True)
for ax, ang in zip(axs, ['px', 'py']):
    for label, c in runs.items():
        vals = c[ang][c['alive']]*1e6
        ax.hist(vals[np.isfinite(vals)], bins=bins, histtype='step', lw=1.2, label=label)
    ax.set_xlabel(rf'{ang} after the crystals [$\mu$rad]')
    ax.set_yscale('log')
    ax.legend(fontsize=8)
axs[0].set_ylabel('count')
fig.tight_layout()
plt.show()

def stats_right_after_own_crystal(n_per=500):
    names = list(line.element_names)
    lines = []
    for name, (xc_, yc_, plane) in beamlets.items():
        theta = np.random.uniform(-theta_max, theta_max, n_per)
        px_ = theta if plane == 'a' else np.zeros(n_per)
        py_ = theta if plane == 'a' else np.zeros(n_per)
        part = build_particles(x=xc_ - px_*L_drift_1 + np.random.normal(0, spread, n_per), px=px_,
                               y=yc_ - py_*L_drift_1 + np.random.normal(0, spread, n_per), py=py_)
        init = _primaries(part, n_per)
        i = names.index(name)
        with bdsim_to_log():
            line.track(part, ele_stop=i)            # drift + upstream crystals
            line.track(part, ele_start=i, ele_stop=i+1)   # only its own crystal
        after = _primaries(part, n_per)
        ang  = 'px' if plane == 'x' else 'py'
        sign = 1 if name.endswith('p') else -1
        m    = after['alive']
        th   = sign*init[ang][m]*1e6
        dth  = sign*(after[ang][m] - init[ang][m])*1e6
        chan = np.sum((np.abs(th) < 2) & (dth > 40) & (dth < 60))
        lines.append(f"  {name} (element {i}): channeled right after it = {chan}")
    return '\n'.join(lines)

report2 = stats_right_after_own_crystal()
print(report2)

def chan_count(name, part, init):
    _, _, plane = beamlets[name]
    ang  = 'px' if plane == 'x' else 'py'
    sign = 1 if name.endswith('p') else -1
    after = _primaries(part, len(init['x']))
    m   = after['alive']
    th  = sign*init[ang][m]*1e6
    dth = sign*(after[ang][m] - init[ang][m])*1e6
    return np.sum((np.abs(th) < 2) & (dth > 40) & (dth < 60))

def beamlet(name, n=500):
    xc_, yc_, _ = beamlets[name]
    part = build_particles(x=xc_ + np.random.normal(0, spread, n), px=np.zeros(n),
                           y=yc_ + np.random.normal(0, spread, n), py=np.zeros(n))
    return part, _primaries(part, n)

names = list(line.element_names)
idx = {nm: names.index(nm) for nm in beamlets}
out = []

with bdsim_to_log():
    for n_pre in [0, 1, 3]:
        # xp beamlet: n_pre passes through crystal_ym (which it misses), then crystal_xp
        part, init = beamlet('crystal_xp')
        for _ in range(n_pre):
            line.track(part, ele_start=idx['crystal_ym'], ele_stop=idx['crystal_ym'] + 1)
        line.track(part, ele_start=idx['crystal_xp'], ele_stop=idx['crystal_xp'] + 1)
        out.append(f"crystal_xp after {n_pre} upstream passes: {chan_count('crystal_xp', part, init)}")

        # ym beamlet: n_pre passes through crystal_xp (which it misses), then crystal_ym
        part, init = beamlet('crystal_ym')
        for _ in range(n_pre):
            line.track(part, ele_start=idx['crystal_xp'], ele_stop=idx['crystal_xp'] + 1)
        line.track(part, ele_start=idx['crystal_ym'], ele_stop=idx['crystal_ym'] + 1)
        out.append(f"crystal_ym after {n_pre} upstream passes: {chan_count('crystal_ym', part, init)}")

print('\n'.join(out))

fields = ['x', 'px', 'y', 'py', 'zeta', 'delta', 's', 'chi', 'charge_ratio',
          'ptau', 'rpp', 'rvv', 'p0c', 'beta0', 'at_element', 'state']

def what_changes(beamlet_name, through):
    part, _ = beamlet(beamlet_name)
    n = int(np.sum(part.state > 0))            # number of particles, not the capacity
    before = {f: np.array(getattr(part, f)[:n], dtype=float) for f in fields}
    pid_before = part.particle_id[:n].copy()
    with bdsim_to_log():
        line.track(part, ele_start=idx[through], ele_stop=idx[through] + 1)
    # rows may be reordered: align by particle_id
    m = (part.particle_id >= 0) & (part.particle_id < n)
    order = np.argsort(part.particle_id[m])
    after = {f: np.array(getattr(part, f)[m], dtype=float)[order] for f in fields}
    lines = [f"{beamlet_name} beamlet through {through}:"]
    for f in fields:
        d = after[f] - before[f][np.argsort(pid_before)]
        if np.any(d != 0):
            lines.append(f"   {f:13s} mean diff {np.mean(d):+.3e}   rms diff {np.std(d):.3e}   "
                         f"max |diff| {np.max(np.abs(d)):.3e}")
    return '\n'.join(lines)

print(what_changes('crystal_ym', 'crystal_xp'))   # helps channeling afterwards
print(what_changes('crystal_xp', 'crystal_ym'))   # does not help