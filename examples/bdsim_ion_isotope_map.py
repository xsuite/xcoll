# copyright ############################### #
# This file is part of the Xcoll Package.   #
# Copyright (c) CERN, 2025.                 #
# ######################################### #

# Isotope map of the fragments produced by an Os-192 beam in a tungsten collimator.
#
# A fully stripped Os-192 beam (at LHC rigidity, 6.8 Z TeV) hits a 10 cm tungsten
# jaw in BDSIM. All particles present after the collimator, alive or lost, are put
# in a 2D histogram of mass number A vs charge Z, with projections on A (top) and
# Z (right), together with the approximate valley of beta stability.
#
# Note that only what the BDSIM link returns can be shown:
#   - secondaries with a kinetic energy below relative_energy_cut times the
#     reference kinetic energy are not returned (a fragment carries roughly A/192
#     of the beam energy, so a cut of 1e-3 keeps all fragments down to protons);
#   - neutral particles (e.g. neutrons) are not returned.
# Particles without a nucleus (pions, kaons, electrons, ...) have A = 0 and are
# left out of the map.
# Lost particles are the primaries that did not survive the collimator (they keep
# their Os-192 identity, and only add to the A = 192, Z = 76 bin): secondaries are
# only returned by BDSIM when they leave the collimator.

import time
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

import xtrack as xt
import xcoll as xc
from xtrack.particles.pdg import get_pdg_id_ion, get_properties_from_pdg_id


np.random.seed(42)

# ============================================================================
# Settings
# ============================================================================

num_part           = 100_000
chunk_size         = 10_000       # ions per call to BDSIM (progress and memory)
capacity_factor    = 100         # slots per ion, for the returned secondaries (~70 on average)
relative_energy_cut = 1e-3
include_lost       = False        # also count the lost primaries

coll_length = 0.001              # m
coll_jaw    = 1e-3               # m, half gap
x_impact    = 1.5e-3             # m, beam centre: 0.5 mm into the jaw
spread      = 50e-6              # m, beam size in x and y

# Valley of stability, and the approximate half width (in Z) of the band of
# stable(-ish) isotopes around it
A_line = np.arange(1, 211)
Z_stab = A_line / (1.98 + 0.0155 * A_line**(2/3))
dZ     = 0.5 + 0.01*A_line       # ~0.5 for light nuclei, ~2.5 around A = 200


# ============================================================================
# Reference particle: fully stripped Os-192
# ============================================================================

A0, Z0 = 192, 76
# Nuclear mass from the atomic mass (AME2020), minus the electrons and their
# binding energy (as in Geant4), instead of the 192 u approximation
u_eV, me_eV  = 931.49410242e6, 0.51099895e6
atomic_mass  = 191.9614770 * u_eV
e_binding    = 14.4381*Z0**2.39 + 1.55468e-6*Z0**5.35            # eV
mass0        = atomic_mass - Z0*me_eV + e_binding

p_ref = xt.Particles(pdg_id=get_pdg_id_ion(A0, Z0), q0=Z0, mass0=mass0,
                     p0c=6.8e12*Z0)


# ============================================================================
# Collimator and BDSIM
# ============================================================================

coll = xc.BdsimCollimator(length=coll_length, jaw=coll_jaw, material='W')
xc.bdsim.engine.start(particle_ref=p_ref, elements=coll,
                      relative_energy_cut=relative_energy_cut, verbose=False)


# ============================================================================
# Tracking
# ============================================================================

LAST_INVALID_STATE = xt.particles.particles.LAST_INVALID_STATE

A_max, Z_max = 211, 90
counts  = np.zeros((A_max + 1, Z_max + 1), dtype=np.int64)  # counts[A, Z], all
counts_alive = np.zeros_like(counts)                       # counts[A, Z], alive only
n_alive = n_lost = n_no_nucleus = 0
props   = {}                                               # pdg_id -> (A, Z)

def build_chunk(n, capacity):
    return xt.Particles(x=x_impact + np.random.normal(0, spread, n),
                        y=np.random.normal(0, spread, n),
                        px=np.zeros(n), py=np.zeros(n), zeta=np.zeros(n),
                        delta=np.zeros(n), p0c=p_ref.p0c[0], mass0=p_ref.mass0,
                        q0=p_ref.q0, pdg_id=p_ref.pdg_id[0], _capacity=capacity)

print(f"Tracking {num_part} Os-192 ions through {coll_length*100:.0f} cm of W, "
      f"in chunks of {chunk_size}...")
t0 = time.time()
for start in range(0, num_part, chunk_size):
    n = min(chunk_size, num_part - start)
    factor = capacity_factor
    while True:
        part = build_chunk(n, factor*n)
        try:
            coll.track(part)
            break
        except RuntimeError as err:
            if 'Increase _capacity' not in str(err):
                raise
            factor *= 2
            print(f"    not enough slots for the secondaries: retrying this chunk "
                  f"with a capacity of {factor} per ion")

    # All particles, alive or lost: every slot that has been used
    used = part.state != LAST_INVALID_STATE
    if not include_lost:
        used &= part.state > 0
    pdg   = part.pdg_id[used]
    alive = part.state[used] > 0
    n_alive += int(np.sum(alive))
    n_lost  += int(np.sum(~alive))
    for pid, cnt in zip(*np.unique(pdg, return_counts=True)):
        pid = int(pid)
        if pid not in props:
            try:
                _, A, Z, _ = get_properties_from_pdg_id(pid)
            except Exception:
                A, Z = 0, 0
            props[pid] = (int(A), int(Z))
        A, Z = props[pid]
        if A < 1 or Z < 0 or A > A_max or Z > Z_max:
            n_no_nucleus += cnt
            continue
        counts[A, Z] += cnt
        counts_alive[A, Z] += int(np.sum(alive & (pdg == pid)))
    print(f"  {start + n:7d} / {num_part}  ({time.time() - t0:.0f} s)", flush=True)

xc.bdsim.engine.stop(clean=True)

print(f"{n_alive + n_lost} particles in total: {n_alive} alive, {n_lost} lost; "
      f"{n_no_nucleus} without a nucleus (not shown).")

# Os-192 (the beam ions), and Os-191: the same Z with one neutron less, i.e. the
# ions that lost a neutron (e.g. electromagnetic or nuclear dissociation)
n_os192, n_os192_alive = counts[A0, Z0], counts_alive[A0, Z0]
n_os191, n_os191_alive = counts[A0 - 1, Z0], counts_alive[A0 - 1, Z0]
print(f"Os-{A0}: {n_os192} in total ({n_os192_alive} alive, "
      f"{n_os192 - n_os192_alive} lost), out of {num_part} ions")
print(f"Os-{A0-1} (one neutron removed): {n_os191} in total ({n_os191_alive} alive, "
      f"{n_os191 - n_os191_alive} lost), i.e. {n_os191/num_part:.2e} per ion")


# ============================================================================
# Plot
# ============================================================================

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.ticker import MultipleLocator, LogLocator, NullFormatter

plt.rcParams.update({
    'font.family':      'serif',
    'font.serif':       ['Nimbus Roman', 'Nimbus Roman No9 L', 'Times New Roman',
                         'Times', 'DejaVu Serif'],
    'mathtext.fontset': 'stix',     # Times-like maths so 10^4 etc. match the text
    'font.size':        26,
    'axes.labelsize':   36,
    'xtick.labelsize':  26,
    'ytick.labelsize':  26,
    'legend.fontsize':  18,
})

A_edges = np.arange(A_max + 2) - 0.5
Z_edges = np.arange(Z_max + 2) - 0.5
nz_A = np.flatnonzero(counts.sum(axis=1))
nz_Z = np.flatnonzero(counts.sum(axis=0))
A_lim = (-0.5, nz_A.max() + 5.5)
Z_lim = (-0.5, nz_Z.max() + 3.5)

# Explicit panel positions on a square figure -> square main panel
fig  = plt.figure(figsize=(12, 12))
l, b = 0.13, 0.10        # lower-left corner of the main panel (figure fraction)
w    = 0.62              # side of the (square) main panel
p    = w / 4             # thickness of the projection panels
g    = 0.015             # gap between panels
ax     = fig.add_axes([l,         b,         w, w])
ax_top = fig.add_axes([l,         b + w + g, w, p], sharex=ax)
ax_rgt = fig.add_axes([l + w + g, b,         p, w], sharey=ax)

bar_colour = plt.cm.viridis(0)      # darkest viridis colour, matching the colour map

def style_grid(a):
    a.grid(which='major', ls='-', lw=0.8, color='grey', alpha=0.8)
    a.grid(which='minor', ls='-', lw=0.5, color='grey', alpha=0.25)
    a.set_axisbelow(True)

def set_log_ticks(axis):
    # label every decade; minor ticks at 2..9 x 10^n
    # (matplotlib leaves these out by default when the axis spans many decades)
    axis.set_major_locator(LogLocator(base=10, numticks=20))
    axis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10), numticks=20))
    axis.set_minor_formatter(NullFormatter())

# 2D histogram, logarithmic colour scale (empty bins are left white)
H = np.ma.masked_equal(counts, 0)       # H[A, Z]: rows A (y), columns Z (x)
pcm = ax.pcolormesh(Z_edges, A_edges, H, cmap='viridis',
                    norm=LogNorm(vmin=1, vmax=counts.max()))

# Horizontal colour bar inside the main panel, top left
cax = ax.inset_axes([0.05, 0.925, 0.80, 0.03])
fig.colorbar(pcm, cax=cax, orientation='horizontal')

# Valley of stability
ax.fill_betweenx(A_line, Z_stab - dZ, Z_stab + dZ, color='red', alpha=0.15, lw=0,
                 label='approx. extent of stable isotopes')
ax.plot(Z_stab, A_line, 'r-', lw=1, label='valley of stability')
ax.set_xlim(Z_lim)
ax.set_ylim(A_lim)
ax.set_ylabel('A')
ax.set_xlabel('Z')
ax.xaxis.set_major_locator(MultipleLocator(10))
ax.xaxis.set_minor_locator(MultipleLocator(2))
ax.yaxis.set_major_locator(MultipleLocator(25))
ax.yaxis.set_minor_locator(MultipleLocator(5))
style_grid(ax)
ax.legend(loc='lower right')    # upper left is now taken by the colour bar

# Projections: one bar per integer A or Z
bar_width = 0.8
A_vals = np.arange(A_max + 1)
Z_vals = np.arange(Z_max + 1)
ax_top.bar(Z_vals, counts.sum(axis=0), width=bar_width, color=bar_colour)    # Z projection
ax_top.set_yscale('log')
ax_top.set_ylabel('counts')
ax_top.tick_params(labelbottom=False)
set_log_ticks(ax_top.yaxis)   # before style_grid(ax_top)
style_grid(ax_top)

ax_rgt.barh(A_vals, counts.sum(axis=1), height=bar_width, color=bar_colour)  # A projection
ax_rgt.set_xscale('log')
ax_rgt.set_xlabel('counts')
ax_rgt.tick_params(labelleft=False)
ax_rgt.tick_params(axis='x', labelrotation=-90)
set_log_ticks(ax_rgt.xaxis)   # before style_grid(ax_rgt)
style_grid(ax_rgt)

# Optional: the reference figure has no title; delete this if you don't want one
fig.suptitle(rf'$^{{192}}$Os at {6.8*Z0:.0f} TeV on {coll_length*100:.0f} cm W '
             rf'({num_part} ions, all particles alive or lost)',
             fontsize=20, y=b + w + g + p + 0.03)

plt.show()
# fig.savefig('AZ.pdf', bbox_inches='tight')