# copyright ############################### #
# This file is part of the Xcoll package.   #
# Copyright (c) CERN, 2025.                 #
# ######################################### #

# Angular scan of six tilted BDSIM crystals.
#
# Three horizontal and three vertical 2 mm silicon strip crystals (planes
# (110)), bending +50 urad, are tilted by -20, 0 and +20 urad. For each
# crystal, a proton pencil beam (1 um spread) is sent to the middle of the
# crystal, with a uniform incoming angle in the bending plane from -50 to
# +50 urad.
#
# The result is a 2x3 grid of 2D maps of the deflection vs the incoming angle
# (top: horizontal crystals, bottom: vertical crystals). A crystal is aligned
# with particles coming in at an angle equal to its tilt, so the channelling
# peak (deflection = bending angle) should be centred on theta_in = tilt, and
# the volume reflection region should run from the tilt to tilt + bending angle.

import time
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt

import xtrack as xt
import xcoll as xc


np.random.seed(42)

# ============================================================================
# Settings
# ============================================================================

p_ref = xt.Particles(pdg_id=2212, p0c=6.8e12)

num_part      = 50_000       # particles per crystal
chunk_size    = 10_000       # particles per call to BDSIM (progress and memory)
spread        = 1e-6         # m, beam size
theta_min     = -50e-6       # rad, incoming angle range in the bending plane
theta_max     =  50e-6       # rad

tilts         = [-20e-6, 0, 20e-6]   # rad
crystal_len   = 0.002        # m
bending_angle = 50e-6        # rad
crystal_jaw   = 0.001        # m, inner face of the crystal
crystal_width = 0.002        # m, along the bending plane
crystal_height= 0.010        # m, perpendicular to the bending plane

# Critical angle of Si (110) for a straight crystal: theta_c = sqrt(2 U0 / pv)
U0 = 21.34                                    # eV
pv = p_ref.p0c[0]*p_ref.beta0[0]              # eV
theta_c = np.sqrt(2*U0/pv)                    # rad


# ============================================================================
# Crystals and BDSIM
# ============================================================================

# angle = 0: horizontal crystal (bends in x); angle = 90: vertical (bends in y)
crystals = {}
for plane, angle in [('H', 0), ('V', 90)]:
    for tilt in tilts:
        crystals[(plane, tilt)] = xc.BdsimCrystal(length=crystal_len, material='Si',
                                    lattice='strip', bending_angle=bending_angle,
                                    width=crystal_width, height=crystal_height,
                                    angle=angle, side='left', jaw=crystal_jaw, tilt=tilt)

xc.bdsim.engine.start(particle_ref=p_ref, elements=list(crystals.values()))

center = crystal_jaw + crystal_width/2        # middle of the crystal, in the bending plane


# ============================================================================
# Tracking
# ============================================================================

def build_chunk(theta, plane):
    n = len(theta)
    transverse = np.random.normal(0, spread, n)    # perpendicular to the bending plane
    bending    = center + np.random.normal(0, spread, n)
    coords = dict(x=bending, px=theta, y=transverse, py=np.zeros(n)) if plane == 'H' \
        else dict(x=transverse, px=np.zeros(n), y=bending, py=theta)
    return xt.Particles(**coords, zeta=np.zeros(n), delta=np.zeros(n),
                        p0c=p_ref.p0c[0], mass0=p_ref.mass0, q0=p_ref.q0,
                        pdg_id=p_ref.pdg_id[0], _capacity=2*n)

results = {}
t0 = time.time()
for (plane, tilt), crystal in crystals.items():
    print(f"Crystal {plane}, tilt {tilt*1e6:+.0f} urad: tracking {num_part} protons...")
    theta_in  = np.random.uniform(theta_min, theta_max, num_part)
    theta_out = np.full(num_part, np.nan)          # NaN: lost in the crystal
    for start in range(0, num_part, chunk_size):
        stop = min(start + chunk_size, num_part)
        n    = stop - start
        part = build_chunk(theta_in[start:stop], plane)
        crystal.track(part)
        # Rows get reordered and secondaries added: select the surviving
        # primaries by particle_id (0..n-1 within this chunk)
        mask = (part.state > 0) & (part.particle_id >= 0) & (part.particle_id < n)
        angle_out = part.px if plane == 'H' else part.py
        theta_out[start + part.particle_id[mask]] = angle_out[mask]
        print(f"  {stop:7d} / {num_part}  ({time.time() - t0:.0f} s)")
    alive = np.isfinite(theta_out)
    th_in = theta_in[alive]*1e6                    # urad
    d_th  = (theta_out[alive] - theta_in[alive])*1e6
    results[(plane, tilt)] = (th_in, d_th)

    # Channelling efficiency for particles within +-theta_c/2 of the planes
    sel  = np.abs(th_in - tilt*1e6) < theta_c*1e6/2
    chan = sel & (np.abs(d_th - bending_angle*1e6) < 3*theta_c*1e6)
    print(f"  {alive.sum()} of {num_part} survived; channelling efficiency at "
          f"theta_in = tilt +- theta_c/2: {chan.sum()/max(sel.sum(), 1)*100:.1f} %")

xc.bdsim.engine.stop()


# ============================================================================
# Plot
# ============================================================================

lim_in  = (theta_min*1e6, theta_max*1e6)
lim_d   = (-20, 70)
bins    = [int(round((lim_in[1] - lim_in[0])/0.5)),   # 0.5 urad bins
           int(round((lim_d[1]  - lim_d[0]) /0.5))]

# Common colour scale for all panels
hists = {key: np.histogram2d(*val, bins=bins, range=[lim_in, lim_d])[0]
         for key, val in results.items()}
norm  = mpl.colors.LogNorm(vmin=1, vmax=max(h.max() for h in hists.values()))

fig, axs = plt.subplots(2, 3, figsize=(18, 10), sharex=True, sharey=True,
                        constrained_layout=True)
for row, plane in enumerate(['H', 'V']):
    u = 'x' if plane == 'H' else 'y'
    for col, tilt in enumerate(tilts):
        ax = axs[row, col]
        th_in, d_th = results[(plane, tilt)]
        h = ax.hist2d(th_in, d_th, bins=bins, range=[lim_in, lim_d], norm=norm)
        ax.axvline(tilt*1e6, color='grey', ls='--', lw=0.8)                 # aligned with the planes
        ax.axvline((tilt + bending_angle)*1e6, color='grey', ls=':', lw=0.8)  # end of volume reflection
        ax.axhline(bending_angle*1e6, color='grey', ls=':', lw=0.8)         # channelled
        ax.set_xlim(lim_in)
        ax.set_ylim(lim_d)
        ax.text(0.03, 0.96, f"{'horizontal' if plane == 'H' else 'vertical'} crystal\n"
                            rf"tilt = {tilt*1e6:+.0f} $\mu$rad",
                transform=ax.transAxes, va='top', ha='left', fontsize=12,
                bbox=dict(boxstyle='round', facecolor='white', alpha=0.85))
        ax.set_xlabel(rf'$\theta_{{{u},\mathrm{{in}}}}$ [$\mu$rad]')
        ax.tick_params(labelbottom=True, labelleft=True)   # also on the shared axes
        if col == 0:
            ax.set_ylabel(rf'$\Delta\theta_{{{u}}}$ [$\mu$rad]')
fig.colorbar(h[3], ax=axs, label='count', shrink=0.8)
fig.suptitle(f'Angular scan of tilted Si (110) crystals: {crystal_len*1e3:.0f} mm, '
             rf'bending {bending_angle*1e6:.0f} $\mu$rad, {p_ref.p0c[0]/1e12:.1f} TeV protons '
             rf'(dashed: $\theta_\mathrm{{in}}$ = tilt)')

plt.show()
