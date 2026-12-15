# copyright ############################### #
# This file is part of the Xcoll package.   #
# Copyright (c) CERN, 2025.                 #
# ######################################### #

# High-statistics angular scan of a single BDSIM crystal.
#
# One 2 mm silicon strip crystal (planes (110)), bending +50 urad in the
# vertical plane. A pencil beam (1 um spread in x and y) is sent to the center
# of the crystal, with a uniform vertical angle from -20 to +70 urad.
#
# Plots:
#   1. deflection angle vs incoming angle
#   2. outgoing angle vs incoming angle
#   3. 1D distributions of the deflection and outgoing angles for particles
#      within +-theta_c/2 of the crystal planes, with a zoom into the
#      channeling peak

import time
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
import xpart as xp
import xtrack as xt
import xcoll as xc


np.random.seed(42)

# ============================================================================
# Settings
# ============================================================================

p_ref = xt.Particles(pdg_id=2212, p0c=6.8e12)
p_ref = xt.Particles('Pb208', p0c=6.8e12*82)
if p_ref.pdg_id[0] == 2212:
      num_part = 50_000
else:
      num_part = 3000
chunk_size    = 50_000       # particles per call to BDSIM (progress and memory)
spread        = 1e-6         # m, beam size in x and y
theta_min     = -20e-6       # rad, incoming vertical angle range
theta_max     =  70e-6       # rad

crystal_len   = 0.002        # m
bending_angle = 50e-6        # rad, towards +y
crystal_jaw   = 0.001        # m, inner face of the crystal
crystal_width = 0.002        # m, along the bending plane (y)
crystal_height= 0.010        # m, perpendicular to the bending plane (x)

# Critical angle of Si (110) for a straight crystal: theta_c = sqrt(2 U0 / pv),
# with U0 = 21.34 eV the depth of the planar potential well. (Bending reduces the
# effective acceptance, but the straight-crystal value is the usual reference.)
U0 = 21.34                                    # eV
pv = p_ref.p0c[0]*p_ref.beta0[0]              # eV
theta_c = np.sqrt(2*U0/pv)                    # rad


# ============================================================================
# Crystal and BDSIM
# ============================================================================

crystal = xc.BdsimCrystal(length=crystal_len, material='Si', lattice='strip',
                          bending_angle=bending_angle, width=crystal_width,
                          height=crystal_height, angle=90, side='left',
                          jaw=crystal_jaw)

xc.bdsim.engine.start(particle_ref=p_ref, elements=crystal)

y_center = crystal_jaw + crystal_width/2      # middle of the crystal


# ============================================================================
# Tracking
# ============================================================================

theta_in  = np.random.uniform(theta_min, theta_max, num_part)
theta_out = np.full(num_part, np.nan)         # NaN: lost in the crystal

print(f"Tracking {num_part} particles in chunks of {chunk_size}...")
t0 = time.time()
for start in range(0, num_part, chunk_size):
    stop = min(start + chunk_size, num_part)
    n    = stop - start
    part = xp.build_particles(particle_ref=p_ref,
                        x=np.random.normal(0, spread, n), px=np.zeros(n),
                        y=y_center + np.random.normal(0, spread, n),
                        py=theta_in[start:stop], _capacity=2*n)
    crystal.track(part)

    # Rows get reordered and secondaries added: select the surviving
    # primaries by particle_id (0..n-1 within this chunk)
    mask = (part.state > 0) & (part.particle_id >= 0) & (part.particle_id < n)
    theta_out[start + part.particle_id[mask]] = part.py[mask]
    print(f"  {stop:7d} / {num_part}  ({time.time() - t0:.0f} s)")

xc.bdsim.engine.stop()

alive   = np.isfinite(theta_out)
th_in   = theta_in[alive]*1e6                 # urad
th_out  = theta_out[alive]*1e6
d_theta = th_out - th_in
print(f"{alive.sum()} of {num_part} primaries survived the crystal.")


# ============================================================================
# Plots
# ============================================================================

lim_in  = (theta_min*1e6, theta_max*1e6)
bins_in = int(round((lim_in[1] - lim_in[0])/0.25))       # 0.25 urad bins
norm    = mpl.colors.LogNorm()

# ---- 1. Deflection angle vs incoming angle ----------------------------------
fig1, ax = plt.subplots(figsize=(9, 6.5))
h = ax.hist2d(th_in, d_theta, bins=[bins_in, 440], range=[lim_in, [-30, 80]], norm=norm)
fig1.colorbar(h[3], ax=ax, label='count')
ax.axhline(bending_angle*1e6, color='w', ls=':', lw=0.8)
ax.set_xlabel(r'$\theta_{y,\mathrm{in}}$ [$\mu$rad]')
ax.set_ylabel(r'$\Delta\theta_y = \theta_{y,\mathrm{out}} - \theta_{y,\mathrm{in}}$ [$\mu$rad]')
ax.set_title('Angular scan: deflection angle')
fig1.tight_layout()

# ---- 2. Outgoing angle vs incoming angle ------------------------------------
fig2, ax = plt.subplots(figsize=(9, 6.5))
h = ax.hist2d(th_in, th_out, bins=[bins_in, 560],
              range=[lim_in, [lim_in[0] - 30, lim_in[1] + 80]], norm=mpl.colors.LogNorm())
fig2.colorbar(h[3], ax=ax, label='count')
ax.plot(lim_in, lim_in, 'w:', lw=0.8)                     # no deflection
ax.axhline(bending_angle*1e6, color='w', ls=':', lw=0.8)  # channeled
ax.set_xlabel(r'$\theta_{y,\mathrm{in}}$ [$\mu$rad]')
ax.set_ylabel(r'$\theta_{y,\mathrm{out}}$ [$\mu$rad]')
ax.set_title('Angular scan: outgoing angle')
fig2.tight_layout()

# ---- 3. Projection for incoming angles within +-theta_c/2 -------------------
sel   = np.abs(th_in) < theta_c*1e6/2
n_sel = sel.sum()
peak  = bending_angle*1e6
# Channeled: within +-3 theta_c of the bending angle
chan  = sel & (np.abs(d_theta - peak) < 3*theta_c*1e6)
eff   = chan.sum()/n_sel
print(f"theta_c = {theta_c*1e6:.2f} urad; {n_sel} particles with |theta_in| < theta_c/2")
print(f"Channeling efficiency (deflection within +-3 theta_c of {peak:.0f} urad): "
      f"{eff*100:.1f} %")
print(f"Channeled peak: mean {np.mean(d_theta[chan]):.2f} urad, "
      f"rms {np.std(d_theta[chan]):.2f} urad")

fig3, axs = plt.subplots(1, 2, figsize=(15, 5.5))
for ax, (lo, hi, nb, title) in zip(axs, [(-30, 80, 440, 'full range'),
                                         (peak - 10, peak + 10, 200, 'zoom on the channeling peak')]):
    ax.hist(d_theta[sel], bins=nb, range=(lo, hi), histtype='step', lw=1.3,
            label=r'$\Delta\theta_y$ (deflection)')
    ax.hist(th_out[sel],  bins=nb, range=(lo, hi), histtype='step', lw=1.3,
            label=r'$\theta_{y,\mathrm{out}}$ (outgoing)')
    ax.axvline(peak, color='k', ls=':', lw=0.8)
    ax.set_xlabel(r'angle [$\mu$rad]')
    ax.set_ylabel('count')
    ax.set_title(title)
    ax.legend()
axs[0].set_yscale('log')
fig3.suptitle(rf'$|\theta_{{y,\mathrm{{in}}}}| < \theta_c/2 = {theta_c*1e6/2:.2f}\,\mu$rad '
              rf'({n_sel} particles, channeling efficiency {eff*100:.1f} %)')
fig3.tight_layout()

plt.show()
