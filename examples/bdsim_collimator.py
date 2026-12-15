import bdsim
import xcoll as xc
import xtrack as xt
import matplotlib.pyplot as plt
import numpy as np
import xpart as xp
import os
os.chdir('/tmp')
 
p_ref = xt.Particles(pdg_id=2212, p0c=6.8e12)


coll1 = xc.BdsimCollimator(length=0.6, jaw=0.001, material='W')

xc.bdsim.engine.start(particle_ref=p_ref, elements=coll1)

npart = 10000
sigma = 1.e-3   # 1 mm, in metres

part = xp.Particles(
    x=np.random.normal(0, sigma, npart),
    px=np.zeros(npart),
    y=np.random.normal(0, sigma, npart),
    py=np.zeros(npart),
    zeta=np.zeros(npart),
    delta=np.zeros(npart),
    p0c=p_ref.p0c[0],
    pdg_id=p_ref.pdg_id[0],
    _capacity=2*npart)

part0 = part.copy()
part1 = part.copy()

# Raw call to the BDSIM link, bypassing xcoll's track_core
# ---------------------------------------------------------
# This is only for illustration and debugging: use coll1.track() (below) for physics.
# The link only fills the physics coordinates of the secondaries, and gives the lost
# primaries the state -333; coll1.track() also does the bookkeeping (loss states,
# particle IDs, energy deposition, return filters, ...). It also corrects for the
# 250 nm BDSIM margin (track_pre/track_post), which is ignored here.
print(xc.bdsim.engine._link_ids)
name = coll1.geant4_id
link_id = xc.bdsim.engine._link_ids[name]
if xc.bdsim.engine.reentry_protection_enabled:
    # BDSIM runs in a separate process (rpyc): send the arrays, and copy the result back
    from xcoll.scattering_routines.bdsim.engine_server import (pack_arrays, unpack_arrays,
                                PARTICLE_FIELDS_IN, PARTICLE_FIELDS_INOUT)
    result = unpack_arrays(xc.bdsim.engine._link.track(link_id, name,
                                                       pack_arrays(part0, PARTICLE_FIELDS_IN)))
    for ff in PARTICLE_FIELDS_INOUT:
        np.asarray(getattr(part0, ff))[:] = result[ff]
else:
    # BDSIM runs in this process: the link writes into the particle arrays directly
    xc.bdsim.engine._link.link.TrackXSuite(link_id, name, part0, 0)

x_alive = part0.x[part0.state == 1]      # survived
x_lost  = part0.x[part0.state == -333]   # lost on collimator
y_alive = part0.y[part0.state == 1]      # survived
y_lost  = part0.y[part0.state == -333]   # lost on collimator

bins = np.linspace(-5e-3, 5e-3, 200)

plt.figure()
plt.hist(x_alive, bins=bins, color='green', alpha=0.6, label='alive (state=1)')
plt.hist(x_lost,  bins=bins, color='red',   alpha=0.6, label='lost (state=-333)')
plt.xlabel('x [m]')
plt.ylabel('count')
plt.legend()
plt.show()

plt.figure()
plt.hist(y_alive, bins=bins, color='green', alpha=0.6, label='alive (state=1)')
plt.hist(y_lost,  bins=bins, color='red',   alpha=0.6, label='lost (state=-333)')
plt.xlabel('y [m]')
plt.ylabel('count')
plt.legend()
plt.show()

coll1.track(part1)

# Lost primaries are LOST_ON_MATERIAL (-330), or VIRTUAL_ENERGY (-350) when they
# deposited less than their rest mass (the rest left with the secondaries)
lost1   = (part1.state < 0) & (part1.particle_id < npart)
x_alive = part1.x[part1.state == 1]      # survived
x_lost  = part1.x[lost1]                 # lost on collimator
y_alive = part1.y[part1.state == 1]      # survived
y_lost  = part1.y[lost1]                 # lost on collimator

bins = np.linspace(-5e-3, 5e-3, 200)

plt.figure()
plt.hist(x_alive, bins=bins, color='green', alpha=0.6, label='alive (state=1)')
plt.hist(x_lost,  bins=bins, color='red',   alpha=0.6, label='lost (state=-330/-350)')
plt.xlabel('x [m]')
plt.ylabel('count')
plt.legend()
plt.show()

plt.figure()
plt.hist(y_alive, bins=bins, color='green', alpha=0.6, label='alive (state=1)')
plt.hist(y_lost,  bins=bins, color='red',   alpha=0.6, label='lost (state=-330/-350)')
plt.xlabel('y [m]')
plt.ylabel('count')
plt.legend()
plt.show()    

xc.bdsim.engine.stop(clean=True)
