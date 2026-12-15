# Time BDSIM tracking through a 1 m tungsten collimator, for one physics list.
# Geant4 can only be initialized once per process, so run once per list:
#
#   python bdsim_timing.py g4FTFP_BERT
#   python bdsim_timing.py completechannellingfastsim
#   python bdsim_timing.py completechannellingfastsimregular
#
# Consecutive calls separate the one-off cost (physics tables built on the
# first run) from the cost per particle.

import os
import sys
import time
import numpy as np
import xtrack as xt
import xcoll as xc

physics_list = sys.argv[1] if len(sys.argv) > 1 else 'g4FTFP_BERT'
os.chdir('/tmp')

p_ref = xt.Particles(pdg_id=2212, p0c=6.8e12)
coll = xc.BdsimCollimator(length=1.0, jaw=0.001, material='W')
xc.bdsim.engine.start(particle_ref=p_ref, elements=coll, physics_list=physics_list)

results = []
for npart in [5, 5, 10]:#, 500]:
    # All particles hit the jaw (x = 1.5 mm)
    part = xt.Particles(x=np.full(npart, 1.5e-3), p0c=p_ref.p0c[0],
                        pdg_id=p_ref.pdg_id[0], _capacity=50*npart)
    t0 = time.perf_counter()
    coll.track(part)
    dt = time.perf_counter() - t0
    results.append((npart, dt))

xc.bdsim.engine.stop()

print(f"\nPhysics list: {physics_list}")
for npart, dt in results:
    print(f"  {npart:4d} particles: {dt:8.2f} s  ({dt/npart*1e3:8.1f} ms/particle)")
