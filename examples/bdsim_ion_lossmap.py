# copyright ############################### #
# This file is part of the Xcoll Package.   #
# Copyright (c) CERN, 2025.                 #
# ######################################### #

# Loss map for a 6.8 Z TeV Pb-208 beam, with BDSIM collimators (no crystals).
#
# The machine is the proton lattice: at the same rigidity (6.8 TeV per charge)
# the optics are identical. Only the reference particle changes. The collimator
# gaps are given in beam sigma; as in operation, they are defined with the
# proton-equivalent emittance, so the gaps in mm are the same as for protons.

import numpy as np
from pathlib import Path
import time
start_time = time.time()
import matplotlib.pyplot as plt

import xobjects as xo
import xtrack as xt
import xcoll as xc


beam          = 1
plane         = 'H'
num_turns     = 20
num_particles = 30_000

path_in = Path('.')
#path_in = Path(__file__).parent
path_out = Path.cwd()


# Load from json
env = xt.load(path_in / 'machines' / f'lhc_run3_b{beam}.json')
line = env[f'lhcb{beam}']

# Reference particle: fully stripped Pb-208 at the same rigidity as the protons
p_ref_proton = line.particle_ref.copy()
line.particle_ref = xt.Particles('Pb208', p0c=6.8e12*82)


# Initialise colldb (the standard one, without crystals)
colldb = xc.CollimatorDatabase.from_yaml(path_in / 'colldbs' / f'lhc_run3.yaml', beam=beam)


# Install collimators into line
colldb.install_bdsim_collimators(line=line, verbose=True)


# Aperture model check
print('\nAperture model check after introducing collimators:')
df_with_coll = line.check_aperture()
assert not np.any(df_with_coll.has_aperture_problem)


# Assign the optics to deduce the gap settings. The gaps in sigma use the
# proton-equivalent normalised emittance (same geometric emittance as for
# protons), so the gaps in mm are the same as in a proton loss map.
bg_proton = p_ref_proton.beta0[0]*p_ref_proton.gamma0[0]
bg_ion    = line.particle_ref.beta0[0]*line.particle_ref.gamma0[0]
line.xcoll.collimators.assign_optics(nemitt_x=colldb.nemitt_x*bg_ion/bg_proton,
                                     nemitt_y=colldb.nemitt_y*bg_ion/bg_proton)


# Connect to BDSIM. For ions, the ion physics list (with EM dissociation) is
# used by default. Fragments with a kinetic energy below relative_energy_cut
# times the reference energy are not returned (they would be lost right
# after the collimator anyway).
xc.bdsim.engine.start(line=line, cwd='run_bdsim_temp', clean=True, verbose=True,
                      relative_energy_cut=0.1, verbosity=2)


# Generate initial pencil distribution on horizontal collimator. The extra
# capacity is for the fragments created in the collimators.
tcp  = f"tcp.{'c' if plane=='H' else 'd'}6{'l' if f'{beam}'=='1' else 'r'}7.b{beam}"
part = line[tcp].generate_pencil(num_particles, _capacity=20*num_particles)


# Track!
line.xcoll.scattering.enable()
line.track(part, num_turns=num_turns, time=True, with_progress=1)
line.xcoll.scattering.disable()
print(f"Done tracking in {line.time_last_track:.1f}s.")


# Save loss map to json
lm_time = time.time()
line_is_reversed = True if f'{beam}' == '2' else False
ThisLM = xc.LossMap(line, line_is_reversed=line_is_reversed, part=part)
print(f"Loss map created in {time.time()-lm_time:.1f}s.")
ThisLM.to_json(file=path_out / 'results' / f'lossmap_bdsim_ion_B{beam}{plane}.json')

# Save a summary of the collimator losses to a text file
ThisLM.save_summary(file=path_out / 'results' / f'coll_summary_bdsim_ion_B{beam}{plane}.out')
print(ThisLM.summary)


# Stop the BDSIM connection (this should be after creating the loss map to get the correct particle_ref)
xc.bdsim.engine.stop(clean=True)


print(f"Total calculation time {time.time()-start_time}s")

# Plot loss map (energy-weighted: the fragments carry only part of the energy)
ThisLM.plot(savefig=path_out / 'plots' / 'lossmaps' / f'lossmap_bdsim_ion_B{beam}{plane}.pdf',
            zoom='betatron', energy=True)
plt.show()
