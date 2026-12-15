# copyright ############################### #
# This file is part of the Xcoll Package.   #
# Copyright (c) CERN, 2025.                 #
# ######################################### #

# Loss map for a 6.8 Z TeV Pb-208 beam, with crystal collimation in IR7, using
# BDSIM collimators and crystals.
#
# The setup is the same as in bdsim_ion_lossmap.py, but with the crystal
# collimator database: the crystals are the primary collimators (at 5 sigma,
# the TCPs are retracted to 6 sigma). The crystals are tilted to the beam
# divergence at their gap (the angle of the beam envelope), and a pencil beam
# is generated on the primary crystal.
#
# Note that ion channelling is slow in BDSIM: a Pb ion takes ~2 s per passage
# through a 4 mm crystal (the single collisions with electrons, which are
# sampled one by one, scale with Z^2).
#
# With crystals present, the physics list 'completechannellingfastsimregularemd'
# is used by default for ions (channelling, and electromagnetic dissociation).

import numpy as np
from pathlib import Path
import time
start_time = time.time()
import matplotlib.pyplot as plt

import xobjects as xo
import xpart as xp
import xtrack as xt
import xcoll as xc


beam          = 1
plane         = 'H'
num_turns     = 20
num_particles = 1500

path_in = Path('.')
#path_in = Path(__file__).parent
path_out = Path.cwd()


# Load from json
env = xt.load(path_in / 'machines' / f'lhc_run3_b{beam}.json')
line = env[f'lhcb{beam}']

# Reference particle: fully stripped Pb-208 at the same rigidity as the protons
p_ref_proton = line.particle_ref.copy()
line.particle_ref = xt.Particles('Pb208', p0c=6.8e12*82)


# Initialise colldb, with the crystals
colldb = xc.CollimatorDatabase.from_yaml(path_in / 'colldbs' / f'lhc_run3_crystals.yaml',
                                         beam=beam, ignore_crystals=False)


# Install collimators into line (crystals become BdsimCrystals)
colldb.install_bdsim_collimators(line=line, verbose=True)


# Aperture model check
print('\nAperture model check after introducing collimators:')
df_with_coll = line.check_aperture()
assert not np.any(df_with_coll.has_aperture_problem)


# Primary crystal
tcpc = f"tcpc{plane.lower()}.a{6 if plane=='V' else 4 if f'{beam}'=='1' else 5}{'l' if f'{beam}'=='1' else 'r'}7.b{beam}"


# Assign the optics to deduce the gap settings. The gaps in sigma use the
# proton-equivalent normalised emittance (same geometric emittance as for
# protons), so the gaps in mm are the same as in a proton loss map.
bg_proton = p_ref_proton.beta0[0]*p_ref_proton.gamma0[0]
bg_ion    = line.particle_ref.beta0[0]*line.particle_ref.gamma0[0]
nemitt_x  = colldb.nemitt_x*bg_ion/bg_proton
nemitt_y  = colldb.nemitt_y*bg_ion/bg_proton
line.xcoll.collimators.assign_optics(nemitt_x=nemitt_x, nemitt_y=nemitt_y)

# Tilt the crystals such that their planes are parallel to the beam envelope
# at the crystal edge (tilt = divergence * gap), as needed for channelling
line.xcoll.collimators.align_to_beam_divergence()
print(f"Crystal {tcpc}: gap {line[tcpc].gap:.2f} sigma, tilt {line[tcpc].tilt*1e6:.2f} urad")


# Connect to BDSIM. Fragments with a kinetic energy below relative_energy_cut
# times the reference energy are not returned (they would be lost right
# after the collimator anyway).
xc.bdsim.engine.start(line=line, cwd='run_bdsim_temp', clean=True, verbose=True,
                      relative_energy_cut=0.1, verbosity=2)


# Generate a pencil beam on the primary crystal: all particles hit it on the
# first turn. The extra capacity is for the fragments created in the collimators.
part = line[tcpc].generate_pencil(num_particles=num_particles, _capacity=20*num_particles)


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
ThisLM.to_json(file=path_out / 'results' / f'lossmap_bdsim_ion_crystal_B{beam}{plane}.json')

# Save a summary of the collimator losses to a text file
ThisLM.save_summary(file=path_out / 'results' / f'coll_summary_bdsim_ion_crystal_B{beam}{plane}.out')
print(ThisLM.summary)


# Stop the BDSIM connection (this should be after creating the loss map to get the correct particle_ref)
xc.bdsim.engine.stop(clean=True)


print(f"Total calculation time {time.time()-start_time}s")

# Plot loss map (energy-weighted: the fragments carry only part of the energy)
ThisLM.plot(savefig=path_out / 'plots' / 'lossmaps' / f'lossmap_bdsim_ion_crystal_B{beam}{plane}.pdf',
            zoom='betatron', energy=True)
plt.show()
