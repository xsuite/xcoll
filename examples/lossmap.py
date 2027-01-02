# copyright ############################### #
# This file is part of the Xcoll package.   #
# Copyright (c) CERN, 2024.                 #
# ######################################### #

import numpy as np
from pathlib import Path
import time
start_time = time.time()
import matplotlib.pyplot as plt

import xobjects as xo
import xtrack as xt
import xcoll as xc


context = xo.ContextCpu(omp_num_threads='auto')  # For CPU
# context = xo.ContextCupy()                     # For CUDA GPUs
# context = xo.ContextPyopencl()                 # For OpenCL GPUs

beam          = 1
plane         = 'H'
num_turns     = 200
num_particles = 50_000

path_in = Path(__file__).parent
path_out = Path.cwd()


# Load from json
env = xt.load(path_in / 'machines' / f'lhc_run3_b{beam}.json.gz')
line = env[f'lhcb{beam}']


# Initialise colldb
colldb = xc.CollimatorDatabase.from_yaml(path_in / 'colldbs' / f'lhc_run3.yaml', beam=beam)


# Install collimators into line
colldb.install_everest_collimators(line=line, verbose=True)


# Aperture model check
print('\nAperture model check after introducing collimators:')
df_with_coll = line.check_aperture()
assert not np.any(df_with_coll.has_aperture_problem)


# Assign the optics to deduce the gap settings
line.xcoll.collimators.assign_optics()


# Optimise the line
line.optimize_for_tracking()


# Move to a more efficient context for tracking
line.discard_tracker()
line.build_tracker(_context=context)


# Generate initial pencil distribution on horizontal collimator
tcp  = f"tcp.{'c' if plane=='H' else 'd'}6{'l' if f'{beam}'=='1' else 'r'}7.b{beam}"
part = line.xcoll.collimators.generate_pencil(tcp, num_particles, _context=context)


# Track!
line.xcoll.scattering.enable()
line.track(part, num_turns=num_turns, time=True, with_progress=1)
line.xcoll.scattering.disable()
print(f"Done tracking in {line.time_last_track:.1f}s.")


# Move the line back to CPU to be able to use all prebuilt kernels for the aperture interpolation
if not isinstance(context, xo.ContextCpu):
    line.discard_tracker()
    line.build_tracker(_context=xo.ContextCpu())


# Save loss map to json
lm_time = time.time()
line_is_reversed = True if f'{beam}' == '2' else False
ThisLM = xc.LossMap(line, line_is_reversed=line_is_reversed, part=part)
print(f"Loss map created in {time.time()-lm_time:.1f}s.")
ThisLM.to_json(file=path_out / 'results' / f'lossmap_B{beam}{plane}.json')

# Save a summary of the collimator losses to a text file
ThisLM.save_summary(file=path_out / 'results' / f'coll_summary_B{beam}{plane}.out')
print(ThisLM.summary)

print(f"Total calculation time {time.time()-start_time}s")

# Plot loss map
ThisLM.plot(savefig=path_out / 'plots' / 'lossmaps' / f'lossmap_B{beam}{plane}.pdf', zoom='betatron')
plt.show()
