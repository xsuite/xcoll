# The BDSIM engine

The BDSIM engine (`xc.bdsim.engine`) tracks particles through collimators, crystals, and other elements with [BDSIM](https://github.com/bdsim-collaboration/bdsim) (and hence Geant4), through the BDSIM link (`BDSLinkTrackerInterface`). It talks to BDSIM directly through its Python bindings: there is no interface to compile, unlike the Geant4 engine (`xc.geant4`).

Compared to the Geant4 engine, it adds crystals (Geant4 channelling), generic BDSIM elements, ions with electromagnetic dissociation, and an energy bookkeeping that follows the Geant4 and FLUKA engines.

## Installation

The engine needs a BDSIM build that contains the xcoll link changes. These are not in a BDSIM release yet, so BDSIM must be built from the branch [`xcoll-link-upstream`](https://github.com/bjlindst/bdsim/tree/xcoll-link-upstream). (The `bdsim-g4` package on conda-forge is enough for the Geant4 engine, but not for this one.)

The script [`.github/scripts/build-bdsim.sh`](../../../.github/scripts/build-bdsim.sh) does everything: it downloads micromamba, installs the dependencies of BDSIM in a new environment, builds BDSIM with its Python bindings, and writes an activation script. From the xcoll repository:

```bash
.github/scripts/build-bdsim.sh        # builds in ~/.cache/xcoll-bdsim by default (several GB)
source ~/.cache/xcoll-bdsim/<key>/activate.sh    # the exact path is printed at the end
```

Then install Xsuite, Xcoll, and rpyc on top, preferably in a virtual environment (such that the build itself is not modified):

```bash
python -m venv --system-site-packages ~/venvs/xcoll-bdsim
source ~/venvs/xcoll-bdsim/bin/activate
pip install xsuite rpyc
pip install -e /path/to/xcoll
```

In a new shell, `source .../activate.sh` and the virtual environment again. The header of the script lists its options, e.g. `BDSIM_REF` to build another commit or branch, and `BDSIM_CACHE_ROOT` for another folder.

To check the installation:

```python
import xcoll as xc
print(xc.bdsim.interface.ready, xc.bdsim.interface.compiled)  # both True
xc.bdsim.interface.assert_link_api_version()
```

Xcoll checks the version of the link API (`BDSLinkTrackerInterface.XcollLinkAPIVersion`) when starting the engine, and refuses a BDSIM build that is too old with an explicit error. The BDSIM version itself cannot tell this, as all development builds carry the same version.

## Usage

### A single element

```python
import xtrack as xt
import xcoll as xc

coll = xc.BdsimCollimator(length=0.6, jaw=0.001, material='W')
xc.bdsim.engine.start(elements=coll, particle_ref=xt.Particles('proton', p0c=6.8e12), seed=1993)
part = ...   # an xtrack Particles object, with enough _capacity for the secondaries
coll.track(part)
xc.bdsim.engine.stop(clean=True)
```

### A line

```python
colldb = xc.CollimatorDatabase.from_yaml('lhc_run3.yaml', beam=1)
colldb.install_bdsim_collimators(line=line)    # crystals become BdsimCrystals
line.build_tracker()
line.xcoll.collimators.assign_optics()
xc.bdsim.engine.start(line=line, seed=1993)
line.xcoll.scattering.enable()
line.track(part, num_turns=10)
line.xcoll.scattering.disable()
xc.bdsim.engine.stop(clean=True)
```

See the examples `examples/bdsim_*.py` (loss maps for protons and ions, crystals, the isotope map, and the different installation and tracking routes).

### Elements

- `BdsimCollimator`: a collimator (BDSIM `jcol`), with the usual xcoll collimator parameters (jaws, angle, tilts, one-sided, ...).
- `BdsimCrystal`: a bent crystal (BDSIM `crystaldeflector`, Geant4 `G4ChannelingFastSimModel`), with the usual xcoll crystal parameters, plus `lattice` (`'strip'` for planes (110), `'quasi-mosaic'` for (111), or an explicit plane or axis such as `'(110)'` or `'<111>'`) and `radiation_model` (Baier-Katkov). Geant4 has lattice data for Si, Ge, diamond, and W only.
- `BdsimElement`: any BDSIM element type, with its BDSIM (GMAD) parameters, e.g. `xc.BdsimElement(length=0.5, bdsim_type='rcol', material='Cu', bdsim_params={'xsize': 0.002, 'ysize': 0.002})`.

Elements can be created and installed while the engine is running, but not changed: stop the engine first.

### Engine settings

- `particle_ref`: the reference particle. For ions, its charge `q0` is passed to BDSIM (e.g. fully stripped Pb208 needs `q0=82`).
- `seed`: the random seed of BDSIM (Geant4). The same seed gives the same results. Without a seed, a random one is drawn: read it from `xc.bdsim.engine.seed` to reproduce a run.
- `relative_energy_cut`: secondaries below this fraction of the reference energy are not returned. This is the only physics setting that BDSIM supports; the others (`include_*`, the momentum cuts) are fixed by the physics list.
- `return_*` (e.g. `return_none`, `return_ions`, `return_protons`): which secondaries are returned, as for the other engines.
- `physics_list`, `extra_opts`, `extra_input`: optional arguments of `start` for the generated BDSIM input. The default physics list is `g4FTFP_BERT` for protons, a list with ion physics and electromagnetic dissociation for ions, and `completechannellingfastsimregular` (with `emd` for ions) when a crystal is present. The physics list is global: a crystal changes the physics in all elements.
- `verbosity`: 0 is quiet; 1 prints a line per tracked element (and the link's own information); 2 also prints the number of survivors, losses, and secondaries.
- `reentry_protection_enabled`: Geant4 can only be initialised once per process. With re-entry protection (the default when rpyc is installed), BDSIM runs in a separate process for each start of the engine, such that the engine can be stopped and started again (e.g. with another seed or other elements). The particles are exchanged as arrays. Without rpyc, BDSIM runs in the Python process itself, and the engine cannot be restarted in that process.

### Particles and losses

- Lost primaries get the state `LOST_ON_MATERIAL` (`LOST_ON_MATERIAL_SEC` for secondaries). Their energy is the energy deposited in the element: the incoming energy minus that of the returned secondaries.
- When that is less than the rest mass of the particle, it cannot be represented by the particle itself, and it becomes a virtual particle (`VIRTUAL_ENERGY`, `VIRTUAL_ENERGY_SEC`) with a fake mass, as in the Geant4 and FLUKA engines.
- The energy lost by surviving particles (minus that of their returned secondaries) is accumulated per element, in `_acc_ionisation_loss` (and `_acc_ionisation_loss_sec`), and appears in the loss maps.
- Secondaries get new particle IDs, their parent's ID in `parent_particle_id`, and the state `SECONDARY_PARTICLE` if their parent was a secondary (or with `mark_scattered_particles`). Excited ion states are not supported, and are lost (`EXCITED_ION_STATE`).
- A primary that continues as another particle in Geant4 (e.g. after a hadronic interaction) is lost, and the new particle is returned as a secondary.

## Known limitations

- **Neutral particles are not returned.** The link drops them before they reach xcoll, so `return_photons`, `return_neutrons`, and `return_neutral` have no effect (a warning is given at start). Their energy is counted as deposited by their parent (or as its ionisation loss, if the parent survives).
- **Tilted crystals.** BDSIM tilts a crystal around its centre, xcoll around its upstream inner corner. The transverse shift of that corner is compensated, its longitudinal shift (about `width*tilt/2`) is not. A warning is given for a tilted crystal.
- **The 250 nm BDSIM margin** around each element is corrected for as a drift. This is verified for elements without tilts, but not yet with jaw tilts or tilted crystals.
- Weights are not returned by the link: secondaries get the weight of their parent (this only matters with biasing).

## Tests and benchmarks

The BDSIM tests have the marker `bdsim`. One test runs BDSIM in the test process itself (without re-entry protection), which can only be done once per process, so run the tests with:

```bash
cd tests
./run_bdsim.sh      # the BDSIM tests and the shared engine tests; ~45 min with 12 workers
pytest -m "bdsim and not serial" -n 12 test_bdsim.py    # only the BDSIM tests; ~1 min
```

`XCOLL_TEST_WORKERS` sets the number of workers of `run_bdsim.sh`. The benchmarks are in `benchmarks/bench_bdsim.py` (`pytest -m bdsim` from the `benchmarks` folder), with a daily history on the CERN runner, see [benchmarks/README.md](../../../benchmarks/README.md).
