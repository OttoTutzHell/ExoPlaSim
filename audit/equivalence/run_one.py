"""Equivalence-test runner. Usage: run_one.py TREE NAME STEPS_OR_Ny [ncpus=N] [res=T42] [restart=FILE] [configure_key=value ...]
STEPS_OR_Ny: an integer number of timesteps (e.g. 48 = 1 day at 30 min), or e.g. 2y for whole years.
Imports exoplasim from TREE (a git worktree) so each tree builds its own executable.
Config: THAI Hab 1 (as audit/scripts/thai_hab1.py) but precision=8, the precision the Ki-Engir runs use."""
import sys, os
tree = os.path.abspath(sys.argv[1]); name = sys.argv[2]; length = sys.argv[3]
ncpu = 1; res = "T21"; extra = {}
for a in sys.argv[4:]:
    k, v = a.split("=", 1)
    if k == "ncpus": ncpu = int(v)
    elif k == "res": res = v
    elif k == "restart": extra["restartfile"] = os.path.abspath(v)
    else: extra[k] = float(v)          # passed to Model.configure(), e.g. oceandiffusion=2.5e4
sys.path.insert(0, tree)
import exoplasim as exo
assert os.path.dirname(exo.__file__).startswith(tree), exo.__file__
root = os.path.join(os.path.dirname(tree), "runs"); os.makedirs(root, exist_ok=True); os.chdir(root)
m = exo.Model(workdir=name, modelname=name, resolution=res, layers=10, ncpus=ncpu, precision=8,
              outputtype=".nc", hyperthreading=False, outputfaulttolerant=not length.endswith("y"), recompile=True,
              mpi_opts="--bind-to none --oversubscribe --allow-run-as-root")
cfg = dict(flux=900.0, startemp=2600.0, rotationperiod=6.1, synchronous=True, substellarlon=180.0,
           eccentricity=0.0, obliquity=0.0, fixedorbit=True, radius=0.91, gravity=9.12,
           pN2=1.0 - 400e-6, pCO2=400e-6, aquaplanet=True, ozone=False, timestep=30.0,
           physicsfilter="gp|exp|sp", tlcontrast=100.0, snapshots=None, mldepth=50.0)
if length.endswith("y"):
    years = int(length[:-1])
else:
    cfg["runsteps"] = int(length); years = 1
cfg.update(extra)
m.configure(**cfg)
m.run(years=years, crashifbroken=True, clean=False)
