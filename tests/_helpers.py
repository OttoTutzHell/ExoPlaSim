"""Shared helpers for the regression tests in this directory.

Each test builds ExoPlaSim from this checkout (the first one compiles the T21, 1-core,
double-precision executable into exoplasim/; later tests reuse it) and runs a few model
steps of the stock Earth-like configuration in a temporary directory.
"""
import os
import sys

import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)
sys.path.insert(0, os.path.join(REPO, "audit", "equivalence"))

import exoplasim as exo                      # noqa: E402  (this checkout, not an installed copy)
from compare_rest import read as read_restart  # noqa: E402,F401

assert os.path.dirname(exo.__file__).startswith(REPO), exo.__file__


_built = False


def model(workdir, name, **kw):
    """A T21 L10 single-core double-precision model in workdir/name.

    The first model of a test session recompiles, so the tests never run a binary left over
    from another checkout or an earlier commit (ExoPlaSim otherwise reuses any executable it finds)."""
    global _built
    os.chdir(workdir)
    m = exo.Model(workdir=name, modelname=name, resolution="T21", layers=10, ncpus=1, precision=8,
                  outputtype=".nc", hyperthreading=False, recompile=not _built, **kw)
    _built = True
    return m


def earth(**cfg):
    """Stock Earth-like settings for a short run; keywords override."""
    base = dict(timestep=45.0, snapshots=None, runsteps=2)
    base.update(cfg)
    return base


def uniq(a, nd=6):
    return np.unique(np.round(np.asarray(a), nd))
