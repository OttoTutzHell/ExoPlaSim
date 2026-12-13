"""Regression tests for the December 2026 fixes (see audit/CHANGES_DEC2026.md).

Run from the repository root:   python -m pytest -q tests
The first test recompiles the model; the whole file takes ~25 s on 4 cores, build included.
Each test failed on the code before its fix and passes after it.
"""
import os
import re
import subprocess

import numpy as np
import pytest

from _helpers import exo, model, earth, read_restart, uniq

STAR = 2879.0          # any startemp triggers radini's star-weighted ground albedo


@pytest.fixture(scope="module")
def cold_restart(tmp_path_factory):
    """A 2-step cold start with a stellar temperature; returns its restart file and diagnostic."""
    d = tmp_path_factory.mktemp("cold")
    m = model(str(d), "cold", outputfaulttolerant=True)
    m.configure(**earth(startemp=STAR))
    m.run(years=1, crashifbroken=True, clean=False)
    return os.path.join(str(d), "cold", "MOST_REST.00000"), open(os.path.join(str(d), "cold", "MOST_DIAG.00000")).read()


def _restart_run(tmp, name, restart, **cfg):
    m = model(tmp, name, outputfaulttolerant=True)
    m.configure(**earth(startemp=STAR, restartfile=restart, **cfg))
    m.run(years=1, crashifbroken=True, clean=False)
    return read_restart(os.path.join(tmp, name, "MOST_REST.00000")), open(os.path.join(tmp, name, "MOST_DIAG.00000")).read()


def test_zsolars_not_in_restart(cold_restart):
    """4ebec57: zsolars was written with mpputgp (an out-of-bounds gather) and never read back."""
    r = read_restart(cold_restart[0])
    assert "zsolars" not in r


def test_soilalbedo_applies_under_a_star(tmp_path):
    """Regression (passes before and after): on a cold start radini computes the star-weighted ground
    albedo first and landini's namelist then sets soilalbedo over it, so soilalbedo applies."""
    m = model(str(tmp_path), "alb", outputfaulttolerant=True)
    m.configure(**earth(startemp=STAR, soilalbedo=0.3))
    m.run(years=1, crashifbroken=True, clean=False)
    r = read_restart(os.path.join(str(tmp_path), "alb", "MOST_REST.00000"))
    for k in ("dalbcl", "dalbcl1", "dalbcl2"):
        assert list(uniq(r[k])) == [0.3], (k, uniq(r[k]))


def test_soilalbedo_applies_on_restart(tmp_path, cold_restart):
    """da66baf: landini read the land albedo back from the restart, ignoring soilalbedo."""
    r, _ = _restart_run(str(tmp_path), "rst_alb", cold_restart[0], soilalbedo=0.3)
    for k in ("dalbcl", "dalbcl1", "dalbcl2"):
        assert list(uniq(r[k])) == [0.3], (k, uniq(r[k]))


def test_restart_takes_this_runs_star(tmp_path, cold_restart):
    """da66baf: a restart kept the ground albedo computed for the star of the run that wrote it."""
    m = model(str(tmp_path), "star2", outputfaulttolerant=True)
    m.configure(**earth(startemp=3500.0, restartfile=cold_restart[0]))
    m.run(years=1, crashifbroken=True, clean=False)
    diag = open(os.path.join(str(tmp_path), "star2", "MOST_DIAG.00000")).read()
    overall = float(re.search(r"Overall ground albedo:\s*([0-9.Ee+-]+)", diag).group(1))
    r = read_restart(os.path.join(str(tmp_path), "star2", "MOST_REST.00000"))
    assert abs(uniq(r["dalbcl1"])[0] - round(overall, 6)) < 1e-6      # NSIMPLEALBEDO=1: broadband in both bands


def test_consistent_restart_unchanged(tmp_path, cold_restart):
    """da66baf, regression: a restart whose albedo already matches its settings keeps it exactly."""
    before = read_restart(cold_restart[0])
    after, _ = _restart_run(str(tmp_path), "same", cold_restart[0])
    for k in ("dalbcl", "dalbcl1", "dalbcl2"):
        assert np.array_equal(before[k], after[k]), k


def test_single_record_postprocesses_finite(tmp_path):
    """4b6b5dc: a run of one output interval (NSTPW steps) was written as 12 all-NaN bins."""
    m = model(str(tmp_path), "short")                       # strict: no outputfaulttolerant
    m.configure(**earth(runsteps=int(7200 // 45)))          # NSTPW = 7200 // timestep: one record
    m.run(years=1, crashifbroken=True, clean=False)
    import netCDF4
    ts = np.array(netCDF4.Dataset(os.path.join(str(tmp_path), "short", "MOST.00000.nc"))["ts"][:])
    assert ts.shape[0] == 1 and np.isfinite(ts).all()


def test_crash_runs_once(tmp_path, monkeypatch):
    """4b6b5dc: a crash called _crash() twice ('File exists', 'cannot stat')."""
    monkeypatch.setattr(exo.Model, "integritycheck", lambda self, *a, **k: (_ for _ in ()).throw(RuntimeError("forced")))
    calls = []
    orig = exo.Model._crash
    monkeypatch.setattr(exo.Model, "_crash", lambda self: (calls.append(1), orig(self))[1])
    m = model(str(tmp_path), "boom")
    m.configure(**earth(runsteps=int(7200 // 45)))
    with pytest.raises(exo.ExoPlaSimCrash):
        m.run(years=1, crashifbroken=True, clean=False)
    assert len(calls) == 1
    assert "MOST_REST.00000" in os.listdir(os.path.join(str(tmp_path), "boom_crashed"))
