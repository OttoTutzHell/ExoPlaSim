# December 2026 changes: what, why, how to verify, how to re-run

This branch (`claude/happy-fermat-j8lb78`, merged into `master`) adds an equivalence test for the
November performance work and fixes four bugs found while running Ki-Engir experiments with this fork.
Everything here can be checked from this repository alone; the Ki-Engir experiments additionally need
the Obsidian vault's `tools/exoplasim/` (boundary files and restarts), noted where it applies.

## 1. The changes

| commit | change | type |
|---|---|---|
| `ad6070c` | `audit/equivalence/`: four-build equivalence test of the November performance work (results in its README) | test + docs |
| `4ebec57` | `radmod.f90`: `zsolars` is no longer written to the restart; nor are nine albedo records written at start-up | fix |
| `da66baf` | `landmod.f90`: on a restart the background land albedo is rebuilt from this run's settings, not read back | fix, **behaviour change** |
| `4b6b5dc` | `pyburn.py`: a run with one output record is written as is (was 12 all-NaN bins); `__init__.py`: a crash runs `_crash()` once (`ExoPlaSimCrash`) | fix |
| `a03b8ea`, reverted in `be76ea1` | a `GROUNDALBFIX` radmod entry, added on a wrong diagnosis (see §2.3) and removed | none net |
| this commit | `tests/` (regression tests), this file, `.gitignore` for build products | test + docs |

## 2. Why each fix, and what it changes

### 2.1 `zsolars` in the restart (`4ebec57`)
`radstop` wrote the 2-element array `zsolars` with `mpputgp`, a gather of full grid fields: it reads
`NHOR` points per process from a 2-element array, an out-of-bounds read. On 1 CPU the stub copied 2
values; under MPI the record held uninitialized memory (1.74e266). Nothing reads it back (the reader is
commented out) and the values are recomputed at every start, so it is no longer written. The nine
`put_restart_array` calls in `radini` ran before the restart unit was open and only produced a stray
`fort.34`; removed too. **Effect on results: none** (30-day states bit-identical in every other field
at 1 and 2 cores; old and new restarts load in either direction).

### 2.2 Land albedo on restart (`da66baf`) — behaviour change
`landini` restored `dalbcl`, `dalbcl1`, `dalbcl2` from the restart. They are configuration: `ALBLAND`,
the star-weighted ground albedo `radini` computes for this run's star, or a `*0174.sra` surface file.
Read back from a restart they (a) silently ignored `soilalbedo`, and (b) kept the ground albedo of the
star that wrote the restart. They are now rebuilt exactly as on a cold start (the `limitwater` block
already does the same for the soil water capacity).

**What changes for you:** a run started from a restart now uses its own `soilalbedo` and star. Where the
restart already matched (the usual case: continuing a run with unchanged settings) nothing changes,
bit for bit. Where it did not, results differ from the old code: a Ki-Engir restart written under a
2,825 K star carried 0.215296 into 2,879 K runs; it now gets 0.215928. That 0.0006 is enough to make a
year's trajectory diverge chaotically (weather noise, not a climate change). `NEWSURF=2` in
`landmod_namelist` is no longer needed to apply a new land albedo on a restart.

### 2.3 Why `GROUNDALBFIX` was added and removed
A Ki-Engir branch run from a restart with `soilalbedo=0.30` came out bit-identical to its control. It
was first read as `radini` overwriting the albedo whenever a star is set, and `GROUNDALBFIX` was added.
The regression tests showed that diagnosis wrong: the init order is `radini` (computes the star-weighted
albedo) then `landini` (its namelist sets `DGROUNDALB` over it), so on a cold start `soilalbedo` always
applied. The cause was the restart (§2.2) alone. `GROUNDALBFIX` was redundant and is reverted.

### 2.4 Short runs and double crash (`4b6b5dc`)
Output is written every `NSTPW = 7200 // timestep` steps (one day at 30-minute steps). A run of one
output interval has one record; `pyburn` interpolated it into 12 monthly bins, every one 0/0 = NaN, and
the integrity check then reported a crash for a run that had finished (with zero records postprocessing
fails outright, which `outputfaulttolerant=True` tolerates). One record is now written as is; files with
two or more records are unchanged (all 100 variables identical on a 30-record file). Separately,
`_crash()` raised inside the run loop's `try`, whose handler called `_crash()` again ("mkdir: File
exists", "mv: cannot stat"); it now raises `ExoPlaSimCrash` (a `RuntimeError`, so existing handlers
still catch it) and the three outer handlers re-raise it.

## 3. How to verify

```bash
python -m pytest -q tests                                  # 7 tests; ~25 s on 4 cores, build included
```
Each test failed on the code before its fix (checked on `master` before the merge: 5 failed, and the
2 that passed are the no-change regressions). The equivalence test of the performance work is in
`audit/equivalence/README.md` (four builds, restart-state and 4-year climate comparison).

## 4. Environment used

| item | version |
|---|---|
| OS, CPU | Ubuntu 24.04, 4-core Intel Xeon @ 2.10 GHz (cloud container) |
| compilers | GNU Fortran / gcc 13.3.0; Open MPI 4.1.6 (for `ncpus > 1`; as root add `--allow-run-as-root` to `mpi_opts`) |
| Python | 3.13; numpy 2.5.3, scipy 1.18.1, netCDF4 1.7.5, matplotlib 3.11.2, meson 1.12.1, ninja 1.13.2 (meson and ninja are needed for the f2py build of `pyfft`) |
| build flags | `-O3 -march=native -funroll-loops` (default since `143d13a`); `-fcheck=all` only in debug builds |

```bash
apt-get install -y gfortran libopenmpi-dev openmpi-bin
pip install numpy scipy netCDF4 matplotlib meson ninja pytest
```
`-march=native` makes binaries machine-specific and changes rounding between machines; for
bit-for-bit comparisons build on one machine (or build both sides without it, see `setup_trees.sh`).
ExoPlaSim reuses any executable it finds in `exoplasim/plasim/run/`; pass `recompile=True` after
changing Fortran sources or switching commits.

## 5. Re-running the Ki-Engir experiments (December 2026)

These need the vault's `tools/exoplasim/` (boundary files `boundary/Ki_T21_surf_0172.sra`,
`boundary/Ki_T21_surf_0129.sra`, restarts under `restart/`) and its `scripts/run_branch.py` and
`scripts/score_acceptance.py`. Results are written up in the vault: `Eversun/Geography/Ki-Engir GCM Run
(Scope).md` §6 ("The untested dials") and `Ki-Engir GCM Acceptance Test.md`.

**Which code built which run** (for bit-for-bit reproduction, build from that commit):

| runs | built from | note |
|---|---|---|
| `k60_ctl`, `k60_soil15`, `k60_wolf`, `k60_p05` | `4ebec57` | restart albedo read back (0.215296) |
| `k60_alb30`, `k60_alb12`, `k60_ns2check`, `k60_ctl2` | `a03b8ea`, with `NEWSURF=2` for the albedo branches | land albedo rebuilt; `GROUNDALBFIX` present but redundant |

Built from `master` after this merge, the control picks up 0.215928 (§2.2) and so reproduces the
setup of `k60_ctl2`, not `k60_ctl`'s exact numbers; the two controls differ by weather only
(up to 1 K at a site, ~20 mm/yr on a regional mean).

**Commands** (from the vault's `tools/exoplasim/`, with this repository on `PYTHONPATH`):

```bash
gunzip -c restart/ki_t21_replay_rc070_y42.rest.gz > runs/ki_t21_replay_rc070_y42.rest
RC="--flux 1800 --teff 2879 --set rcritmod@rainmod_namelist=0.70 --set tswr1@radmod_namelist=0.3 --set tswr2@radmod_namelist=0.18 --set tswr3@radmod_namelist=0.002"
R="--from 42 --restart runs/ki_t21_replay_rc070_y42.rest"
python3 scripts/run_branch.py k60_ctl    10 1 $R $RC
python3 scripts/run_branch.py k60_soil15 10 1 $R $RC --cfg soilwatercap=1.5
python3 scripts/run_branch.py k60_alb30  10 1 $R $RC --cfg soilalbedo=0.30
python3 scripts/run_branch.py k60_alb12  10 1 $R $RC --cfg soilalbedo=0.12
python3 scripts/run_branch.py k60_wolf   10 1 $R $RC --cfg starspec=$PWD/../../../ExoPlaSim/exoplasim/stellarspectra/wolf.dat
python3 scripts/run_branch.py k60_p05    10 1 $R $RC --bar 0.5
python3 scripts/score_acceptance.py runs/k60_ctl --res T21 --years 3      # likewise for each branch
```
(Adjust the `starspec` path to this repository's `exoplasim/stellarspectra/wolf.dat`; `wolf_hr.dat`
must sit beside it.) Built from `4ebec57`/`a03b8ea` the albedo branches also need
`--set newsurf@landmod_namelist=2`; from `master` they do not. One T21 model year takes ~6 min on one
core; four 10-year branches run side by side on 4 cores in ~1 h. `run_branch.py` calls `analyse.py` at
the end, which needs the vault's map cache (`tools/bootstrap-build-cache.py`); without it that step
errors harmlessly after the run has finished.

**Known quirks:** `exoplasim/plasim/run/most_plasim_run` is a tracked file the wrapper rewrites at run
time (restore it before committing). The year-1 output of a branch is numbered from the restart year
(`MOST.00042.nc` for model year 43).
