# Equivalence test: the November 2026 performance work

Does the optimized model (commits `143d13a`, `d61bbb0`, `a165f1c`: Legendre/FFT/radiation/`hdiffo`
rewrites plus `-march=native -funroll-loops` and dropping `-fcheck=all`) compute the same climate as
the code before it (`4b465fb`)?

**Verdict: yes, within rounding.** The code rewrite perturbs the model exactly as much as a
compiler-flag change does on unchanged code, at every horizon tested, and the multi-year climate of
the new code is indistinguishable from the old.

The earlier check in `IMPLEMENTATION_NOTES.md` (`max_diff = 0.0` between the 1-core and 2-core
`legmod` paths) compared two paths of the *optimized* build with each other. This one compares
against the code before the optimizations.

## Design

Four builds, so the code change and the flag change can be separated (`setup_trees.sh`):

| build | code | flags | role |
|---|---|---|---|
| A | old | old (`-O3 -fcheck=all`) | reference |
| D | old | new (`-O3 -march=native -funroll-loops`) | rounding-only perturbation: the noise floor |
| C | new | old | the code rewrite alone, with bounds checking on |
| B | new | new | what production runs use |

Configuration (`run_one.py`): THAI Hab 1 tidally locked aquaplanet (as `audit/scripts/thai_hab1.py`),
T21 L10, 30-minute step, **precision 8** (what the Ki-Engir runs use). Machine: 4-core x86-64, gfortran 13.3.

Two measurements:
1. **Short horizons**: the full restart state, field by field (`compare_rest.py`; 184 fields: spectral
   prognostics, surface, sea ice, ocean, accumulators). Reported: worst field's max|diff| / field RMS.
2. **Climate**: years 2–4 of a 4-year run from rest, global diagnostics from `audit/scripts/compare.py`
   (`climate_compare.py`). Old code {A, D} vs new code {C, B}: a code bug would make the pairs
   separate by more than the members differ within a pair.

## Results

**Reproducibility.** The same build rerun gives a bit-identical state (the RNG seed record differs,
being clock-based, and feeds nothing in this configuration). Also true with ocean diffusion on.

**Short horizons**, worst relative field difference vs A:

| run | horizon | C (code only) | D (flags only) | B (both) |
|---|---|---|---|---|
| T21 default | 1 step | ~1e-13 ¹ | ~1e-13 ¹ | ~1e-13 ¹ |
| T21 default | 1 day | 1.5e-11 | 1.4e-11 | 1.2e-11 |
| T21 default | 30 days | 2.8e-9 | 2.0e-9 | 3.3e-8 |
| T21 `oceandiffusion=5e4` | 2 days | 3.4e-12 | 4.1e-12 | 3.5e-12 |
| T21 `oceandiffusion=5e4` | 5 days | 1.8e-10 | 1.8e-10 | 1.8e-10 |
| T21 `oceandiffusion=5e4` | 10 days | 8.0e-11 | 9.4e-11 | 7.5e-11 |
| T21 `oceandiffusion=5e4` | 30 days | O(1) ² | O(1) ² | 1e-2 ² |
| T42 default | 1 day | 2.6e-11 | 5.1e-11 | 2.0e-10 |
| T42 default | 10 days | 3.0e-10 | 2.8e-10 | 6.7e-10 |

¹ Excluding `aqvi`, an accumulator ~1e-20 after one step, where 3e-20 absolute shows as a ratio of 5.
² A single cloud cell flips (`dcc` max diff 0.9) and the trajectories separate. C vs D, which differ
only by rounding, separate by the same amount: chaos, not a code difference. Ocean diffusion's flux
(`xofluxa`) is zero at day 2 and active by day 10, so the 10-day row exercises the rewritten `hdiffo`.

**2-core MPI**, 30 days: A 1-core vs A 2-core 6.6e-9; B 1-core vs B 2-core 3.0e-8; A 2-core vs B 2-core 7.1e-9.

**Bounds checking.** Build C (new code, `-fcheck=all`) ran 30 days at T21, 30 days with ocean
diffusion and 10 days at T42 with no runtime error.

**Climate** (years 2–4, `climate_compare.py runs 3 y4`): on all 23 global quantities the
between-pair difference is smaller than the within-pair spread (ratio 0.01–0.69; none above 2).
Examples: global T_s 238.2/238.2/238.2/238.3 K (A/D/C/B); planetary albedo 0.2993/0.2996/0.2994/0.2987;
global precipitation 528.3/528.6/527.8/529.8 mm/yr. RMS difference of the annual-mean T_s map, every pair:
0.43–0.58 K, with A–D (rounding only) at 0.58.

## Limits

- **Spin-up, not balance.** Years 2–4 from rest, TOA net −8.3 W/m². The test compares trajectories,
  so this suffices for equivalence; it says nothing about the converged climate.
- **One configuration for the climate test**: aquaplanet, default options. Land, `nirabsorption`,
  ocean diffusion and T42 were checked only at short horizons (state equivalence), not for climate.
- **Four members.** Enough to catch a systematic shift larger than the internal spread
  (~0.1 K global T_s, ~2 mm/yr precipitation), not a smaller one.
- **Found and fixed:** on the 2-core path the restart record `zsolars` held uninitialized memory
  (1.74e266), identical in the old and new code. `radstop` wrote the 2-element array with `mpputgp`,
  which gathers `NHOR` points per process: an out-of-bounds read. The record was never read back,
  so it is no longer written; nor is the startup block of nine `put_restart_array` calls in `radini`,
  which ran before the restart unit was open and only produced a stray `fort.34`. After the fix,
  30-day states at 1 and 2 cores are bit-identical to the unfixed build in every other field, and
  old and new restarts load in either direction.

## Rerun

```bash
cd ExoPlaSim && bash audit/equivalence/setup_trees.sh eqtrees
python3 audit/equivalence/run_one.py eqtrees/A A_s48 48      # likewise D, C, B; runs land in eqtrees/runs/
python3 audit/equivalence/compare_rest.py eqtrees/runs/A_s48/MOST_REST.00000 eqtrees/runs/C_s48/MOST_REST.00000
python3 audit/equivalence/run_one.py eqtrees/A A_y4 4y       # likewise D, C, B; restart=FILE branches from a restart
python3 audit/equivalence/climate_compare.py eqtrees/runs 3 y4
```

Some step counts trip the wrapper's post-run check after the model has finished; the run directory
is then renamed `*_crashed` with `MOST_REST.00000` intact. Point `compare_rest.py` there. A 4-year
T21 run takes ~25 min per build with four builds sharing 4 cores.
