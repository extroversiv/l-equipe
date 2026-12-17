# Session memory — cpp-optimization branch

## State
- Branch `cpp-optimization`, HEAD `5a77b3d`. Working tree clean except IDE noise (`.idea/editor.xml`).
- `memory.md` (this file) is untracked.
- Verify anytime: `cd tests && make check` (1017 unit checks + bitwise golden diff), `lean proofs/Exactness.lean` (needs `~/.elan` on PATH; Lean 4.37.0 installed manually from tarball), bench: `tests/build/golden_run bench 20000|200000`.
- Golden reference: `tests/golden/expected.txt` (captured at `-O2` from pristine code). 200k-spike `finalStateHash` must stay `baaf7b2f27b720ff`; 20k hash `abf0f5cbd9a2b324`.

## Measured speedups (A/B on this machine, `-O2`, bench = `golden_run bench`)
| Change | 20k spikes cpu_seconds | 200k spikes | Notes |
|---|---|---|---|
| master (pristine) | 2.507s | 20.55s | from `7ad1440` commit message |
| after `7ad1440` | 0.239s (10.5x) | 2.30s (8.9x) | commit message numbers |
| after `e3c0df8` | 0.223 → 0.195s (~13%) | 2.03 → 1.89s | A/B vs `7ad1440` binary |
| after `889f26b` | 0.19 → 0.176s (~8%) | — | wHalf/rapAS caching |
| HEAD `5a77b3d` | ~0.18–0.20s (noisy) | 1.86–1.88s | **~11x vs master** |

Rejected experiments, measured: spin-pool threading 0.20s → 2.4–2.5s wall (~12x slower); eager spike-time recompute 0.195–0.203s vs 0.204–0.213s (slightly slower); `-O3` 0.199 / `-march=native -ffp-contract=off` 0.193 / `-O3 -march=native` 0.200 vs `-O2` ~0.20 (noise, no gain — all golden-MATCH).

## Commits this session (on top of `7ad1440`, `5ab6d59`, `b9750a2`, `87158a2`)
1. `7ad1440` — hot-path optimization: flat `jacobian` storage (was 4-D nested vectors with fill-copied resizes), in-place `calc_JacElem_*` (were by-value returns), raw-pointer `multiply_JacobianONS` with DIM==1 postsynaptic-only path, `spikes.assign` buffer reuse, skip dead `dummy_PostUpdate`. 200k bench 20.6s → 2.3s.
2. `e3c0df8` — fused `PTC_and_prime` in `LE_rapidtheta` (one `tan` shared by PTC/PTCprime) via new virtual `LE_neuron::evolve_spike_and_calcJacElem` (default = old two-call sequence); all-phase fast path in `calcJacobian_and_updateNeurons` (fill diagonals with 1, iterate only synapses, same rng draw order incl. dummy draw for empty synapse lists); ONS row copied to scratch buffer so `__restrict` is well-defined and elementwise loops vectorize. 0.223 → 0.195s (20k).
3. `2179991` — `proofs/Exactness.lean`: Lean 4 (core only, no Mathlib) proofs that the changes are equal as functions: doubles = kernel `Float`, libm/rng = opaque functions. Theorems `ptc_fusion`, `fused_update_exact`, `fast_path_exact` (foldl-update vs find? under Nodup posts), `row_copy_exact`. `#print axioms`: only `[propext, Classical.choice, Quot.sound]`, no sorry.
4. `889f26b` — `LE_rapidtheta` caches `wHalf = w/2` (exact) in `set_externalCurrent` and `rapAS = rap*AS`; used in PTC/PTCprime/PTC_and_prime. 0.19 → 0.176s. Plus `tests/Makefile` gets `-MMD -MP` header dep tracking (stale-header rebuilds caused confusion mid-session).
5. `5a77b3d` — review cleanup: row-copy scratch kept out of the `#ifdef PAR` branch in `LEons.cpp`; comment fixed.

Net (see table above): 200k-spike bench 20.55s → ~1.88s (~11x), bitwise-identical output verified at every commit.

## Current bottlenecks (profile of 2M-spike bench, self time)
- `LE_ons::orthonormalizeONS` ~34% (projection reductions = serial FP chains; floor under bitwise exactness; cumulative `calc_LyapunovExponents` 43%)
- `get_spikeTime`/`calc_spikeTime` ~18% (`find_nextSpikes`/`prespike` ~22% cumulative): all N neurons recompute `(thr−state)/w` per event — deliberate, see below
- `tan`+`atan`+`PTC_and_prime` ~23% (one each per postsynaptic update)
- `multiply_JacobianONS` ~8%, `evolve_dt` ~6%, jacobian scaffolding ~4%

## Deliberate design decisions (do not "fix")
- **No `spikeTime -= dt`**: lossy; each event's rounding accumulates in spikeTime independently of state, breaking state↔spike-time consistency and polluting perturbation/distance (Lyapunov) measurements — a zero-perturbation run would show growing distance. Demonstrated empirically (drift ~N·ulp; after state reset, recompute returns exact value, decrement keeps 0.1 drift after 1e7 events). Original master code already had this; comment in `LE_phaseneuron::evolve_dt`.
- **Bitwise exactness is the hard constraint**: no FP reassociation, no FMA, no vectorized reductions, no approximate spike times. Everything is golden-diff-verified.

## Tried and rejected (measured)
- `-O3` / `-march=native` / `-ffp-contract=off`: bitwise-identical golden output, but no measurable speedup (hot loops are reductions).
- Per-spike multithreading (spin-wait pool over per-neuron loops / ONS j-loop): bitwise-correct hash but ~12x slower wall at N=200 (sync overhead + worker starvation on loaded machine). Reverted; not in branch. Only revisit for very large N with a blocking pool.
- Eager spike-time recompute in `evolve_dt` (skip virtual call on read): golden-clean but slightly slower A/B (0.204–0.213 vs 0.195–0.203). Reverted.
- `__restrict` directly on ONS row pointers: UB (rows share one allocation) → SIGBUS at -O2. Fixed by copying the row into `rowBuf` (separate allocation).
- BLAS build does NOT match golden bitwise (gslcblas `dnrm2` uses scaled sum-of-squares) — pre-existing at HEAD, not caused by this branch; BLAS-path output is identical before/after this branch's changes.

## Known theoretical edge
- DIM==1 multiply skips non-postsynaptic neurons assuming `0 + 1*x == x`; fails bitwise only for `x = -0.0`. No occurrence in golden scenarios; harmless downstream.

## Not done (declined)
- SoA refactor of neuron storage (flat arrays for state/w/spikeTime/tauM/threshold) to speed up `find_nextSpikes` via vectorized division + L1 locality — est. 5–10% more, but invasive (state lives in polymorphic neuron objects). User said no for now.

## Environment notes
- macOS x86_64, 8 cores, Apple clang 17. Lean installed via manual tarball to `~/.elan/toolchains/leanprover--lean4---v4.37.0` (elan download kept timing out; use `curl -L -C -` to resume). Machine is shared/loaded — wall-clock timings are noisy; use `cpu_seconds` from the bench and A/B against a HEAD binary.
