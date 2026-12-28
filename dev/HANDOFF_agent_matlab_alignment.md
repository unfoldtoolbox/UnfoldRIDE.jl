# Handoff for an agent: MATLAB RIDE alignment (state 2026-11-30)

Read this first, then `dev/PLAN_align_with_matlab_RIDE.md` (the original plan, Parts A–D) and
`dev/CHANGES_matlab_alignment.md` (the human summary). The user-facing docs are
`docs/src/12-the_config_struct.md` and `docs/src/13-differences_to_original_ride.md`.

## Where things stand

- Branch `claude-feature-implementation`: 36 commits from `5c79eb9` (plan) to the commit that adds this file. Nothing
  is pushed and there is no PR. The working tree is clean except the untracked `dev/RIDE/`.
- The commits are split into seven stacked branches, each ending at an existing commit (no history was rewritten).
  Each pull request should target the branch before it, and `align/01` targets `main`:
  `align/01-setup-and-bugfixes` (`5c79eb9`..`d4864be`), `align/02-latency-estimation` (..`212ff6b`),
  `align/03-heuristics` (..`1332fe1`), `align/04-classic-decomposition` (..`8ae9cba`),
  `align/05-outer-loop-postprocessing` (..`0635fc7`), `align/06-matlab-validation-fixes` (..`18466bc`),
  `align/07-review-fixes-and-handoff` (the review fixes, these documents, figures and debug scripts).
  `align/01` also contains the 37 earlier commits of this branch that are not in `main` (before `5c79eb9`).
- Plan Parts A–C are implemented. Part D defaults were chosen as follows (the maintainer should confirm them):
  Woody initial latencies are the default, `heuristic3_threshhold = 0.0`, `iteration_limit` includes the final
  pass, `residue_to_c = true`.
- After the plan, two causes of the remaining ClassicMode latency gap were found and fixed: `6fab3bd` (full-epoch
  C template) and `728e5d2` (`epochwise_prefilter`). Then `18466bc` (UnfoldMode detrends and tapers the C template
  via `c_template_from_unfold`).
- A code review on 2026-11-30 led to these fixes (branch `align/07`):
  - `filter_epochs_before` keeps each epoch's mean and averages overlapping epochs. The new
    `epoch_mean_removal` option (default false) restores MATLAB's mean removal, and the samp_face harness, the plot
    script and the notebook set it to true.
  - `compare_with_matlab.jl` uses a fresh seeded RNG per run.
  - The heuristic-1 docstring now says that fixed latencies still shift with the centring, as in `RIDE_call.m:279`.
  - A new testset "default 4 Hz cross-correlation recovers the simulation" in `test/test-algorithms.jl`.
  - Review findings not acted on, all left for the user to decide:
    - Woody needs at least two trials.
    - Inner convergence freezes a component whose change grows at first; check against MATLAB's `c_change`.
    - Heuristic 3's threshold fails for negative maxima.
    - UnfoldMode's `c_erp` includes the residue.
    - The released final C silently drops edge trials.
    - Interim results pair old components with new latencies.
- Tests pass (`julia --project=. -e 'using Pkg; Pkg.test()'`). The Documenter build and the Pluto notebook
  `dev/nb-2026-10-08-real-data.jl` have **not** been run since the changes.

## Current numbers (`dev/compare_with_matlab.jl`, samp_face)

| Mode | Latency r | ±2 samples | Notes |
| --- | --- | --- | --- |
| Classic, 65 ch | 0.994 | 82.7 % | waveforms S/C/R r 0.997/0.992/0.995, min C channel 0.798 |
| Classic, ch44 | 0.999 | 91.9 % | own seeded RNG per run (was 92.5 % with the shared RNG) |
| Unfold, 65 ch | 0.832 | 27.7 % | deterministic across 5 seeds |

## Hard constraints

- **Never modify `dev/RIDE/`.** It holds the original MATLAB RIDE (GPL), is untracked and is the reference. For
  instrumentation, copy files to the scratchpad and edit the copies.
- Do not push, open PRs or split branches unless the user asks. Splitting into branches was only discussed
  theoretically (see below).
- When the user says "investigate" or "do not implement yet", keep everything in scratch scripts.
- Commit messages end with the Co-Authored-By line from the system reminder.

## Environment

- Windows. Use Git Bash or PowerShell. **No python.** Julia 1.12; MATLAB R2023b via `matlab -batch "..."`.
- Tests: `julia --project=. -e 'using Pkg; Pkg.test()'`.
- Comparison: `julia --project=dev dev/compare_with_matlab.jl` takes about 8 minutes, so run it in the
  background. It provides `load_samp_face`, `samp_face_config()` and `compare_to_matlab`, and can be
  `include`d from scratch scripts.
- Figures: `julia --project=dev dev/plot_compare_with_matlab.jl` takes about 9 minutes and writes
  `dev/figures/matlab_comparison/*.png`, which `dev/CHANGES_matlab_alignment.md` embeds. Each mode gets its own
  seeded RNG, so its numbers are reproducible (Classic r 0.994 / 82.7 %, Unfold r 0.832 / 27.7 %).
- Regenerating the MATLAB reference: `dev/MATLAB_RIDE_export.m` writes `dev/data/matlab_results_{all,ch44}.h5`.

## Code map (what changed where)

- `src/ride/ride_structs.jl`: `RideConfig`. New fields: `heuristic4`, `epochwise_prefilter`,
  `initial_latency_method`, `xcorr_lowpass`, `taper_fraction`, `release_windows_in_final`,
  `inner_iteration_limit`, `inner_convergence`, `r_min_onset`, `baseline_range`, `residue_to_c`, plus
  single-latency result fields. `heuristic2_rng` is a MersenneTwister stored in the config, so it **mutates
  across runs**.
- `src/ride/ride_shared_methods.jl`: Woody initialization (`initial_peak_estimation`), `c_pattern_matching`
  (full-epoch template via `epoch_template`, `findxcorrpeak` with normalized xcov and curve filter),
  `update_c_latencies!` (heuristics 1–4, shared by both modes), `center_latencies!`, `c_nominal_start`,
  `c_search_range`, `filter_before`, `filter_epochs_before`, `lowpass_filter` (FFT, 10x zero padding like
  MATLAB `filtering10/20`), `detrend_linear`.
- `src/ride/ride_classic_methods.jl` / `ride_classic_algorithm.jl`: inner decomposition (restart from zero,
  per-trial detrend + Tukey taper with alpha = 2*taper_fraction, convergence stop), final pass with released
  windows, post-processing.
- `src/ride/ride_unfold_methods.jl` / `ride_unfold_algorithm.jl`: `unfold_decomposition`,
  `c_template_from_unfold`.
- Tests: `test/test-ride_shared_methods.jl` (includes `ride_unfold_methods.jl`) and `test/test-algorithms.jl`.

## MATLAB reference details that matter

- `RIDE_iter.m` detrends each trial's window by a line through the **edge means** (`RIDE_detrend`) and tapers
  it, inside **every** inner estimation step. This is what makes ClassicMode match.
- MATLAB's pattern matching uses a full-epoch template, lowpassed as a whole epoch with the mean taken over
  the epoch, `xcov(...,'coeff')` over equal-length signals, and a lowpassed + detrended curve searched within
  ±dur. It calls `nearest_latency` with `lat+199` (off by one, reproduced on purpose).
- `filtering10/20` are FFT low-passes with 10x zero padding; `a=1` removes DC.
- When comparing curves: MATLAB curve length 398 vs Julia 401, so align Julia `xc[2:399]`; MATLAB index =
  lag + 200.

## Open question for the user (the next decision)

UnfoldMode's latencies diverge from MATLAB's. Findings (all scratch):

- First update from MATLAB's initial latencies, % of candidate latencies within ±2: MATLAB components through
  the Julia pipeline 99.4; Classic (current) 98.8; Classic with continuous FIR filter 85.5; Classic mean+taper
  86.1; Classic median without taper 19.7; Classic mean, no taper, FIR (≈ least squares) 38.2; Unfold 32.9.
- Classic with mean and no taper converges to the Unfold fit (S/R/C r 0.999/0.994/0.995), so the Unfold
  implementation is correct.
- Early stopping does not matter (98.3 vs 98.8; 86.1 vs 86.1; 37.6 vs 38.2 without it).
- Per-trial trend regressors (offset + slope per trial per window, ridge): worse alone (22–24 %, r 0.65); they
  absorb the component shape. With post-hoc S/R detrend+taper: 32–43 %. Best full loop r 0.916 / 31.8 %.
- Tapered FIR basis: no change alone (32.4 %); best combination full loop r 0.945 / 33.5 %.
- Conclusion: RIDE's fixed point with edge-based per-trial detrending inside each step cannot be reproduced by
  any least-squares fit.

The user was asked to choose between:

1. **Document as intended**: add the explanation above to `docs/src/13-differences_to_original_ride.md`.
2. **Prototype a hybrid mode**: estimate latencies the ClassicMode way, then fit Unfold once with those latencies
   (keeps covariates/formulas in the final components).

Wait for their answer; do not implement either one unasked.

## Other offers not yet accepted

- Push the `align/*` branches and open the stacked pull requests. Only do this when the user says so. The middle
  branches don't match MATLAB yet; ClassicMode only reaches the validation numbers with `align/06`.
- Research-software practices: run the formatter / pre-commit, build the docs, add a NEWS/changelog entry, bump to
  0.2.0 (defaults changed = breaking), and add a ch44 regression test against `matlab_results_ch44.h5` to CI.

## Debug scripts: `dev/debug_matlab_alignment/`

All paths are relative to the repo. Run the Julia scripts with
`julia --project=dev dev/debug_matlab_alignment/<script>.jl`. They `include` `dev/compare_with_matlab.jl` and read
the MATLAB dumps from `mdbg/`.

- `mdbg/RIDE_call_dbg.m`, `mdbg/dbgw.m`, `mdbg/run_dbg.m`: instrumented copy of MATLAB RIDE. It writes, per
  iteration, `/itN/{comp, lat_used, cand_raw, curves, no_p, l_change, c_change, corr}` to `mdbg/dbg_ch44.h5` and
  `mdbg/dbg_all.h5`. `comp` is (samples, channels, component) with component order S, C, R. To regenerate, run
  `matlab -batch "run_dbg"` from inside `mdbg/`. It needs `dev/RIDE/` to be present.
- `.gitignore` keeps `RIDE_call_dbg.m` (a modified copy of GPL code; the repo is MIT) and the h5 dumps (about
  8 MB) out of git. They exist only on this machine. Without them, copy `dev/RIDE/RIDE_call/RIDE_call.m` to
  `mdbg/RIDE_call_dbg.m`, give it a third argument `dbgfile`, and call `dbgw(dbgfile, '/itN/...', x)` after each
  iteration's latency update.
- `jdbg.jl`–`jdbg6.jl`: analysis of the ClassicMode latency gap. `jdbg2` writes `curves_it1.h5` next to itself.
- `udbg.jl`–`udbg8.jl`: analysis of the UnfoldMode divergence. `udbg5` covers the component/residue/template swaps
  and the Classic variants; `udbg6` the trend regressors (its own sparse LS deconvolution, which a sanity check
  shows equals Unfold); `udbg7` the tapered basis; `udbg8` early stopping.
- These are throwaway analysis scripts. Several were written against intermediate code states, so the older ones
  (`jdbg*`, `udbg`–`udbg4`) may need small fixes before they run against HEAD.
