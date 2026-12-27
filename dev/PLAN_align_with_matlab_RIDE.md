# Plan: bring UnfoldRIDE's behaviour in line with the original RIDE

Audience: the agent that implements the changes.

## Goal and principles

1. `ClassicMode` should **behave** like the original MATLAB RIDE (`dev/RIDE/RIDE_call/`): same algorithmic features, so that results on real data agree closely. It is **not** a one-to-one port. Numerical identity with MATLAB is not a goal.
2. `UnfoldMode` uses the same features as `ClassicMode`, except that the inner decomposition loop is replaced by an Unfold deconvolution (that is the intended difference).
3. **Preserve UnfoldRIDE's code style and API structure:**
   - Keep working on continuous data + event tables, using the existing building blocks (`Unfold.epoch`, `subtract_to_data`, `subtract_to_data_epoched`, `build_c_evts_table`, `create_results`, DataFrame-based latency tables with `latency`/`fixed` columns, `RideResults`, `RideConfig` with `@with_kw`).
   - Implement each feature inside the existing files and functions (`ride_classic_algorithm.jl`, `ride_classic_methods.jl`, `ride_shared_methods.jl`, `ride_unfold_algorithm.jl`, `ride_unfold_methods.jl`, `ride_structs.jl`). Add a new function only where a new feature needs one; give it a descriptive Julia name and a docstring in the existing style.
   - Use Julia/DSP/Statistics idioms (e.g. `DSP` filters, `Statistics.median`, `DSP.xcorr` with explicit normalisation). Do **not** port MATLAB helpers such as `filtering10`, `median_2d`, `mean_nan`, `move2`, and do not mirror MATLAB index arithmetic or variable names.
   - Public API stays: `ride_algorithm(ClassicMode/UnfoldMode, data, evts, cfg)` and the kwargs form, same return values, all existing `RideConfig` fields keep their names. New config fields get defaults chosen so the algorithm behaves like the original; where a default changes existing behaviour, say so in the commit message and docs.
4. Each new feature is switchable through `RideConfig` where that is cheap, so users can compare old and new behaviour.

> **Make one git commit per feature change** (each step in Part C = at least one commit; split further if a step touches unrelated things). Run the package tests before every commit. Do not squash. Do not modify `dev/RIDE/` (original reference code).
>
> **Leftovers from a stopped earlier attempt** (a literal MATLAB port): the source and test files have been deleted. Only uncommitted MATLAB helper scripts remain in `dev/` (`MATLAB_RIDE_export.m`, `MATLAB_RIDE_export_intermediates.m`, `RIDE_call_dump.m`, `woody_dump.m`) together with their outputs `dev/data/matlab_results_{all,ch44}.h5`. Reuse them for validation (Step 1) and commit the ones you keep; don't recreate a MATLAB port in `src/`.

Tools on this machine: MATLAB R2023b (`matlab -batch ...`) and Julia. Reference data: `dev/RIDE/RIDE_call/example/samp_face.mat`, exported for Julia as `dev/data/matlab_ride_samp_face.h5`. Real-data notebook: `dev/nb-2026-10-08-real-data.jl`. MATLAB example config: `dev/MATLAB_RIDE_single_subject.m` (`s [0 500]`, `c [100 900]`, `r [-300 300]` ms around RT, 2 ms sampling, epoch `[-100 1000]`, all 65 channels).

---

## Part A – Behavioural differences found (reference)

Line references: `RIDE_call.m` = RC, `RIDE_iter.m` = RI.

### A1. Initial C latency

- Original: **Woody's method** (`woody.m`): cross-correlate each trial's C window (4 Hz low-passed, linearly detrended, Tukey-tapered) with the **average of all other trials**, mean-removed and normalised (`xcov 'coeff'`); x-corr curves **averaged over channels**; the x-corr curve is low-passed and detrended; the peak **nearest to zero lag** within ± half the window length is used; trials without a peak get a random latency; latencies are centred on the median.
- UnfoldRIDE: `argmax(abs(x))` in `c_estimation_range`, per channel. Unfold mode additionally runs an S+R-only Unfold fit and an extra pattern-matching pass first.

### A2. Latency update (pattern matching)

| Original (RC 187-281) | UnfoldRIDE |
| --- | --- |
| Residual = **unfiltered** data minus S and R | 20 Hz-filtered data minus S and R |
| Data **and template** low-passed at 4 Hz | Only data, 5 Hz (docs say 3 Hz) |
| Data linearly detrended over the C window; **no taper** | Tukey taper (`tukey_window`) on the data |
| Mean-removed, normalised cross-correlation of equal-length signals; averaged over channels; x-corr curve low-passed and detrended | Raw `xcorr` of the epoch with the short kernel |
| Search limited to ± half the C window around the current position | Global maximum over all lags |
| Peak **nearest to the current latency, any height** | Global max; heuristic 3 considers only peaks > 0.9·max |
| No peak → random latency, `std` of trials that have a peak, centred on the median; **not fixed** | heuristic 2: `Normal(mean(prev), std(prev))`, fixed forever |
| A trial freezes when its latency reverses **or stops changing**; starts at outer iteration 2 (initial estimate counts as history) | heuristic 1: strict reversal only, starts one iteration later |
| Update only if the correlation value improved compared with earlier iterations | missing |
| One latency per trial for all channels | per channel (classic); mean of per-channel latencies (unfold) |

### A3. Inner decomposition (classic only)

| Original (`RIDE_iter.m`) | UnfoldRIDE |
| --- | --- |
| Components restart from zero every outer iteration | S/R start from raw medians and are carried over |
| Up to 100 inner iterations, stops per component when the change converges | fixed 25 iterations |
| Each component window: linear detrend over the window edges, median, Tukey taper (α = 0.4) | median only, hard window edges |
| **Final pass** on unfiltered data with the mean: S and R windows released to the full epoch, C left-tapered and open to the right (absorbs the trend) | mean, windows kept |
| 20 Hz filter per trial (removes trial mean) | FIR filter on continuous data |

### A4. Outer loop & output

- Original: 4 outer iterations, the 4th decomposition is the final pass (no extra pass afterwards); stops early when ≥ 99 % of trials are frozen.
- UnfoldRIDE: `iteration_limit` iterations **plus** an extra final decomposition.
- Original post-processing (RC 297-356): baseline over 0–200 ms post-stimulus, residue = ERP − sum of stimulus-locked components, S gets the ERP baseline level, **C absorbs the residue**, reconstructed ERP `erp_new`, stimulus-locked component averages. UnfoldRIDE: none of that.
- Original R window is clipped to start ≥ 200 ms after stimulus and to end ≤ epoch end.

### A5. Bugs in UnfoldRIDE

1. `prepare_epoch_info`: `while` loop with commented-out body ⇒ infinite loop when events need trimming.
2. `filter_before` uses `vec(data)` and Unfold mode reshapes to `(1, :)` ⇒ multichannel Unfold mode merges all channels into one.
3. `filtering[1]` documented as 3 Hz, implemented as 5 Hz.
4. Unfold mode's heuristic 1 gating (`i > 1`) is inconsistent with classic.

### A6. Problems in the comparison set-up

1. The real-data notebook installs UnfoldRIDE from GitHub rev `tukey+filtering`, not the local checkout.
2. `import_data_from_hdf5` probably places S one sample early (time 0 is sample 51 of the epoch) – verify by re-epoching, then fix.
3. Notebook `r_range = [-0.3, 0.4]` vs MATLAB `[-0.3, 0.3]`.
4. MATLAB runs all 65 channels with shared latencies; the notebook uses channel 44 only.
5. Random latencies for no-peak trials cannot be reproduced across languages.

---

## Part B – Config changes (existing fields keep name and meaning)

| Field | Change |
| --- | --- |
| `c_estimation_range` | Unchanged meaning ("stimulus-relative range where C is looked for initially"); now used as the window for the Woody-style initial estimate (Step 4). |
| `tukey_window` | Unchanged meaning ("stimulus-relative range in which C may be found"); implementation changes to restricting the x-corr peak search to this range instead of tapering the data (Step 5). Update the docstring. |
| `filtering` | Unchanged structure. `filtering[1]` now low-passes data **and** template; cutoff configurable. |
| `heuristic1/2/3`, `heuristic2_rng`, `heuristic3_threshhold` | Same switches, semantics aligned with the original (Step 6). `heuristic3_threshhold` default 0.9 → 0.0 (all peaks compete, as in the original); allow 0 in the assert. |
| `iteration_limit` | Same name and default (4); now includes the final pass (Step 8). |
| New: `initial_latency_method = :woody` | `:woody` (original) or `:peak` (current peak picking). |
| New: `xcorr_lowpass = 4.0` | Cutoff (Hz) for `filtering[1]`. |
| New: `taper_fraction = 0.2` | Edge fraction for component tapering and detrending. |
| New: `inner_iteration_limit = 100`, `inner_convergence = 0.01` | Classic inner loop stopping. |
| New: `heuristic4 = true` | Only accept a new latency if its correlation improved. |
| New: `release_windows_in_final = true` | Classic final pass releases S/R windows (Step 7). |
| New: `r_min_onset = 0.2` | Earliest stimulus-relative start of the R window (`nothing` disables). |
| New: `baseline_range = [0.0, 0.2]`, `residue_to_c = true` | Post-processing (Step 9). |

`RideResults`: keep all fields and their meaning; add `s_erp_sl`, `r_erp_sl`, `c_erp_sl`, `erp_new`, `residue` (default empty).

---

## Part C – Steps (one commit per step or sub-step)

### Step 0 – Clean start

Begin from `HEAD` of `Claude-review`; commit this plan revision first.

### Step 1 – Comparison set-up (commits: harness; notebook fixes)

- Reuse/clean `dev/MATLAB_RIDE_export.m` to export MATLAB results (all channels and channel 44) to `dev/data/matlab_results_{all,ch44}.h5`.
- `dev/compare_with_matlab.jl`: runs both modes on the same data with a config equivalent to the MATLAB example and reports: correlation of single-trial C latencies (relative to their medians) with MATLAB's, share of trials within ±2 samples, correlation and RMSE of S/C/R waveforms.
- Fix the notebook (A6.1-A6.3).

### Step 2 – Bug fixes (one commit each): A5.1, A5.2, A5.3 (docs/implementation consistency)

### Step 3 – Shared multichannel latency estimation (commit)

- In `ride_shared_methods.jl`, let the cross-correlation step take all channels and average the x-corr curves before peak picking, producing one latency table for all channels. Classic mode then uses one shared latency table with per-channel decomposition instead of independent single-channel runs. Single-channel behaviour unchanged.

### Step 4 – Woody-style initial latency (commit)

- Extend `initial_peak_estimation` with `cfg.initial_latency_method`. `:woody`: epoch with `Unfold.epoch`, take `c_estimation_range`, low-pass/detrend/taper, cross-correlate each trial with the leave-one-out mean, pick the peak nearest zero lag within ± half the window, randomise no-peak trials (reuse heuristic 2 logic). Result goes into the existing latency DataFrame format.
- Unfold mode: use the same initial estimate; remove the extra S+R-only fit and the extra pattern-matching pass.

### Step 5 – Cross-correlation improvements (commit, or one per bullet)

In `findxcorrpeak` / the pattern-matching code paths of both modes:

- residual from unfiltered data (classic) / raw-data residual (unfold);
- low-pass data and template at `xcorr_lowpass` when `filtering[1]`;
- linear detrend of the epoch over the C search window instead of the Tukey taper;
- mean-removed, normalised cross-correlation; low-pass + detrend of the x-corr curve;
- restrict the peak search to `tukey_window`.

### Step 6 – Heuristics aligned with the original (one commit per heuristic)

- `heuristic1_monoton_latency_changes!`: treat "no change" as converged, start at the first update (initial estimate counts as history).
- `heuristic2_randomize_latency_on_convex_xcorr!`: draw around the current median with the `std` of trials that have a peak; do not mark as fixed.
- `heuristic3_pick_closest_xcorr_peak!`: nearest peak to the current latency within the search range; default threshold 0.0.
- New `heuristic4` (correlation must improve over earlier iterations); keep per-trial correlation history in the latency DataFrame (extra column).

### Step 7 – Classic inner decomposition features (one commit each)

In `ride_classic_algorithm.jl` / `ride_classic_methods.jl`:

- restart components from zero at each outer iteration;
- convergence-based stopping (`inner_iteration_limit`, `inner_convergence`);
- detrend + Tukey taper of each component window (`taper_fraction`);
- final pass with released windows (`release_windows_in_final`): S and R over the whole epoch, C tapered on the left and open to the end of the epoch;
- R window clipping (`r_min_onset`).

### Step 8 – Outer loop (commit)

- `iteration_limit` counts all outer iterations including the final pass (no extra decomposition afterwards), in both modes.
- Early stop when ≥ 99 % of trials are fixed/converged.

### Step 9 – Post-processing (commit)

- New function in `ride_shared_methods.jl` used by both modes: baseline correction over `baseline_range`, residue = ERP − sum of stimulus-locked components, add ERP baseline level to S, add residue to C if `residue_to_c`, fill new `RideResults` fields via `create_results`.

### Step 10 – Unfold mode consistency (commit)

- Make sure Unfold mode uses Steps 3-6, 8, 9 through the shared functions; only the decomposition (`unfold_decomposition`) differs. Fix heuristic gating (A5.4). Document that windows cannot be released in the final Unfold fit.

### Step 11 – Tests, docs, notebook (commit per area)

- Unit tests for every new feature/option in the existing test files' style; keep existing tests passing (adjust thresholds only with a reason in the commit message).
- Docs: `index.md`, `11-running_ride.md`, `12-the_config_struct.md`, plus a page "Differences to the original RIDE".
- Re-run `dev/compare_with_matlab.jl` and the notebook. Target on samp_face (classic vs MATLAB): C-latency correlation > 0.9 and ≥ 80 % of trials within ±2 samples; S/C/R waveform correlation > 0.95. Report the numbers and remaining differences in the final summary.

---

## Part D – Open decisions for the maintainer (ask before deciding)

1. Accept the default changes (`heuristic3_threshhold` 0.9 → 0.0, `iteration_limit` now including the final pass, Woody as default initial estimate)?
2. Unfold mode: add the residue to C (`residue_to_c = true`) by default, or report pure rERPs?
3. Are the validation targets in Step 11 acceptable?
