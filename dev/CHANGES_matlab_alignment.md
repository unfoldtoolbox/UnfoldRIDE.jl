# Aligning UnfoldRIDE with the original MATLAB RIDE: summary of changes

Branch `claude-feature-implementation` (commits `5c79eb9`..`18466bc`, not pushed).
Plan: [PLAN_align_with_matlab_RIDE.md](PLAN_align_with_matlab_RIDE.md). User-facing documentation:
`docs/src/12-the_config_struct.md` and `docs/src/13-differences_to_original_ride.md`.

## Goal

Get ClassicMode to reproduce the latencies and components of the original MATLAB RIDE (`RIDE_call.m`) on the
`samp_face` data set, and make every intentional difference explicit and switchable.

## Validation set-up

- `dev/MATLAB_RIDE_export.m` runs MATLAB RIDE on `samp_face` and stores the results in
  `dev/data/matlab_results_{all,ch44}.h5`.
- `dev/compare_with_matlab.jl` runs UnfoldRIDE with the equivalent configuration and compares latencies and
  components.

## Results

| Mode | Data | Latency r with MATLAB | Latencies within ±2 samples |
| --- | --- | --- | --- |
| ClassicMode | 65 channels | 0.99 | 83 % |
| ClassicMode | channel 44 | 1.00 | 92 % |
| UnfoldMode | 65 channels | 0.83 | 28 % |

ClassicMode waveforms now correlate
0.997 (S), 0.992 (C) and 0.995 (R) with MATLAB's.

The figures come from `dev/plot_compare_with_matlab.jl` (65 channels, each mode with its own seeded RNG).

![Single-trial C latencies of UnfoldRIDE against MATLAB RIDE](figures/matlab_comparison/latencies.png)

*C latencies.* ClassicMode lies on the identity line. A few trials differ because MATLAB and Julia draw
different random latencies (heuristic 2). UnfoldMode follows the trend but scatters widely.

![S, C and R waveforms at channel 44](figures/matlab_comparison/waveforms_ch44.png)

*Waveforms at channel 44.* ClassicMode covers MATLAB's curves. UnfoldMode puts more amplitude into R and less
into C. Its components are only defined within their windows and are held constant outside them, so the
flat stretches are padding, not signal.

![Per-channel waveform correlation with MATLAB](figures/matlab_comparison/channel_correlations.png)

*Per channel.* ClassicMode correlates at about 0.99 or higher on every channel except one C channel (0.80).
UnfoldMode spreads from 0.35 to 0.99, and R spreads the most.

The comparison uses `epoch_mean_removal = true`, because `samp_face` is epoched data joined with zero gaps.

## Bug fixes

- `prepare_epoch_info` no longer loops forever when epochs have to be dropped.
- `filter_before` filters every channel separately, which fixes multichannel UnfoldMode.
- The real-data notebook works from a local checkout and uses the MATLAB-equivalent configuration.
- The docs now state that `filtering[1]` is a 5 Hz filter, as implemented.
- Code review (2026-11-30):
  - The per-epoch prefilter no longer creates offset steps at epoch boundaries, and overlapping epochs are averaged rather than overwritten.
  - `compare_with_matlab.jl` gives each run its own RNG, so its numbers no longer depend on run order.
  - A simulation test now covers the default 4 Hz path.

## Implemented features and why

Each change copies what MATLAB RIDE does. The first column gives the config field that switches it, where
there is one.

| Change | Config | Reason |
| --- | --- | --- |
| One shared C latency table for all channels | – | MATLAB estimates one latency per trial across channels. |
| Woody-style initial C latencies, estimated on unfiltered data | `initial_latency_method = :woody` | MATLAB starts with `woody.m`. Starting from the peak of each trial gave different fixed points. |
| Residue for pattern matching taken from unfiltered data | `residue_to_c = true` | MATLAB matches against the raw residue. |
| Cross-correlation like MATLAB: normalized `xcov`, frequency-domain low-pass, detrended C window, filtered central curve | `xcorr_lowpass = 4.0` | The old time-domain correlation picked different peaks. |
| C template is the full epoch with C at its nominal position | – | MATLAB correlates equal-length signals. A template of only the C window shifted the latencies. |
| C latencies stay centred on the nominal position | – | Matches `RIDE_iter.m`. Stops slow drift over iterations. |
| Heuristics 1–4 as in MATLAB: "no change" counts as converged; heuristic 2 randomizes around other trials and does not fix the latency; all peaks compete by default; a latency is accepted only if its correlation improves | `heuristic3_threshhold = 0.0`, `heuristic4 = true` | The previous heuristics fixed latencies too early or kept worse ones. |
| R window bounded like MATLAB | `r_min_onset = 0.2` | Prevents R from absorbing S. |
| Classic decomposition restarts from zero components in every outer iteration and stops when components converge | `inner_iteration_limit`, `inner_convergence` | Matches `RIDE_iter.m`. Results no longer depend on the previous iteration's components. |
| Every component window is detrended and tapered inside each estimation step | `taper_fraction = 0.2` | MATLAB detrends each trial using the window edges and tapers it. This is the main reason the fixed points agree. |
| Each epoch is filtered separately (20 Hz FFT low-pass) before the decomposition; overlapping epochs are averaged | `epochwise_prefilter = true` | MATLAB filters epochs, not the continuous signal. The continuous FIR filter moved the latencies. |
| Optional removal of each epoch's mean | `epoch_mean_removal = false` | MATLAB removes it. On continuous data it creates steps where windows reach beyond the epoch or epochs overlap, so it is off by default. It is needed for epoched data joined with zero gaps, such as `samp_face`, where it reproduces MATLAB's zero padding (83 % instead of 75 % within ±2 samples). |
| Final pass with released windows; final components post-processed (baseline) | `release_windows_in_final = true`, `baseline_range = [0.0, 0.2]` | Matches MATLAB's last step and output. |
| `iteration_limit` counts the final pass; the loop stops early once all latencies are fixed | – | Matches the MATLAB iteration count. |
| ClassicMode and UnfoldMode share the latency update | – | Removes duplicated code, so both modes use the same heuristics. |
| UnfoldMode detrends and tapers the C template before the latency update | `taper_fraction` | The deconvolved C has non-zero edges, which biased the cross-correlation. Latency r with MATLAB rose from 0.79 to 0.83, and agreement within ±2 samples from 12–18 % to 28 %. |

Changed defaults: Woody initial latencies, `heuristic3_threshhold` 0.9 → 0.0, `iteration_limit` includes the final
pass, `residue_to_c = true`.

## Known remaining difference: UnfoldMode latencies

UnfoldMode's latencies stay further from MATLAB's, as scratch experiments showed (not in the code base):

- The deconvolution is correct. ClassicMode using means and no detrending converges to the Unfold solution
  (r 0.999).
- Early stopping is not the cause. ClassicMode without it agrees with MATLAB just as well.
- The cause is RIDE's per-trial detrending (edge-based) and tapering inside every estimation step, which
  changes the fixed point. No least-squares fit reproduces it. Per-trial trend regressors and a tapered
  basis reach at most about 33 % within ±2 samples.

Still open: document this as an intended difference, or add a hybrid mode in which ClassicMode estimates the
latencies and Unfold does the final deconvolution.
