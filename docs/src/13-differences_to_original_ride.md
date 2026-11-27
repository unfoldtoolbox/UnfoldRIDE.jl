# Differences to the original RIDE

`ClassicMode` is meant to **behave** like the [original MATLAB RIDE](https://github.com/guangouyang/RIDE) (`RIDE_call`), so that the results on real data agree closely. It is not a line by line port: UnfoldRIDE works on continuous data and event tables and uses Julia packages (`Unfold.epoch`, `DSP`, `FFTW`, ...) instead of the MATLAB helper functions. Numerical identity with MATLAB is not a goal.

`UnfoldMode` uses the same algorithm as `ClassicMode` with one intended difference: the iterative decomposition into S, R and C is replaced by an [Unfold](https://github.com/unfoldtoolbox/Unfold.jl) deconvolution.

## Overview

| Feature | Original RIDE | `ClassicMode` | `UnfoldMode` |
|---|---|---|---|
| Data | epoched (samples x channels x trials) | continuous (channels x samples) + event table | same as `ClassicMode` |
| Initial C latency | Woody's method (4 Hz low-pass, detrend, taper, leave-one-out template, curves averaged over channels, peak nearest to zero lag, random latency without peak) | the same (`initial_latency_method = :woody`) | the same |
| One latency per trial for all channels | yes | yes | yes |
| Cross-correlation for the latency update | unfiltered data minus S and R, data and C template low-passed at 4 Hz, detrended over the C window, mean-removed and normalised, averaged over channels, curve low-passed and detrended, search ± half the C window | the same (`xcorr_lowpass`, `taper_fraction`, `tukey_window`) | the same |
| Peak selection | nearest peak to the current latency, whatever its height | heuristic 3 with `heuristic3_threshhold = 0` | the same |
| No peak | random latency (std of the other trials), not fixed | heuristic 2 | the same |
| Latency stops changing / reverses | latency frozen from the second update | heuristic 1 | the same |
| Update only if the correlation improved | yes | heuristic 4 | the same |
| Latencies centred on the median | yes | yes | yes |
| Inner decomposition | starts from zero, up to 100 iterations, stops per component on convergence, window detrended and tapered | the same (`inner_iteration_limit`, `inner_convergence`, `taper_fraction`) | replaced by the Unfold deconvolution |
| Final pass | mean of the unfiltered data, windows released | the same (`release_windows_in_final`) | deconvolution of the unfiltered data without robust solver; windows cannot be released |
| Outer iterations | 4, the last one is the final pass; stop early when ≥ 99 % of the latencies are frozen | `iteration_limit` including the final pass, early stop | the same |
| R window | starts ≥ 200 ms after the stimulus, ends at the epoch end | `r_min_onset` | the same |
| Output | baseline over 200 ms, residue added to C, S gets the ERP baseline level, reconstructed ERP, stimulus-locked components | the same (`baseline_range`, `residue_to_c`; `erp_new`, `residue`, `s_erp_sl`, ...) | the same |

## Choices of UnfoldRIDE
- **Continuous data.** The data is epoched on the fly. Components are placed into the continuous data at the latency of the trial, so overlapping trials are handled like in the data itself. The windows of the components may reach beyond an epoch (e.g. a C window that is shifted late); the original RIDE zero-pads there.
- **Component windows.** The windows are given relative to the S/R/C events (`s_range`, `r_range`, `c_range`). The C window is positioned relative to the centre of `c_estimation_range` (see [The Config Struct](12-the_config_struct.md)). For the sample data of the original RIDE (`s [0 500]`, `c [100 900]`, `r [-300 300]` ms) use `s_range = [0, 0.5]`, `c_range = [-0.4, 0.4]`, `c_estimation_range = [0.1, 0.9]`, `r_range = [-0.3, 0.3]`.
- **Low-pass filters.** The 4 Hz filter of the cross-correlation is a zero-padded FFT filter with a sharp cutoff (`lowpass_filter`), like the original; the 20 Hz filter before the decomposition is a zero-phase FIR filter (`dspfilter`) of the continuous data.
- **Reported latencies.** The original RIDE updates the latencies once more after the final decomposition and reports these updated latencies. UnfoldRIDE reports the latencies the final components were estimated with.

## Not supported
The `re_samp` down-sampling, the template options and the microsaccade options of the original RIDE.

## Remaining differences
- Trials without a cross-correlation peak get random latencies. The random numbers of Julia and MATLAB differ, so these trials cannot agree.
- The cross-correlation curves are broad and have several similar peaks. Tiny differences (filters, window edges - the original RIDE cuts one sample at each edge of a window -, the continuous 20 Hz filter) can move a peak by several samples or select another peak. The latencies of single trials therefore agree only roughly (see below), while the group level results (components) agree well.
- After the final decomposition the original RIDE removes the window of C a second time and re-estimates C on the whole epoch; `ClassicMode` estimates C a second time in the left-tapered open window.
- The 20 Hz filter of the decomposition is applied to the continuous data, not to every epoch separately.

## Changed defaults compared to earlier versions of UnfoldRIDE
The behaviour changed with the alignment to the original RIDE. To get (approximately) the earlier behaviour use `initial_latency_method = :peak`, `heuristic3_threshhold = 0.9`, `heuristic4 = false`, `taper_fraction = 0`, `inner_iteration_limit = 25`, `release_windows_in_final = false`, `r_min_onset = nothing`, `baseline_range = nothing`, `residue_to_c = false` (and `xcorr_lowpass = 5`).

- `initial_latency_method = :woody` (was peak picking)
- `heuristic3_threshhold = 0.0` (was 0.9)
- `iteration_limit` counts the final pass (before the final pass was an extra step)
- `xcorr_lowpass = 4` Hz (was 5 Hz)
- the components of the results are baseline corrected, C contains the residue (`baseline_range`, `residue_to_c`)
- all channels share one latency table (before `ClassicMode` estimated the latencies of every channel on its own and `UnfoldMode` merged the channels of the data into one channel)

## Validation on the sample data
`dev/MATLAB_RIDE_export.m` runs the original RIDE on the sample data of the original RIDE (`samp_face.mat`, 65 channels, 173 trials) and `dev/compare_with_matlab.jl` runs `ClassicMode` and `UnfoldMode` on the same data with an equivalent configuration.

Run `dev/MATLAB_RIDE_export.m` once (needs MATLAB) and then `julia dev/compare_with_matlab.jl`. Results of the last run (configuration: `s_range = [0, 0.5]`, `r_range = [-0.3, 0.3]`, `c_range = [-0.4, 0.4]`, `c_estimation_range = tukey_window = [0.1, 0.9]`, `epoch_range = [-0.1, 0.998]`, defaults otherwise; the MATLAB random number generator was seeded, but random latencies cannot be reproduced across languages):

| | C latency: correlation with MATLAB | C latency: trials within ±2 samples | S waveform (mean r over channels) | C waveform | R waveform |
|---|---|---|---|---|---|
| `ClassicMode`, 65 channels | 0.88 | 13 % | 0.98 | 0.97 | 0.99 |
| `ClassicMode`, channel 44 only | 0.91 | 16 % | 0.95 | 0.99 | 1.00 |
| `UnfoldMode`, 65 channels | 0.80 | 11 % | 0.86 | 0.85 | 0.79 |

(The latencies are compared relative to their median, in samples of 2 ms. The ERP of UnfoldRIDE is identical to the ERP of MATLAB.) The initial Woody estimate of the C latencies agrees with the MATLAB estimate for channel 44 in 92 % of the trials within ±2 samples (correlation 0.999). The single-trial latencies diverge afterwards as described above, the components agree well for `ClassicMode`. `UnfoldMode` gives a different, deconvolution based decomposition (the S, R and C windows of the deconvolution are fixed, nothing is detrended or tapered), so its components are not expected to be identical to RIDE's.
