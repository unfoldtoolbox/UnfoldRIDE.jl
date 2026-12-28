# Differences to the original RIDE

`ClassicMode` is meant to **behave** like the [original MATLAB RIDE](https://github.com/guangouyang/RIDE) (`RIDE_call`), so that the results on real data agree closely. It is not a line by line port: UnfoldRIDE works on continuous data and event tables and uses Julia packages (`Unfold.epoch`, `DSP`, `FFTW`, ...) instead of the MATLAB helper functions. Numerical identity with MATLAB is not a goal.

`UnfoldMode` uses the same algorithm as `ClassicMode` with one intended difference: the iterative decomposition into S, R and C is replaced by an [Unfold](https://github.com/unfoldtoolbox/Unfold.jl) deconvolution.

## Overview

| Feature | Original RIDE | `ClassicMode` | `UnfoldMode` |
| --- | --- | --- | --- |
| Data | epoched (samples x channels x trials) | continuous (channels x samples) + event table | same as `ClassicMode` |
| Initial C latency | Woody's method (4 Hz low-pass, detrend, taper, leave-one-out template, curves averaged over channels, peak nearest to zero lag, random latency without peak) | the same (`initial_latency_method = :woody`) | the same |
| One latency per trial for all channels | yes | yes | yes |
| Cross-correlation for the latency update | unfiltered data minus S and R; the template is a whole epoch (C at its median position, zeros elsewhere); data and template low-passed at 4 Hz, detrended over the C window, mean-removed and normalised, averaged over channels, curve low-passed and detrended, search ± half the C window | the same (`xcorr_lowpass`, `taper_fraction`, `tukey_window`) | the same |
| 20 Hz filter before the decomposition | every trial separately, trial mean removed | every trial separately (`epochwise_prefilter`); the trial mean only with `epoch_mean_removal = true` | continuous data (needed for the deconvolution) |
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
- **Epoch mean.** The original RIDE removes the mean of every 20 Hz filtered trial. On continuous data this would create steps where a component window reaches beyond its epoch and where epochs overlap, so `ClassicMode` keeps the mean by default (overlapping filtered epochs are averaged). For epoched data joined with zero gaps, like the sample data below, `epoch_mean_removal = true` reproduces the original: the mean-free epochs match the zero gaps like its zero padding.
- **Component windows.** The windows are given relative to the S/R/C events (`s_range`, `r_range`, `c_range`). The C window is positioned relative to the centre of `c_estimation_range` (see [The Config Struct](12-the_config_struct.md)). For the sample data of the original RIDE (`s [0 500]`, `c [100 900]`, `r [-300 300]` ms) use `s_range = [0, 0.5]`, `c_range = [-0.4, 0.4]`, `c_estimation_range = [0.1, 0.9]`, `r_range = [-0.3, 0.3]`.
- **Low-pass filters.** The 4 Hz filter of the cross-correlation and the 20 Hz filter of the epochs before the ClassicMode decomposition are zero-padded FFT filters with a sharp cutoff (`lowpass_filter`), like the original. Outside the epochs (and in UnfoldMode) the 20 Hz filter is a zero-phase FIR filter (`dspfilter`) of the continuous data.
- **Reported latencies.** The original RIDE updates the latencies once more after the final decomposition and reports these updated latencies. UnfoldRIDE reports the latencies the final components were estimated with.

## Not supported

The `re_samp` down-sampling, the template options and the microsaccade options of the original RIDE.

## Remaining differences

- Trials without a cross-correlation peak get random latencies. The random numbers of Julia and MATLAB differ, so these trials cannot agree.
- The cross-correlation curves are broad, so small differences can move a peak by a few samples. The remaining ones are mostly one-sample details: window edges (the original RIDE cuts one sample at each edge of a window), the original RIDE searching the peak nearest to the current latency minus one sample, and samples outside an epoch, which the original leaves out of the median while UnfoldRIDE uses the neighbouring continuous data. Because a trial is frozen as soon as its latency stops changing, such one-sample differences also change which trials are frozen.
- After the final decomposition the original RIDE removes the window of C a second time and re-estimates C on the whole epoch; `ClassicMode` estimates C a second time in the left-tapered open window.

## Changed defaults compared to earlier versions of UnfoldRIDE

The behaviour changed with the alignment to the original RIDE. To get (approximately) the earlier behaviour use `initial_latency_method = :peak`, `heuristic3_threshhold = 0.9`, `heuristic4 = false`, `taper_fraction = 0`, `inner_iteration_limit = 25`, `release_windows_in_final = false`, `r_min_onset = nothing`, `baseline_range = nothing`, `residue_to_c = false`, `epochwise_prefilter = false` (and `xcorr_lowpass = 5`).

- `initial_latency_method = :woody` (was peak picking)
- `heuristic3_threshhold = 0.0` (was 0.9)
- `iteration_limit` counts the final pass (before the final pass was an extra step)
- `xcorr_lowpass = 4` Hz (was 5 Hz)
- `epochwise_prefilter = true`: ClassicMode filters every epoch separately at 20 Hz (before: the continuous data was filtered); `epoch_mean_removal = false` keeps the mean of the epochs
- the components of the results are baseline corrected, C contains the residue (`baseline_range`, `residue_to_c`)
- all channels share one latency table (before `ClassicMode` estimated the latencies of every channel on its own and `UnfoldMode` merged the channels of the data into one channel)

## Validation on the sample data

`dev/MATLAB_RIDE_export.m` runs the original RIDE on the sample data of the original RIDE (`samp_face.mat`, 65 channels, 173 trials) and `dev/compare_with_matlab.jl` runs `ClassicMode` and `UnfoldMode` on the same data with an equivalent configuration.

Run `dev/MATLAB_RIDE_export.m` once (needs MATLAB) and then `julia dev/compare_with_matlab.jl`. Results of the last run (configuration: `s_range = [0, 0.5]`, `r_range = [-0.3, 0.3]`, `c_range = [-0.4, 0.4]`, `c_estimation_range = tukey_window = [0.1, 0.9]`, `epoch_range = [-0.1, 0.998]`, `epoch_mean_removal = true` (the epochs are joined with zero gaps), defaults otherwise; the MATLAB random number generator was seeded, but random latencies cannot be reproduced across languages):

| | C latency: correlation with MATLAB | C latency: trials within ±2 samples | S waveform (mean r over channels) | C waveform | R waveform |
| --- | --- | --- | --- | --- | --- |
| `ClassicMode`, 65 channels | 0.99 | 83 % | 1.00 | 0.99 | 1.00 |
| `ClassicMode`, channel 44 only | 1.00 | 92 % | 0.99 | 1.00 | 1.00 |
| `UnfoldMode`, 65 channels | 0.83 | 28 % | 0.87 | 0.89 | 0.79 |

(The latencies are compared relative to their median, in samples of 2 ms, with the latencies MATLAB used for its final decomposition. The ERP of UnfoldRIDE is identical to the ERP of MATLAB.) The initial Woody estimate of the C latencies agrees with the MATLAB estimate in about 90 % of the trials within ±2 samples (correlation 0.999). The lowest C waveform correlation of a single channel in `ClassicMode` with 65 channels is 0.80.

Two details were essential for this agreement: the full-epoch template of the cross-correlation and the 20 Hz filter of every epoch separately (`epochwise_prefilter`, with `epoch_mean_removal` on this data). With a template of only the C window, `ClassicMode` matched only 13 % of the MATLAB latencies within ±2 samples. With the default `epoch_mean_removal = false`, the epochs keep their mean and meet the zero gaps with a step, and `ClassicMode` matches 75 % (65 channels, r 0.97) and 79 % (channel 44) of the MATLAB latencies within ±2 samples.

In `UnfoldMode` the C component of the deconvolution is neither detrended nor tapered and usually does not go to zero at the edges of its window. For the latency update it is therefore detrended and tapered like the C component of `ClassicMode` (`taper_fraction`, see `c_template_from_unfold`); without this the latency correlation with MATLAB was about 0.79 (15 % within ±2 samples). `UnfoldMode` gives a different, deconvolution based decomposition (the S, R and C windows of the deconvolution are fixed, nothing is detrended or tapered), so its components are not expected to be identical to RIDE's.
