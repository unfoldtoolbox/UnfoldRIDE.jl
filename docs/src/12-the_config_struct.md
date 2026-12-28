# The Config Struct

When using UnfoldRIDE you will have to supply the function with a `RideConfig` struct. Additionally, the result of UnfoldRIDE will be given to you in a `RideResult` struct.

While the Docstrings is already extensive, we will take the time here to explain every option in detail.

```julia
RideConfig(
    sfreq::Int
    s_range::Vector{Float64}
    r_range::Vector{Float64}
    c_range::Vector{Float64}
    c_estimation_range::Vector{Float64}
    tukey_window::Vector{Float64}
    formulas = [@formula(0 ~ 1), @formula(0 ~ 1), @formula(0 ~ 1)]
    epoch_range::Vector{Float64}
    iteration_limit::Int = 4
    heuristic1::Bool = true
    heuristic2::Bool = true
    heuristic2_rng = MersenneTwister(1234)
    heuristic3::Bool = true
    heuristic3_threshhold::Float64 = 0.0
    heuristic4::Bool = true
    filtering::Tuple{Bool,Bool} = (true, true)
    epochwise_prefilter::Bool = true
    epoch_mean_removal::Bool = false
    initial_latency_method::Symbol = :woody
    xcorr_lowpass::Float64 = 4.0
    taper_fraction::Float64 = 0.2
    release_windows_in_final::Bool = true
    inner_iteration_limit::Int = 100
    inner_convergence::Float64 = 0.01
    r_min_onset::Union{Nothing,Float64} = 0.2
    baseline_range::Union{Nothing,Vector{Float64}} = [0.0, 0.2]
    residue_to_c::Bool = true
    save_interim_results::Bool = false
)
```

The defaults are chosen such that ClassicMode behaves like the [original RIDE](https://github.com/guangouyang/RIDE) (see [Differences to the original RIDE](13-differences_to_original_ride.md)). Most of the options exist to switch back to the earlier behaviour of UnfoldRIDE or to compare both.

## `sfreq`

The sample frequency of your data. Should be an Integer.

## Component and epoch ranges

`s_range`, `c_range`, and `r_range` indicate the different time-windows around each component, the same way you would choose a time-window to cut your data into epochs.

All component ranges are relative to their respective latency (or estimated latency) in the event structure. The `c_range` is relative to the onset of the C component (the C "event"), e.g. `[-0.4, 0.4]` is a window of 800 ms around the estimated C position.

Opposed to that `epoch_range` indicated the entire epoch relative to the S component. This range should encompass all activity from all components.

The R window is limited like in the original RIDE: at the median reaction time it does not start earlier than `r_min_onset` (0.2 s, `nothing` disables this) after the stimulus and it does not end after the end of the epoch.

## `c_estimation_range`

The time window (relative to the S component) in which the C component is looked for initially. With `initial_latency_method = :woody` (the default, see below) the window of every trial is cross-correlated with the other trials, and the **centre of the window is the C onset of the median trial**: the `c_range` is placed around the centre of the `c_estimation_range`. For the sample data of the original RIDE (C in `[100, 900]` ms) this means `c_estimation_range = [0.1, 0.9]` and `c_range = [-0.4, 0.4]`.

## `tukey_window`

The range (relative to the S component) in which the onset of the C component may be found during the cross-correlation. Latencies outside of this range are not considered when the peak of the cross-correlation is searched. (The name is historical: earlier versions applied a Tukey window to the data, now the search range is limited like in the original RIDE.)

## `formulas`

A Vector containing formulas for the S, R, and C component. These will be used for the Unfold regression model. The formulas will be ignored in the ClassicRIDE algorithm.

## `iteration_limit`

The maximum number of iterations of the outer loop (decomposition followed by a latency update). **The last iteration is the final pass**: ClassicMode takes the mean of the unfiltered data with released windows, UnfoldMode fits the model on the unfiltered data without the robust solver. No additional decomposition follows, i.e. with the default of 4 there are four decompositions (and three latency updates). The outer loop ends earlier (with the final pass) if at least 99 % of the latencies are fixed.

## Initial latency estimation

### `initial_latency_method`

- `:woody` (default): Woody's method as in the original RIDE. The `c_estimation_range` of every trial is low-passed (`xcorr_lowpass`), linearly detrended and tapered and cross-correlated with the average of all other trials. The curves are averaged over channels, the peak nearest to the zero lag is the latency of the trial. Trials without a peak get a random latency (see heuristic 2). The latencies are centred on their median.
- `:peak`: The latency of a trial is the maximum of the absolute (channel averaged) data in the `c_estimation_range`. This was the only method of earlier versions.

In both modes all channels share one latency per trial: the cross-correlations are averaged over channels before the peak is picked.

## Cross-correlation

The latency of the C component is updated in every iteration by cross-correlating the C component with the data minus the S and R component (the unfiltered data, as the original RIDE). Like in the original RIDE the template is a whole epoch: the C component at its expected position and zeros elsewhere. The data and the template are low-passed as whole epochs (`filtering[1]`, `xcorr_lowpass`), every epoch is linearly detrended over the window C is expected in, and the cross-correlation of the two equal-length signals (mean removed over the epoch, normalised) is averaged over channels, low-passed and detrended. Because the curve is detrended, its values are not bounded by 1. The cross-correlation curves are broad, and how the template is built moves their peaks by several samples, so this detail matters for the single-trial latencies. The maximum is searched within `tukey_window`.

### `xcorr_lowpass`

The cutoff of the low-pass filter in Hz, 4 Hz as in the original RIDE. This is a quite low cutoff intended for broad ERP components; if you have narrow components (for example simulated components of ~100 ms) a higher cutoff may be necessary.

### `taper_fraction`

The fraction of a window (at each edge) that is used to estimate the linear trend and that is tapered (Tukey window with `alpha = 2 * taper_fraction`). It is used for the cross-correlation, for the windows of the components in the ClassicMode decomposition and, in UnfoldMode, for the C component of the deconvolution before it is used as template for the latency update (the returned C component is not changed). 0.2 is the default of the original RIDE; 0 switches the detrending and tapering of the component windows off.

## The four heuristics

The RIDE algorithm implements heuristics to improve the stability and reliability of C component latency estimation. All of them are applied for every trial after every cross-correlation, in the order 3, 2, 1, 4.

### Heuristic 1: Monotonic Latency Changes

- **Parameter**: `heuristic1::Bool = true`
- **Purpose**: Ensures that C component latencies converge, preventing oscillatory behavior.
- **How it works**: If a latency change reverses direction compared to the previous change or if the latency does not change anymore, the change is reverted and the latency is marked as fixed (it is not updated from the cross-correlation again; like in the original RIDE it still shifts with the common centring of all latencies). The initial latency estimate counts as the first previous latency, so the heuristic is applied from the second update on.
- **When to adjust**: Disable if you observe overly conservative latency tracking that prevents convergence.

### Heuristic 2: Convex Cross-Correlation Fix

- **Parameter**: `heuristic2::Bool = true`
- **Parameter**: `heuristic2_rng = MersenneTwister(1234)`
- **Purpose**: Detects and handles convex cross-correlation results that indicate poor peak detection.
- **How it works**: When no peaks are found in the cross-correlation (indicating a convex shape), the latency is drawn from a Gaussian distribution around the median of the latencies of the other trials, with their standard deviation. The latency is not fixed.
- **When to adjust**: Disable only if you're confident your data always has clear peaks and want to avoid randomization.

### Heuristic 3: Competing Peaks Selection

- **Parameter**: `heuristic3::Bool = true`
- **Parameter**: `heuristic3_threshhold::Float64 = 0.0`
- **Purpose**: Handles cases where the maximum of the cross-correlation is not the best estimate.
- **How it works**: The peak nearest to the previous latency is chosen. Only peaks above `threshold × maximum_peak` compete; with the default of 0 all peaks compete, as in the original RIDE (earlier versions of UnfoldRIDE used 0.9).
- **When to adjust**: Increase the threshold (closer to 1.0) to be more selective about competing peaks.

### Heuristic 4: Improved Correlation

- **Parameter**: `heuristic4::Bool = true`
- **Purpose**: Prevents a latency from moving to a worse match.
- **How it works**: A new latency is only accepted if the value of the cross-correlation at this latency is higher than in all earlier iterations. Otherwise the previous latency is kept (the trial is not fixed).

## Filtering

During the algorithm two filters are applied to the data. By default, both filters are enabled (because they are present in the original Matlab implementation), but both can be disabled.

### `filtering[1]`: Low-Pass Filter for the Cross-Correlation

- **When applied**: Only during the cross-correlation step (and the initial Woody estimation): to the epochs, to the C template and to the cross-correlation curve. The cutoff is `xcorr_lowpass` (4 Hz by default).
- **Purpose**: Deals with the intrinsic oscillatory nature of EEG noise (especially alpha waves)
- **When to disable**: If you suspect the filter is affecting your specific frequency bands of interest

### `filtering[2]`: 20Hz Low-Pass Filter

- **When applied**: During the (outer) iteration process of the decomposition
- **Purpose**: Attenuates high frequency noise during latency estimation
- **Important note**: The final component estimation uses the original (i.e., unfiltered) data
- **When to disable**: If you're working with high-frequency EEG components that you want to preserve

### `epochwise_prefilter`

- **Parameter**: `epochwise_prefilter::Bool = true` (ClassicMode only)
- **How it works**: Like in the original RIDE, the 20 Hz filter of `filtering[2]` is applied to every epoch (`epoch_range` around the S events) separately. Samples outside the epochs keep the 20 Hz filtered continuous data; where epochs overlap, the filtered epochs are averaged. With `false` the continuous data is filtered (the behaviour of earlier versions, and always the case in UnfoldMode, whose deconvolution needs the continuous data).
- **When to adjust**: Set it to `false` if your epochs overlap a lot.

### `epoch_mean_removal`

- **Parameter**: `epoch_mean_removal::Bool = false` (ClassicMode only, used with `epochwise_prefilter`)
- **How it works**: The original RIDE also removes the mean of every filtered epoch. It only sees the epochs: a component window that is shifted beyond the end of the epoch meets zero padding. UnfoldRIDE works on continuous data, where windows of late C components and of the R component of slow trials reach into the data around the epoch, and overlapping epochs share samples. Removing the mean per epoch would then create steps at the epoch boundaries, so it is off by default.
- **When to adjust**: Set it to `true` for epoched data that was joined to a continuous signal with zeros between the epochs, e.g. the sample data of the original RIDE: the mean-free epochs then match the zero gaps like the zero padding of the original RIDE. On the sample data this is needed to reproduce the MATLAB latencies (83 % instead of 75 % within ±2 samples, see [Differences to the original RIDE](13-differences_to_original_ride.md)).

## ClassicMode decomposition

These options only affect `ClassicMode`, the iterative decomposition that is replaced by the deconvolution in `UnfoldMode`.

- `inner_iteration_limit = 100` and `inner_convergence = 0.01`: The inner decomposition (alternating estimation of S, R and C for fixed latencies) starts from zero components in every outer iteration and stops updating a component as soon as it converged, at most after `inner_iteration_limit` iterations.
- Every window of a component is linearly detrended and tapered (`taper_fraction`).
- `release_windows_in_final = true`: In the final pass the windows are released, S and R are estimated over the whole epoch and C from the start of its window to the end of the epoch, so that slow trends are absorbed by the components. The unpadded results are longer then. `false` keeps the windows of `s_range`, `r_range` and `c_range`. `UnfoldMode` cannot release the windows (the basis functions of the deconvolution are fixed) and ignores this option.

## Post-processing

- `baseline_range = [0.0, 0.2]`: The final components are baseline corrected with this range (relative to the stimulus), S gets the baseline level of the ERP. `nothing` disables the baseline correction.
- `residue_to_c = true`: The residue (the ERP minus the sum of the stimulus-locked components) is added to C. With `false` it is only returned in `results.residue`. The same applies to UnfoldMode, i.e. the C component of UnfoldMode contains the residue by default; use `residue_to_c = false` to get the plain rERPs.

## `save_interim_results`

Saves the results of the iterations before the final pass in `results.interim_results`. They are not post-processed (no baseline correction, no residue).

## Results Struct

The `ride_algorithm` function returns a `RideResults` struct containing the following fields:

### ERP Components

- `raw_erp::Array{Float64}`: The raw ERP computed from the epoched (unfiltered) data
- `s_erp::Array{Float64}`: The ERP of the S component, padded to match epoch length
- `r_erp::Array{Float64}`: The ERP of the R component, padded to match epoch length (at the median reaction time)
- `c_erp::Array{Float64}`: The ERP of the C component, padded to match epoch length (at the median C latency)

The components of the final result are baseline corrected (`baseline_range`), S has the baseline level of the ERP and C contains
the residue (`residue_to_c`), like in the original RIDE. Set `baseline_range = nothing` and `residue_to_c = false` to get the
uncorrected components.

### Reconstruction and stimulus-locked components

- `erp_new::Array{Float64}`: The reconstructed ERP, `s_erp + r_erp + c_erp`
- `residue::Array{Float64}`: The ERP minus the sum of the stimulus-locked components, i.e. the part of the ERP that is not explained by S, R and C
- `s_erp_sl`, `r_erp_sl`, `c_erp_sl`: The stimulus-locked averages of the components, i.e. every component placed at its single-trial latency and averaged over trials (the part of the ERP each component explains)

### Unpadded ERP Components

These fields contain the ERPs without padding, preserving their original length:

- `s_erp_unpadded::Array{Float64}`: The ERP of the S component without padding
- `r_erp_unpadded::Array{Float64}`: The ERP of the R component without padding
- `c_erp_unpadded::Array{Float64}`: The ERP of the C component without padding

These are the estimated components before the baseline correction and the residue. In ClassicMode with `release_windows_in_final = true`
they are as long as the (released) window the component was estimated in, not as long as `s_range`, `r_range` or `c_range`.

### Latency Information

- `c_latencies::Array{Int64}`: The latencies of the C component onset (in samples from stimulus onset); the same for all channels

### Interim Results

- `interim_results::Vector{RideResults}`: A vector of `RideResults` structs containing the results from each iteration. This field is only populated when the algorithm is run with the `save_interim_results = true` flag.

### Usage Example

```julia
results = ride_algorithm(UnfoldMode, data, evts, cfg)

# Access ERP components
s_component = results.s_erp
c_component = results.c_erp

# Access C component latencies
c_latencies = results.c_latencies

# Access interim results (if save_interim_results was enabled)
if !isempty(results.interim_results)
    first_iteration = results.interim_results[1]
end
```
