"""
    @with_kw struct RideConfig

A struct holding the configuration values of the RIDE algorithm.

# Fields
- `sfreq::Int`: The sampling frequency of the data.
- `s_range::Vector{Float64}`: The range around the S event onset of the S component. Usually determined
through manual inspection of the data.
- `r_range::Vector{Float64}`: The range around the R event onset of the R component. Usually determined
through manual inspection of the data.
- `c_range::Vector{Float64}`: The range of the C component. Usually determined
through manual inspection of the data.
- `c_estimation_range::Vector{Float64}`: The range used for the intial C 
component latency estimation. The range is relative to the stimulus onset and cannot exceed `epoch_range`.
With `initial_latency_method = :woody` it is the window that is cross-correlated and its centre is the
onset of the C component for the median trial, i.e. the `c_range` is placed around the centre of this range.
- `tukey_window::Vector{Float64}`: The range in which the C component may be found during the cross-correlation: Only latencies for which the onset of the C component (the centre of the `c_range`
window, i.e. relative to the stimulus onset) is within this range are considered. The range is relative to the stimulus onset and cannot exceed `epoch_range`.
(The name is historical, the data is no longer tapered with a Tukey window.)
- formulas = [@formula(0 ~ 1), @formula(0 ~ 1), @formula(0 ~ 1)]: Vector containing formulas for the S, R, and C component (in this order!!!).
Only used during the UnfoldRIDE algorithm.
- `epoch_range::Vector{Float64}`: The range of one epoch centered around the stimulus onset.
- `iteration_limit::Int = 4`: The maximum number of iterations of the RIDE algorithm. This 
is for the outer decomposition-latency estimation loop. The last iteration is the final pass (mean of the original data in
ClassicMode, final fit without robust solver in UnfoldMode), no latency update and decomposition follows it, so that
`iteration_limit` decompositions are made in total (before: `iteration_limit` iterations plus an extra final pass). The
algorithm ends earlier (with the final pass) if at least 99 % of the latencies are fixed.
- `heuristic1::Bool = true`: A flag to enable/disable heuristic 1. This heursitic ensures a 
monoton latency evolution.
- `heuristic2::Bool = true`: A flag to enable/disable heuristic 2. This heuristic randomizes
and fixes a latency on encountering a convex xcorrelation result.
- `heuristic2_rng = MersenneTwister(1234)`: The random number generator used for heuristic 2.
- `heuristic3::Bool = true`: A flag to enable/disable heuristic 3. This heuristic searches for
competing peaks in the xcorrelation results. The peak closest to the previous latency is chosen.
- `heuristic3_threshhold::Float64 = 0.0`: The threshold used for heuristic 3. If the peak is
below this threshold * the maximum peak, it is not considered a competing peak. With the default 0 all peaks
compete and the peak nearest to the previous latency is used, like in the original RIDE (before: 0.9).
- `heuristic4::Bool = true`: A flag to enable/disable heuristic 4. This heuristic only accepts a new latency of a
trial if its cross-correlation value is higher than in all earlier iterations (the latency stays unchanged otherwise).
- `filtering::Tuple{Bool, Bool} = (true, true)`: A flag to enable/disable low-pass filtering of the data and of the C template (and of the cross-correlation curve) at `xcorr_lowpass` Hz (4 Hz by default) before/during the cross correlation (`filtering[1]`) and at 20Hz before decomposition iteration (`filtering[2]`). 
Both are set to true by default, since these are the original RIDE defaults.
- `epochwise_prefilter::Bool = true`: ClassicMode only. Like the original RIDE, the 20 Hz filter of `filtering[2]` is
applied to every epoch (`epoch_range` around the S events) separately; samples outside the epochs keep the 20 Hz filtered
continuous data. Where epochs overlap, the filtered epochs are averaged. With `false` the continuous data is filtered
(UnfoldMode always filters the continuous data).
- `epoch_mean_removal::Bool = false`: ClassicMode only, used with `epochwise_prefilter`. Also remove the mean of every epoch, like
the original RIDE. Use it for epoched data that was joined to a continuous signal with zeros between the epochs (e.g. to reproduce
the MATLAB results): there the mean-free epochs match the zero gaps like the zero padding of the original RIDE. Keep it `false` for
continuous recordings: component windows that reach beyond the epoch (late C, R of slow trials) and overlapping epochs would see
steps between the mean-free epochs and the surrounding data.
- `initial_latency_method::Symbol = :woody`: How the initial C latencies are estimated: `:woody` (as in the original
RIDE) cross-correlates the 4 Hz low-passed, detrended and tapered `c_estimation_range` of every trial with the
average of all other trials and takes the peak closest to the zero lag; trials without a peak get a random
latency. The latencies are centred on their median. `:peak` picks the maximum absolute value in `c_estimation_range`.
- `xcorr_lowpass::Float64 = 4.0`: Cutoff (Hz) of the low-pass filter used for the cross-correlation, i.e. for the Woody-style
initial latency estimation and the pattern matching (applied if `filtering[1]` is true).
- `taper_fraction::Float64 = 0.2`: Fraction of a window at each edge that is used for linear detrending and
tapered with a Tukey window (alpha = 2 * `taper_fraction`). The windows of the S, R and C component are detrended
and tapered in the iterations of ClassicMode like in the original RIDE; in UnfoldMode the C component of the deconvolution
is detrended and tapered before it is used as template for the latency update (0 switches this off).
- `release_windows_in_final::Bool = true`: ClassicMode only. In the final pass (mean of the unfiltered data) the windows of
the components are released like in the original RIDE: S and R are estimated over the whole epoch, C from the start of its
window to the end of the epoch (tapered at the beginning), so that slow trends are absorbed by the components instead of being
cut off. With `false` the windows of `s_range`, `r_range` and `c_range` are kept. UnfoldMode cannot release the windows of
the final deconvolution (the basis functions are fixed), this option is ignored there.
- `inner_iteration_limit::Int = 100`: The maximum number of iterations of the inner decomposition of ClassicMode (the
alternating estimation of S, R and C for fixed C latencies). A component stops being updated as soon as it converged, see
`inner_convergence`; before the number of iterations was fixed to 25.
- `inner_convergence::Float64 = 0.01`: A component of the inner decomposition has converged if the decrease of its change
between two iterations is smaller than this fraction of the decrease in the first iterations (as in the original RIDE).
- `r_min_onset::Union{Nothing,Float64} = 0.2`: The earliest start of the R component window relative to the stimulus
onset (in seconds, at the median reaction time). `r_range` is shortened accordingly if the R window would start earlier,
like in the original RIDE (`rwd`). The end of the window is always limited to the end of the epoch. `nothing` only
limits the window to the epoch.
- `baseline_range::Union{Nothing,Vector{Float64}} = [0.0, 0.2]`: The range (relative to the stimulus onset) used to baseline correct the final
components like the original RIDE does (200 ms after the stimulus). All components are corrected to a zero mean in this range and
the S component gets the baseline level of the ERP. `nothing` disables the baseline correction.
- `residue_to_c::Bool = true`: Add the residue (the ERP minus the sum of the stimulus-locked components) to the C component, which
absorbs the part of the data that is not explained by S, R and C (as in the original RIDE). With `false` the residue is only
returned in `RideResults.residue`.
- `save_interim_results::Bool = false`: A flag to enable/disable saving the interim results of
each iteration of the RIDE algorithm.


# Examples
```julia-repl
cfg = RideConfig(
    sfreq = 100,
    s_range = [-0.2, 0.4],
    r_range = [0, 0.8],
    c_range = [-0.4, 0.4],
    c_estimation_range = [0.1, 0.9],
    tukey_window = [0.2, 0.6],
    formulas = [@formula(0 ~ 1), @formula(0 ~ 1), @formula(0 ~ 1 + reaction_time)] # formulas used for S, R, and C component
    epoch_range = [-0.3, 1.6],
    iteration_limit = 5,
    heuristic1 = true,
    heuristic2 = true,
    heuristic3 = true,
    filtering::Tuple{Bool,Bool} = (true, true)
    save_interim_results = true,
)
```
"""
@with_kw struct RideConfig
    sfreq::Int
    s_range::Vector{Float64}
    r_range::Vector{Float64}
    c_range::Vector{Float64}
    c_estimation_range::Vector{Float64}
    tukey_window::Vector{Float64}
    formulas = [@formula(0 ~ 1), @formula(0 ~ 1), @formula(0 ~ 1)] # formulas used for S, R, and C component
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
    @assert initial_latency_method in (:woody, :peak) "initial_latency_method must be :woody or :peak"
    @assert 0 <= taper_fraction < 0.5 "taper_fraction must be in [0, 0.5)"
    @assert xcorr_lowpass > 0 "xcorr_lowpass must be positive"
    @assert isnothing(baseline_range) || baseline_range[1] < baseline_range[2] "baseline_range must be an increasing range"
    @assert inner_iteration_limit >= 1 "inner_iteration_limit must be at least 1"
    @assert inner_convergence >= 0 "inner_convergence must not be negative"
    @assert 0 <= heuristic3_threshhold <= 1 "heuristic3_threshhold must be between 0 and 1"
end

"""
    abstract type AbstractMode

An abstract type that defines different modes of the RIDE algorithm.
"""
abstract type AbstractMode end

"""
    struct ClassicMode <: AbstractMode

A struct representing the ClassicMode of RIDE. Pass it to the RIDE algorithm to 
    run in Classic mode.
"""
struct ClassicMode <: AbstractMode end

"""
    struct UnfoldMode <: AbstractMode

A struct representing the UnfoldMode of RIDE. Pass it to the RIDE algorithm to 
    run in Unfold mode.
"""
struct UnfoldMode <: AbstractMode end

"""
    @with_kw mutable struct RideResults

A struct holding the results of a single run of the RIDE algorithm.

# Fields
- `interim_results::Vector{RideResults}`: A vector of `RideResults` structs that 
hold the interim results of each iteration of the RIDE algorithm. This field is 
only filled when the algorithm is run with the `save_interim_results` flag.
- `raw_erp::Array{Float64}`: The raw ERP.
- `s_erp::Array{Float64}`: The ERP of the S component.
- `r_erp::Array{Float64}`: The ERP of the R component.
- `c_erp::Array{Float64}`: The ERP of the C component.
- `s_erp_unpadded::Array{Float64}`: The ERP of the S component, unpadded.
- `r_erp_unpadded::Array{Float64}`: The ERP of the R component, unpadded.
- `c_erp_unpadded::Array{Float64}`: The ERP of the C component, unpadded.
- `c_latencies::Array{Int64}`: The latencies of the C component 
onset.
- `s_erp_sl::Array{Float64}`, `r_erp_sl::Array{Float64}`, `c_erp_sl::Array{Float64}`: The stimulus-locked averages of the
S, R and C component, i.e. the components placed at their single-trial latencies and averaged over the epochs (the part of
the ERP each component explains), in epoch length. Only filled in the final result.
- `erp_new::Array{Float64}`: The reconstructed ERP, the sum of the S, R and C component (`s_erp + r_erp + c_erp`). Only filled in the final result.
- `residue::Array{Float64}`: The residue, i.e. the ERP minus the sum of the stimulus-locked components. It is added to `c_erp` (and
`c_erp_sl`) if `cfg.residue_to_c` is set. Only filled in the final result.

The components of the final result are baseline corrected, see `baseline_range`; interim results are not post-processed.
"""
@with_kw mutable struct RideResults
    interim_results::Vector{RideResults} = []
    raw_erp::Array{Float64} = []
    s_erp::Array{Float64} = []
    r_erp::Array{Float64} = []
    c_erp::Array{Float64} = []
    s_erp_unpadded::Array{Float64} = []
    r_erp_unpadded::Array{Float64} = []
    c_erp_unpadded::Array{Float64} = []
    c_latencies::Array{Int64} = []
    s_erp_sl::Array{Float64} = []
    r_erp_sl::Array{Float64} = []
    c_erp_sl::Array{Float64} = []
    erp_new::Array{Float64} = []
    residue::Array{Float64} = []
end