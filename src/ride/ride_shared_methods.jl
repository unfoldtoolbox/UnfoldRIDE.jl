"""
    findxcorrpeak(d::Matrix, kernel::Vector; window = false)

Calculate the cross correlation between the data and the kernel for each epoch and find the peak.

# Arguments
- `data::Matrix{Float64}`: Input data in shape (samples, epochs)
- `kernel::Vector{Float64}`: Kernel to cross correlate with the data.

# Keyword arguments
- `window::Bool = false`: Apply a Hanning window to the kernel before cross-correlation,
    favoring central values of the kernel.

# Returns
- `xc::Vector{Vector{Float64}}` : Cross correlation result per epoch.
- `maxima::Vector{Int}` : Maxima of the cross correlation per epoch.
- `onset::Int` : Onset of the kernel.
"""
function findxcorrpeak(
    data::Union{Matrix{Float64},Vector{Float64}},
    kernel::Vector{Float64};
    window::Bool = false,
)
    # Apply optional Hanning window to favor central values of kernel
    weightedkernel = window ? kernel .* hanning(length(kernel)) : kernel
    xc::Vector{Vector{Float64}} =
        xcorr.(eachcol(data), Ref(weightedkernel); padmode = :none)
    onset::Int = length(kernel)
    maxima::Vector{Int} = [findmax(x)[2] for x in xc] .- onset
    return xc, maxima, onset
end

"""
    findxcorrpeak(data::Array{Float64,3}, kernel::Matrix{Float64}; window = false, normalized = false, lags = nothing, curve_filter = identity, filter_lags = nothing)

Multichannel version of `findxcorrpeak`: The cross correlation is calculated for every
channel and epoch and then averaged over the channels, so that one latency per epoch is
found for all channels.

# Arguments
- `data::Array{Float64,3}`: Input data in shape (channels, samples, epochs)
- `kernel::Matrix{Float64}`: Kernel (e.g. C component) in shape (channels, samples).

# Keyword arguments
- `window::Bool = false`: Apply a Hanning window to the kernel before cross-correlation,
    favoring central values of the kernel.
- `normalized::Bool = false`: Remove the mean of the epoch and the kernel and normalise the
    cross correlation by the norms of both (a correlation coefficient of one means a perfect match).
- `lags = nothing`: Range of latencies (kernel onsets in samples, 0 is the epoch start) the peak is searched in.
    All possible latencies if `nothing`.
- `curve_filter = identity`: Function applied to the channel-averaged cross correlation curve of every epoch
    (e.g. a low-pass filter) before the latency range is selected.
- `filter_lags = nothing`: Range of latencies of the cross correlation curve `curve_filter` is applied to (the part of the
    curve that is filtered and then searched, e.g. the central part of the curve like the original RIDE does). The whole
    curve if `nothing`. `lags` is limited to this range.

# Returns
- `xc::Vector{Vector{Float64}}` : Channel-averaged cross correlation result per epoch, only the part within `lags`.
- `maxima::Vector{Int}` : Latency of the maximum of the cross correlation per epoch.
- `onset::Int` : Onset of the kernel: Index `i` of `xc` is the latency `i - onset`.
"""
function findxcorrpeak(
    data::Array{Float64,3},
    kernel::Matrix{Float64};
    window::Bool = false,
    normalized::Bool = false,
    lags::Union{Nothing,UnitRange{Int}} = nothing,
    curve_filter = identity,
    filter_lags::Union{Nothing,UnitRange{Int}} = nothing,
)
    n_channels, n_samples, n_epochs = size(data)
    @assert n_channels == size(kernel, 1) "data and kernel must have the same number of channels"
    kernel_length = size(kernel, 2)
    weightedkernel = window ? kernel .* hanning(kernel_length)' : kernel
    if normalized
        weightedkernel = weightedkernel .- mean(weightedkernel, dims = 2)
    end
    kernel_norms = vec(sqrt.(sum(abs2, weightedkernel, dims = 2)))

    # all possible latencies are -(kernel_length-1):(n_samples-1); xc index = latency + kernel_length
    filter_first =
        isnothing(filter_lags) ? -(kernel_length - 1) :
        max(first(filter_lags), -(kernel_length - 1))
    filter_last =
        isnothing(filter_lags) ? n_samples - 1 : min(last(filter_lags), n_samples - 1)
    first_lag = isnothing(lags) ? filter_first : max(first(lags), filter_first)
    last_lag = isnothing(lags) ? filter_last : min(last(lags), filter_last)
    @assert first_lag <= last_lag "The latency range does not overlap with the epoch"
    filtered_part = (filter_first+kernel_length):(filter_last+kernel_length)
    selected = (first_lag-filter_first+1):(last_lag-filter_first+1)

    xc = Vector{Vector{Float64}}(undef, n_epochs)
    for e = 1:n_epochs
        full = zeros(n_samples + kernel_length - 1)
        for c = 1:n_channels
            x = data[c, :, e]
            if normalized
                x = x .- mean(x)
                full .+=
                    xcorr(x, weightedkernel[c, :]; padmode = :none) ./
                    max(sqrt(sum(abs2, x)) * kernel_norms[c], eps())
            else
                full .+= xcorr(x, weightedkernel[c, :]; padmode = :none)
            end
        end
        xc[e] = curve_filter(full[filtered_part] ./ n_channels)[selected]
    end
    onset::Int = 1 - first_lag
    maxima::Vector{Int} = [findmax(x)[2] for x in xc] .- onset
    return xc, maxima, onset
end

"""
    initial_peak_estimation(data_continous::Array{Float64}, evts::DataFrame, cfg::RideConfig)

Estimate the initial C latencies of every epoch in the given `cfg.c_estimation_range`, using the method
given by `cfg.initial_latency_method`:

- `:woody` (default, as in the original RIDE): see [`woody_latency_estimation`](@ref).
- `:peak`: the C latency is the maximum absolute value in the range (averaged over channels).

The resulting latencies are from the start of the epoch to the beginning of the c_range.

For multichannel data (channels, samples) one latency table is estimated for all channels.

# Arguments
- `data_continous::Array{Float64}`: Continuous data on which the estimation is performed. Shape (channels, samples) or (samples,).
- `evts::DataFrame`: Event table. S events are extracted from this table.
- `cfg::RideConfig`: Configuration for the RIDE algorithm.

# Returns
- `latencies_df::DataFrame` : DataFrame containing the estimated latencies for every epoch, a fixed=false column and the (so far) best cross-correlation value of every epoch (`correlation`, -Inf for now). Latencies are from the start of the epoch to the beginning of the c_range.
"""
function initial_peak_estimation(
    data_continous::Array{Float64},
    evts::DataFrame,
    cfg::RideConfig,
)
    evts_s = @subset(evts, :event .== 'S')
    data_epoched, times = Unfold.epoch(
        data = data_continous,
        tbl = evts_s,
        τ = cfg.epoch_range,
        sfreq = cfg.sfreq,
    )
    n, data_epoched = Unfold.drop_missing_epochs(evts_s, data_epoched)

    # index (1-based) of the first and last sample of the estimation range in the epoch
    range_start =
        round(Int, (cfg.c_estimation_range[1] - cfg.epoch_range[1]) * cfg.sfreq) + 1
    range_end = round(Int, (cfg.c_estimation_range[2] - cfg.epoch_range[1]) * cfg.sfreq) + 1
    range = range_start:range_end

    # Validate range is valid and within bounds
    @assert range_end <= size(data_epoched, 2) "C estimation range exceeds epoch length"
    @assert range_start >= 1 "C estimation range must start at or after the beginning of the epoch"
    @assert cfg.tukey_window[1] > cfg.s_range[1] "C estimation window (i.e. tukey_window = $(cfg.tukey_window)) must be after anchor component (typically S) range" #!signbit(distance_to_s)

    if cfg.initial_latency_method == :woody
        return woody_latency_estimation(data_epoched, cfg)
    end

    # Peak estimation for initial C latencies for every epoch
    c_latencies = Vector{Int}(undef, size(data_epoched, 3))
    for a in (1:size(data_epoched, 3))
        # Find maximum absolute value (averaged over channels) in the given c_estimation range
        maximum = findmax(vec(mean(abs.(data_epoched[:, range, a]), dims = 1)))[2]
        # Format latency to be from epoch start to the start of the c_range window
        c_latencies[a] =
            range_start - 1 + maximum - 1 + round(Int, cfg.c_range[1] * cfg.sfreq)
    end
    latencies_df = DataFrame(latency = c_latencies, fixed = false, correlation = -Inf)
    return latencies_df
end

"""
    c_nominal_start(cfg::RideConfig)

The latency (samples from the epoch start to the beginning of the `c_range`) of a C component whose onset
is in the centre of `cfg.c_estimation_range`. This is the reference position of the C component: the
latencies estimated by the Woody-style method are centred on it.
"""
function c_nominal_start(cfg::RideConfig)
    centre = (cfg.c_estimation_range[1] + cfg.c_estimation_range[2]) / 2
    return round(Int, (centre - cfg.epoch_range[1] + cfg.c_range[1]) * cfg.sfreq)
end

"""
    lowpass_filter(x::AbstractVector{<:Real}, cutoff::Real, sfreq::Real; padding::Int = 10)

Zero-phase low-pass filter in the frequency domain: The signal is zero padded to `padding` times its length (for a finer
frequency resolution), all frequencies above `cutoff` (Hz) are removed and the original length is cut out again. The
sharp cutoff keeps the peaks of the (4 Hz) low-passed epochs and cross-correlation curves at the positions the original
RIDE finds them; in contrast to the long FIR filter of [`dspfilter`](@ref) it is suited for short signals like single epochs.
"""
function lowpass_filter(
    x::AbstractVector{<:Real},
    cutoff::Real,
    sfreq::Real;
    padding::Int = 10,
)
    @assert cutoff * 2 < sfreq "Filter frequency must be less than half the sampling rate"
    n = length(x)
    n_fft = padding * n
    offset = mean(x)
    spectrum = rfft(vcat(x .- offset, zeros(n_fft - n)))
    last_bin = floor(Int, cutoff * n_fft / sfreq) # bin k (0-based) is at k * sfreq / n_fft Hz
    spectrum[(last_bin+2):end] .= 0
    return irfft(spectrum, n_fft)[1:n] .+ offset
end

"""
    detrend_linear(x::AbstractVector{<:Real}, edge_fraction::Real; window = 1:length(x))

Remove a linear trend from `x`. The trend is estimated from the mean of the first and the last
`edge_fraction` of `window` (a range of indices of `x`) and removed from the whole signal, then the mean of the first
edge is subtracted, so that the signal starts at zero. This makes the cross-correlation
independent of slow drifts.
"""
function detrend_linear(
    x::AbstractVector{<:Real},
    edge_fraction::Real;
    window::UnitRange{Int} = 1:length(x),
)
    n = length(window)
    n < 2 && return x .- x[first(window)]
    edge = max(1, floor(Int, n * edge_fraction))
    first_edge = window[1:edge]
    last_edge = window[(n-edge+1):n]
    slope =
        (mean(x[last_edge]) - mean(x[first_edge])) / (mean(last_edge) - mean(first_edge))
    y = x .- slope .* (1:length(x))
    return y .- mean(y[first_edge])
end

"""
    woody_latency_estimation(data_epoched::Array{Float64,3}, cfg::RideConfig)

Estimate the initial C latencies with Woody's method as used by the original RIDE.

The window `cfg.c_estimation_range` of every trial is low-pass filtered (`cfg.xcorr_lowpass`, if `cfg.filtering[1]`),
linearly detrended and tapered. Each trial is then cross-correlated with the average of all other trials (mean removed,
normalised), the cross-correlation curves are averaged over channels, low-pass filtered and detrended. The lag
is the peak nearest to zero lag; trials without a peak get a random lag (normally distributed with the
standard deviation of the other trials, random numbers from `cfg.heuristic2_rng`). Finally the lags are centred
on their median and expressed as C latency (see [`c_nominal_start`](@ref)).

# Arguments
- `data_epoched::Array{Float64,3}`: Epoched data in shape (channels, samples, epochs).
- `cfg::RideConfig`: Configuration for the RIDE algorithm.

# Returns
- `latencies_df::DataFrame` : DataFrame with the latencies of every epoch and a fixed=false column.
"""
function woody_latency_estimation(data_epoched::Array{Float64,3}, cfg::RideConfig)
    n_channels, _, n_trials = size(data_epoched)
    @assert n_trials > 1 "Woody's method needs at least two trials"
    first_sample =
        round(Int, (cfg.c_estimation_range[1] - cfg.epoch_range[1]) * cfg.sfreq) + 1
    last_sample =
        round(Int, (cfg.c_estimation_range[2] - cfg.epoch_range[1]) * cfg.sfreq) + 1
    window_length = last_sample - first_sample + 1
    max_lag = window_length ÷ 2
    taper = tukey(window_length, 2 * cfg.taper_fraction)

    # low-pass, detrend and taper the estimation window of every channel and trial
    x = data_epoched[:, first_sample:last_sample, :]
    for t = 1:n_trials, c = 1:n_channels
        v = x[c, :, t]
        if cfg.filtering[1]
            v = lowpass_filter(v, cfg.xcorr_lowpass, cfg.sfreq)
        end
        x[c, :, t] = detrend_linear(v, cfg.taper_fraction) .* taper
    end

    # cross-correlation with the leave-one-out average, averaged over channels
    x_sum = sum(x, dims = 3)
    curves = Vector{Vector{Float64}}(undef, n_trials)
    for t = 1:n_trials
        curve = zeros(2 * max_lag + 1)
        for c = 1:n_channels
            a = x[c, :, t] .- mean(x[c, :, t])
            template = (x_sum[c, :, 1] .- x[c, :, t]) ./ (n_trials - 1)
            b = template .- mean(template)
            xc = xcorr(a, b; padmode = :none) # zero lag is at index window_length
            curve .+=
                xc[(window_length-max_lag):(window_length+max_lag)] ./
                max(sqrt(sum(abs2, a) * sum(abs2, b)), eps())
        end
        curve ./= n_channels
        if cfg.filtering[1]
            curve = lowpass_filter(curve, cfg.xcorr_lowpass, cfg.sfreq)
        end
        curves[t] = detrend_linear(curve, cfg.taper_fraction)
    end

    # peak nearest to the zero lag (heuristic 3 with all peaks competing), random latency if there is no peak (heuristic 2)
    zero_lag = max_lag + 1
    nominal = c_nominal_start(cfg)
    onset = zero_lag - nominal
    latencies_df = DataFrame(
        latency = [findmax(c)[2] - onset for c in curves],
        fixed = false,
        correlation = -Inf,
    )
    latencies_df_nominal = DataFrame(latency = fill(nominal, n_trials), fixed = false)
    heuristic3_pick_closest_xcorr_peak!(
        latencies_df,
        latencies_df_nominal,
        curves;
        equality_threshold = 0.0,
        onset = onset,
    )
    heuristic2_randomize_latency_on_convex_xcorr!(
        latencies_df,
        latencies_df_nominal,
        curves,
        cfg.heuristic2_rng;
        onset = onset,
    )

    # centre the latencies on the nominal latency
    center_latencies!(latencies_df, cfg)
    return latencies_df
end

"""
    clip_r_range(cfg::RideConfig, evts_s, evts_r)

Limit the R window like the original RIDE: At the median reaction time the window may not start earlier than
`cfg.r_min_onset` after the stimulus onset and may not end later than the end of the epoch.

# Returns
- `cfg::RideConfig`: A copy of `cfg` with the adapted `r_range` (`cfg` itself if nothing had to be changed).
"""
function clip_r_range(cfg::RideConfig, evts_s, evts_r)
    median_reaction_time = median(evts_r.latency .- evts_s.latency) / cfg.sfreq
    r_start = cfg.r_range[1]
    if !isnothing(cfg.r_min_onset)
        r_start = max(r_start, cfg.r_min_onset - median_reaction_time)
    end
    r_end = min(cfg.r_range[2], cfg.epoch_range[2] - median_reaction_time)
    @assert r_start < r_end "The R window ([$r_start, $r_end] s relative to the reaction) is empty after limiting it to [$(cfg.r_min_onset), $(cfg.epoch_range[2])] s after the stimulus"
    if [r_start, r_end] == cfg.r_range
        return cfg
    end
    @debug "R range limited to [$r_start, $r_end]"
    return reconstruct(cfg, r_range = [r_start, r_end])
end

"""
    window_length(range, sfreq)

Number of samples of a window with the given `range` (in seconds) as cut by `Unfold.epoch`.
"""
function window_length(range, sfreq)
    return round(Int, range[2] * sfreq) - round(Int, range[1] * sfreq) + 1
end

"""
    c_range_adjusted(c_range::Vector{Float64})

Helper Function to adjust the c_range to be from 0 to the difference of the original c_range.
This simplifies several of the algorithms functions without the need to create a new variable.
"""
function c_range_adjusted(c_range::Vector{Float64})
    return [0, c_range[2] - c_range[1]]
end

"""
    build_c_evts_table(latencies_df::DataFrame, evts, cfg::RideConfig)

Create C event table by copying S and adding the estimated latency.

# Arguments
- `latencies_df::DataFrame`: DataFrame containing the Latency field. Latencies from epoch start are expected.
- `evts::DataFrame`: Event table. S events are extracted from this table.

# Returns
- `evts_c::DataFrame` : New event table containing only the C events.
"""
function build_c_evts_table(latencies_df::DataFrame, evts::DataFrame, cfg::RideConfig)
    evts_s = @subset(evts, :event .== 'S')
    @assert size(latencies_df, 1) == size(evts_s, 1) "latencies_df and evts_s must have the same size"
    evts_c = copy(evts_s)
    evts_c[!, :latency] .= round.(
        Int,
        evts_s[!, :latency] + latencies_df[!, :latency] .+ (cfg.epoch_range[1] * cfg.sfreq),
    )
    evts_c[!, :event] .= 'C'
    return evts_c
end

"""
    heuristic1_monoton_latency_changes!(latencies_df::DataFrame, latencies_df_old::DataFrame, latencies_df_old_old::DataFrame)

Assure that the latencies converge, i.e. they keep changing in one direction.
If the change reverses its direction or if the latency does not change anymore, the change is reverted
(the previous latency is kept) and the latency is set as fixed in the DataFrame: it is not updated from the
cross correlation anymore. Like in the original RIDE (`RIDE_call.m`) fixed latencies still take part in the common
centring of all latencies ([`center_latencies!`](@ref)), so they keep their position relative to the other trials.
Like in the original RIDE the initial latency estimate counts as the first previous latency,
so the heuristic is first applied in the second update.

# Arguments
- `latencies_df::DataFrame`: The current latencies DataFrame.
- `latencies_df_old::DataFrame`: The previous latencies DataFrame, used to calculate the new change in latency.
- `latencies_df_old_old::DataFrame`: The latencies DataFrame before the previous one, used to calculate the previous change in latency.
"""
function heuristic1_monoton_latency_changes!(
    latencies_df::DataFrame,
    latencies_df_old::DataFrame,
    latencies_df_old_old::DataFrame,
)
    for (i, row) in enumerate(eachrow(latencies_df))
        if row.fixed
            continue
        end
        prev_change = latencies_df_old.latency[i] - latencies_df_old_old.latency[i]
        new_change = row.latency - latencies_df_old.latency[i]
        # a change in the opposite direction or no change (at least one of the changes is zero)
        if prev_change * new_change <= 0
            row.latency = latencies_df_old.latency[i]
            row.fixed = true
            @debug "heuristic1 fixed the latency of epoch $i (latency evolution reversed or converged)"
        end
    end
end

"""
    heuristic2_randomize_latency_on_convex_xcorr!(latencies_df, latencies_df_old, xcorr, rng = MersenneTwister(1234); onset = nothing)

Assure that the cross correlation is not convex, randomize the latency if it is.

Check if the cross correlation is convex by searching for peaks in the cross correlation.
When no peak is found, the cross correlation is considered convex and the latency is drawn from a gaussian
distribution around the median of the latencies of the epochs that do have a peak, with the standard deviation of
these latencies (like the original RIDE). The latency is not fixed, so it can still change in the next iteration.

# Arguments
- `latencies_df::DataFrame`: The current latencies DataFrame.
- `latencies_df_old::DataFrame`: The previous latencies DataFrame. Only used if fewer than two epochs
    have a peak, then the median and standard deviation of the previous latencies are used.
- `xcorr::Vector{Vector{Float64}}`: Cross correlation results for every epoch.

# Keyword arguments
- `rng::AbstractRNG = MersenneTwister(1234)`: RNG used for random latency generation.
- `onset::Union{Nothing,Int} = nothing`: Onset of the kernel used in the cross correlation. If given, the random
    latencies are kept in the range of latencies covered by the cross correlation.
"""
function heuristic2_randomize_latency_on_convex_xcorr!(
    latencies_df::DataFrame,
    latencies_df_old::DataFrame,
    xcorr::Vector{Vector{Float64}},
    rng::AbstractRNG = MersenneTwister(1234);
    onset::Union{Nothing,Int} = nothing,
)
    @assert size(latencies_df, 1) == size(xcorr, 1) "latencies_df and xcorr must have the same size"
    convex = [isempty(findmaxima(x).indices) for x in xcorr]
    active = .!latencies_df.fixed
    with_peak = active .& .!convex
    if count(with_peak) > 1
        standard_deviation = std(latencies_df.latency[with_peak])
        centre = median(latencies_df.latency[with_peak])
    else
        ##you cannot calculate a standard deviation with less than 2 values
        standard_deviation = std(latencies_df_old.latency)
        if isnan(standard_deviation)
            standard_deviation = 1
        end
        centre = median(latencies_df_old.latency)
    end
    for i in findall(active .& convex)
        latency = round(Int, centre + standard_deviation * randn(rng))
        if !isnothing(onset)
            latency = clamp(latency, 1 - onset, length(xcorr[i]) - onset)
        end
        latencies_df.latency[i] = latency
        @debug "heuristic2 randomized latency for epoch $i"
    end
end

"""
    heuristic3_pick_closest_xcorr_peak!(latencies_df::DataFrame, latencies_df_old::DataFrame, xcorr::Vector{Vector{Float64}}; equality_threshold::Float64 = 0.0, onset::Int64 = 0)

Check for multiple "competing" peaks in the cross correlation and pick the closest one to the previous latency.

Any peak with a value > maximum * equality_threshold is considered a competing peak. By default
(`equality_threshold = 0`) all peaks compete, like in the original RIDE: the peak nearest to the previous latency
is chosen, whatever its height. Epochs without any peak keep the latency of the maximum of the cross correlation.
Latencies marked as fixed are skipped.

# Arguments
- `latencies_df::DataFrame`: The current latencies DataFrame.
- `latencies_df_old::DataFrame`: The previous latencies DataFrame.
    Necessary to calculate the closest peak to the previous latency.
- `xcorr::Vector{Vector{Float64}}`: Cross correlation results for every epoch.

# Keyword arguments (if needed)
- `equality_threshold::Float64 = 0.0`: Threshold to determine which peaks are considered as competing.
    Any peak with a value > maximum * equality_threshold is considered a competing peak, with maximum being the highest peak.
    The threshold must be between 0 and 1; with 0 all peaks are competing peaks.
- `onset::Int64 = 0`: Onset of the kernel used in the cross correlation. Used to bring the latencies into the proper format.
"""
function heuristic3_pick_closest_xcorr_peak!(
    latencies_df::DataFrame,
    latencies_df_old::DataFrame,
    xcorr::Vector{Vector{Float64}};
    equality_threshold::Float64 = 0.0,
    onset::Int64 = 0,
)
    @assert size(latencies_df, 1) == size(xcorr, 1) "latencies_df and xcorr must have the same size"
    @assert size(latencies_df_old, 1) == size(latencies_df, 1) "latencies_df and latencies_df_old must have the same size"
    @assert equality_threshold >= 0 && equality_threshold <= 1 "equality_threshold must be between 0 and 1"
    for (i, row) in enumerate(eachrow(latencies_df))
        # skip fixed entries
        if row.fixed
            continue
        end
        maxima = findmaxima(xcorr[i])
        if isempty(maxima.indices)
            continue
        end
        maximum_value = findmax(maxima.heights)[1]
        competing_peaks = []
        for (j, peak) in enumerate(maxima.indices)
            if equality_threshold == 0 ||
               xcorr[i][peak] > maximum_value * equality_threshold
                push!(competing_peaks, peak - onset)
            end
        end
        if isempty(competing_peaks)
            continue
        end
        closest_peak = argmin(abs.(competing_peaks .- latencies_df_old.latency[i]))
        row.latency = competing_peaks[closest_peak]
    end
end


"""
    center_latencies!(latencies_df::DataFrame, cfg::RideConfig)

Shift all latencies so that their median is the nominal C latency ([`c_nominal_start`](@ref)).
Like the original RIDE this keeps the C latencies relative to the (fixed) position of the C window
and prevents the whole C component from drifting over the iterations.
"""
function center_latencies!(latencies_df::DataFrame, cfg::RideConfig)
    shift = round(Int, median(latencies_df.latency)) - c_nominal_start(cfg)
    latencies_df.latency .-= shift
    return nothing
end

"""
    latencies_converged(latencies_df::DataFrame; fraction = 0.99)

Whether at least `fraction` of the latencies are fixed (not updated anymore), which ends the iterations of the
algorithm like in the original RIDE.
"""
function latencies_converged(latencies_df::DataFrame; fraction = 0.99)
    return mean(latencies_df.fixed) >= fraction
end

"""
    update_c_latencies!(latencies_df, latencies_df_prev, latencies_df_prev_prev, xcorr, maxima, onset, cfg::RideConfig)

Update the C latencies from the cross correlation results and apply the enabled heuristics.

The latency of every non-fixed epoch is set to the maximum of its cross correlation. Heuristic 3 then
selects the peak closest to the previous latency and heuristic 2 randomizes latencies without a peak. The
latencies are centred and heuristic 1 checks the evolution of the latency. Heuristic 4 finally only accepts latencies
with an improved cross-correlation value. Heuristic 1 needs the two previous
latency tables, heuristics 2 and 3 the previous one. They are skipped if the respective tables are `nothing`
(first iterations). Finally the latencies are centred on the nominal
latency, see [`center_latencies!`](@ref).

# Arguments
- `latencies_df::DataFrame`: The current latencies DataFrame, updated in place.
- `latencies_df_prev`, `latencies_df_prev_prev`: The latencies of the previous two iterations or `nothing`.
- `xcorr::Vector{Vector{Float64}}`: Cross correlation results for every epoch.
- `maxima::Vector{Int}`: Latency of the maximum of every cross correlation.
- `onset::Int`: Onset of the kernel used in the cross correlation.
- `cfg::RideConfig`: Configuration for the RIDE algorithm.
"""
function update_c_latencies!(
    latencies_df::DataFrame,
    latencies_df_prev,
    latencies_df_prev_prev,
    xcorr::Vector{Vector{Float64}},
    maxima::Vector{Int},
    onset::Int,
    cfg::RideConfig,
)
    for (i, row) in enumerate(eachrow(latencies_df))
        if row.fixed
            continue
        end
        row.latency = maxima[i]
    end

    # heuristics 3 and 2 select the peak and randomize the latency if there is none
    if cfg.heuristic3 && !isnothing(latencies_df_prev)
        heuristic3_pick_closest_xcorr_peak!(
            latencies_df,
            latencies_df_prev,
            xcorr;
            equality_threshold = cfg.heuristic3_threshhold,
            onset = onset,
        )
    end

    if cfg.heuristic2 && !isnothing(latencies_df_prev)
        heuristic2_randomize_latency_on_convex_xcorr!(
            latencies_df,
            latencies_df_prev,
            xcorr,
            cfg.heuristic2_rng;
            onset = onset,
        )
    end

    # cross-correlation value at the new latencies
    correlations = [
        row.fixed ? -Inf : xcorr[i][row.latency+onset] for
        (i, row) in enumerate(eachrow(latencies_df))
    ]

    # the new latencies are relative to the median, then heuristic 1 checks the latency evolution
    center_latencies!(latencies_df, cfg)

    if cfg.heuristic1 && !isnothing(latencies_df_prev) && !isnothing(latencies_df_prev_prev)
        heuristic1_monoton_latency_changes!(
            latencies_df,
            latencies_df_prev,
            latencies_df_prev_prev,
        )
    end

    if cfg.heuristic4 && hasproperty(latencies_df, :correlation)
        # without a previous table all latencies are accepted (no correlation was recorded yet)
        latencies_df_old =
            isnothing(latencies_df_prev) ? deepcopy(latencies_df) : latencies_df_prev
        heuristic4_require_improved_correlation!(
            latencies_df,
            latencies_df_old,
            correlations,
        )
    end

    center_latencies!(latencies_df, cfg)
    return nothing
end

"""
    heuristic4_require_improved_correlation!(latencies_df::DataFrame, latencies_df_old::DataFrame, correlations::Vector{Float64})

Only accept a new latency if its cross-correlation value is higher than the values of all earlier iterations;
otherwise the previous latency is kept (but not fixed). Like the original RIDE this prevents a latency from
moving to a worse match.

# Arguments
- `latencies_df::DataFrame`: The current latencies DataFrame. Its `correlation` column holds the best cross-correlation
    value of every epoch so far (updated in place).
- `latencies_df_old::DataFrame`: The previous latencies DataFrame, the latencies that are restored if the new one is rejected.
- `correlations::Vector{Float64}`: The cross-correlation value of the new latency of every epoch.
"""
function heuristic4_require_improved_correlation!(
    latencies_df::DataFrame,
    latencies_df_old::DataFrame,
    correlations::Vector{Float64},
)
    @assert size(latencies_df, 1) == size(correlations, 1) "latencies_df and correlations must have the same size"
    @assert size(latencies_df, 1) == size(latencies_df_old, 1) "latencies_df and latencies_df_old must have the same size"
    for (i, row) in enumerate(eachrow(latencies_df))
        if row.fixed
            continue
        end
        if correlations[i] > row.correlation
            row.correlation = correlations[i]
        else
            row.latency = latencies_df_old.latency[i]
            @debug "heuristic4 rejected the new latency of epoch $i (correlation did not improve)"
        end
    end
end

"""
    update_latencies_from_residue!(c_latencies_df, history, residue, c_erp, evts_s, cfg::RideConfig)

One latency update of the outer loop, the same for ClassicMode and UnfoldMode: The C component is cross correlated with the
residue ([`c_pattern_matching`](@ref)), the latencies are updated and the heuristics are applied ([`update_c_latencies!`](@ref)).
Only the decomposition that provides `residue` and `c_erp` differs between the modes.

# Arguments
- `c_latencies_df::DataFrame`: The current latencies, updated in place.
- `history`: Named tuple `(prev, prev_prev)` with the latencies of the previous two updates (`nothing` if there is none). At the
    start `prev` is the initial estimate (a copy of `c_latencies_df`) and `prev_prev` is `nothing`.
- `residue::Matrix{Float64}`: Continuous residue (data minus S and R) of shape (channels, samples).
- `c_erp::Matrix{Float64}`: The C component of shape (channels, samples).
- `evts_s`: The S events.
- `cfg::RideConfig`: Configuration for the RIDE algorithm.

# Returns
- The updated `history`.
"""
function update_latencies_from_residue!(
    c_latencies_df::DataFrame,
    history,
    residue::Matrix{Float64},
    c_erp::Matrix{Float64},
    evts_s,
    cfg::RideConfig,
)
    xcorr, maxima, onset = c_pattern_matching(residue, c_erp, evts_s, cfg)
    update_c_latencies!(
        c_latencies_df,
        history.prev,
        history.prev_prev,
        xcorr,
        maxima,
        onset,
        cfg,
    )
    return (prev = deepcopy(c_latencies_df), prev_prev = history.prev)
end

"""
    dspfilter(signal_to_filter::AbstractVector{<:Real}, filter_at::Real, sampling_rate::Real)

Filter the given signal with a lowpass filter at the given frequency and sampling rate.
"""
function dspfilter(
    signal_to_filter::AbstractVector{<:Real},
    filter_at::Real,
    sampling_rate::Real,
)
    @assert filter_at * 2 < sampling_rate "Filter frequency must be less than half the sampling rate"
    p = round(
        3.3 / (
            min(max(filter_at * 0.25, 2.0), sampling_rate / 2 - filter_at) / sampling_rate
        ),
    )
    order = Int(p)
    order = Int(order ÷ 2 * 2) # ensure even filter order

    f = DSP.Filters.digitalfilter(
        Lowpass(filter_at / (sampling_rate / 2)),
        FIRWindow(DSP.hanning(order)),
    )
    b::Vector{Float64} = filtfilt(f, signal_to_filter)

    return b
end

"""
    save_interim_results!(results_vector::Vector, evts, raw_erp::Matrix, s_erp::Matrix, r_erp::Matrix, c_erp::Matrix, c_latencies_df::DataFrame, cfg::RideConfig)

Helper function to create a RideResults object for every channel and add it to the given results_vector.
The C latencies are shared by all channels.
"""
function save_interim_results!(
    results_vector::Vector,
    evts,
    raw_erp::Matrix,
    s_erp::Matrix,
    r_erp::Matrix,
    c_erp::Matrix,
    c_latencies_df::DataFrame,
    cfg::RideConfig,
)
    for i in axes(results_vector, 1)
        r = create_results(
            evts,
            raw_erp[i, :],
            s_erp[i, :],
            r_erp[i, :],
            c_erp[i, :],
            c_latencies_df,
            cfg,
        )
        push!(results_vector[i], r)
    end
end

"""
    stimulus_locked_component(data_length, evts_component, erp, range, evts_s, cfg::RideConfig)

The stimulus-locked average of a component: The component `erp` is placed in an empty continuous signal at the events
`evts_component` (at `range[1]` relative to every event, like `subtract_to_data` does), then the signal is epoched
around the S events and averaged over the epochs.

# Returns
- `Vector{Float64}`: The average in epoch length.
"""
function stimulus_locked_component(
    data_length::Int,
    evts_component,
    erp::Vector{Float64},
    range,
    evts_s,
    cfg::RideConfig,
)
    placed =
        -subtract_to_data(
            zeros(1, data_length),
            [(evts_component, reshape(erp, 1, :, 1), range)],
            cfg.sfreq,
        )
    epoched, _ =
        Unfold.epoch(data = placed, tbl = evts_s, τ = cfg.epoch_range, sfreq = cfg.sfreq)
    _, epoched = Unfold.drop_missing_epochs(evts_s, epoched)
    return vec(mean(epoched, dims = 3))
end

"""
    postprocess_components(raw_erp, s, r, c, s_sl, r_sl, c_sl, cfg::RideConfig)

Post-processing of the final components like the original RIDE. All vectors have the length of an epoch.

1. All components (`s`, `r`, `c` and the stimulus-locked `s_sl`, `r_sl`, `c_sl`) are baseline corrected with `cfg.baseline_range`
2. The residue is the ERP minus the sum of the stimulus-locked components.
3. The S component (and `s_sl`) gets the baseline level of the ERP.
4. If `cfg.residue_to_c` is set, the residue is added to C (and `c_sl`), which are baseline corrected again. So C absorbs everything
   S and R do not explain.

# Returns
- Named tuple `(s, r, c, s_sl, r_sl, c_sl, residue, erp_new)`, `erp_new` is the sum of `s`, `r` and `c`.
"""
function postprocess_components(
    raw_erp::Vector{Float64},
    s::Vector{Float64},
    r::Vector{Float64},
    c::Vector{Float64},
    s_sl::Vector{Float64},
    r_sl::Vector{Float64},
    c_sl::Vector{Float64},
    cfg::RideConfig,
)
    n = length(raw_erp)
    baseline_samples = nothing
    if !isnothing(cfg.baseline_range)
        first_sample = clamp(
            round(Int, (cfg.baseline_range[1] - cfg.epoch_range[1]) * cfg.sfreq) + 1,
            1,
            n,
        )
        last_sample = clamp(
            round(Int, (cfg.baseline_range[2] - cfg.epoch_range[1]) * cfg.sfreq),
            1,
            n,
        )
        baseline_samples = first_sample:max(first_sample, last_sample)
    end
    baseline(x) = isnothing(baseline_samples) ? x : x .- mean(x[baseline_samples])

    s, r, c, s_sl, r_sl, c_sl = baseline.((s, r, c, s_sl, r_sl, c_sl))
    residue = raw_erp .- (s_sl .+ r_sl .+ c_sl)
    if !isnothing(baseline_samples)
        erp_level = mean(raw_erp[baseline_samples])
        s = s .+ erp_level
        s_sl = s_sl .+ erp_level
    end
    if cfg.residue_to_c
        c = baseline(c .+ residue)
        c_sl = baseline(c_sl .+ residue)
    end
    return (; s, r, c, s_sl, r_sl, c_sl, residue, erp_new = s .+ r .+ c)
end

"""
    create_results(evts, raw_erp::Vector, s_erp::Vector, r_erp::Vector, c_erp::Vector, c_latencies_df, cfg::RideConfig)

Create a RideResults object from the given parameters.
Pads component erps to be the same length as one epoch. Result also includes unpadded versions.
The S and R component start at the beginning of `s_range` and `r_range` (relative to the S and R event); pass the
ranges of the components if they differ from the ones in the config (released windows).

If the C events `evts_c` and the length of the continuous data `data_length` are given, the stimulus-locked components and the
residue are calculated and the components are post-processed with [`postprocess_components`](@ref).
Changes the c_latencies to be from stimulus onset instead of epoch start.

# Returns
- `result::RideResults` : The created RideResults object, the interim_results field is left empty.
"""
function create_results(
    evts,
    raw_erp::Vector,
    s_erp::Vector,
    r_erp::Vector,
    c_erp::Vector,
    c_latencies_df,
    cfg::RideConfig;
    s_range = cfg.s_range,
    r_range = cfg.r_range,
    c_range = c_range_adjusted(cfg.c_range),
    evts_c = nothing,
    data_length = nothing,
)
    evts_s = @subset(evts, :event .== 'S')
    evts_r = @subset(evts, :event .== 'R')

    # pad erps to have the same size as one epoch
    mean_s_latency = round(Int, ((-cfg.epoch_range[1] + s_range[1]) * cfg.sfreq))
    evts_r_latencies_from_s = (evts_r.latency - evts_s.latency)
    median_r_latency = round(
        Int,
        median(evts_r_latencies_from_s) + (r_range[1] * cfg.sfreq) -
        (cfg.epoch_range[1] * cfg.sfreq),
    )
    median_c_latency = round(Int, median(c_latencies_df.latency))
    s_erp_padded = pad_erp_to_epoch_size(s_erp, mean_s_latency, cfg)
    r_erp_padded = pad_erp_to_epoch_size(r_erp, median_r_latency, cfg)
    c_erp_padded = pad_erp_to_epoch_size(c_erp, median_c_latency, cfg)

    #add the epoch range to the c_latencies as the output should be latency
    #from stimulus onset, not from epoch onset
    c_latencies_from_stimulus_onset =
        round.(c_latencies_df.latency .+ (cfg.epoch_range[1] * cfg.sfreq)) # Rounding cause latency has to be in samples

    result = RideResults(
        raw_erp = raw_erp,
        s_erp = s_erp_padded,
        r_erp = r_erp_padded,
        c_erp = c_erp_padded,
        s_erp_unpadded = s_erp,
        r_erp_unpadded = r_erp,
        c_erp_unpadded = c_erp,
        c_latencies = c_latencies_from_stimulus_onset,
    )

    if !isnothing(evts_c) && !isnothing(data_length)
        evts_r_epochs = evts_r
        s_sl = stimulus_locked_component(data_length, evts_s, s_erp, s_range, evts_s, cfg)
        r_sl = stimulus_locked_component(
            data_length,
            evts_r_epochs,
            r_erp,
            r_range,
            evts_s,
            cfg,
        )
        c_sl = stimulus_locked_component(data_length, evts_c, c_erp, c_range, evts_s, cfg)
        processed = postprocess_components(
            raw_erp,
            s_erp_padded,
            r_erp_padded,
            c_erp_padded,
            s_sl,
            r_sl,
            c_sl,
            cfg,
        )
        result.s_erp = processed.s
        result.r_erp = processed.r
        result.c_erp = processed.c
        result.s_erp_sl = processed.s_sl
        result.r_erp_sl = processed.r_sl
        result.c_erp_sl = processed.c_sl
        result.residue = processed.residue
        result.erp_new = processed.erp_new
    end
    return result
end

"""
    pad_erp_to_epoch_size(erp::Vector{Float64}, latency_from_epoch_start::Int64, cfg::RideConfig)

Pad the given erp to the epoch size using the given latency.

# Returns
- `padded_erp::Vector{Float64}` : A new padded erp with length exactly equal to epoch_length.
"""
function pad_erp_to_epoch_size(
    erp::Vector{Float64},
    latency_from_epoch_start::Int64,
    cfg::RideConfig,
)
    epoch_length = round(Int, (cfg.epoch_range[2] - cfg.epoch_range[1]) * cfg.sfreq) + 1
    @debug "Epoch length: $epoch_length, ERP length: $(length(erp)), Latency from epoch start: $latency_from_epoch_start"

    padding_front_length = max(round(Int, latency_from_epoch_start), 0)
    padding_front = zeros(Float64, padding_front_length)

    # Calculate back padding to ensure total length equals epoch_length
    padding_back_length = max(epoch_length - length(padding_front) - length(erp), 0)
    padding_back = zeros(Float64, padding_back_length)

    padded_erp = vcat(padding_front, erp, padding_back)

    # Ensure exact length (trim if necessary)
    if length(padded_erp) > epoch_length
        padded_erp = padded_erp[1:epoch_length]
    elseif length(padded_erp) < epoch_length
        padded_erp = vcat(padded_erp, zeros(Float64, epoch_length - length(padded_erp)))
    end

    return padded_erp
end

"""
    extract_erps_from_coeftable(c_table::DataFrame, data_channels::Int64, eventnames::Vector{Char})

Helper to extract ERPs for specified events from an Unfold coefficient table.

# Arguments
- `c_table::DataFrame`: Coefficient table from `coeftable(model)`.
- `data_channels::Int64`: Number of channels in the data.
- `eventnames::Vector{Char}`: Event names to extract (e.g., `['S', 'R', 'C']`).

# Returns
- `erps::Dict{Char, Matrix{Float64}}`: Dictionary mapping event name to its ERP matrix (channels, samples).
"""
function extract_erps_from_coeftable(
    c_table::DataFrame,
    data_channels::Int64,
    eventnames::Vector{Char},
)
    erps = Dict{Char,Matrix{Float64}}()

    for eventname in eventnames
        erp = Matrix{Float64}(
            undef,
            data_channels,
            size(@subset(c_table, :eventname .== eventname, :channel .== 1), 1),
        )
        for i = 1:data_channels
            erp[i, :] = @subset(c_table, :eventname .== eventname, :channel .== i).estimate
        end
        erps[eventname] = erp
    end

    return erps
end


"""
    prepare_epoch_info(data::Array{Float64,2}, evts::DataFrame, cfg::RideConfig)

Helper to consolidate epoch preparation logic shared by both Classic and Unfold modes.
Performs epoching, drop missing epochs, and trims events to match number of epochs.

Epochs that are not fully covered by the data (e.g. close to the start or end of the recording)
are dropped together with their S and R events. S and R events are expected to come in pairs.

Returns a tuple `(data_epoched, evts_s, evts_r, evts_trimmed, number_epochs)` where
- `data_epoched` is the epoched data (channels, samples, epochs),
- `evts_s` and `evts_r` are the S/R event tables of the remaining epochs,
- `evts_trimmed` is the original `evts` reduced to the S and R events of the remaining epochs,
- `number_epochs` is the number of valid epochs.
"""
function prepare_epoch_info(data::Array{Float64,2}, evts::DataFrame, cfg::RideConfig)
    evts_s = @subset(evts, :event .== 'S')
    evts_r = @subset(evts, :event .== 'R')
    @assert size(evts_s, 1) == size(evts_r, 1) "Expected as many S ($(size(evts_s, 1))) as R ($(size(evts_r, 1))) events"

    data_epoched, _times =
        Unfold.epoch(data = data, tbl = evts_s, τ = cfg.epoch_range, sfreq = cfg.sfreq)
    evts_s_valid, data_epoched = Unfold.drop_missing_epochs(evts_s, data_epoched)
    number_epochs = size(data_epoched, 3)

    if number_epochs == size(evts_s, 1)
        return data_epoched, evts_s, evts_r, evts, number_epochs
    end

    # drop the S and R events of the incomplete epochs
    @debug "Dropped $(size(evts_s, 1) - number_epochs) incomplete epochs"
    kept = in.(evts_s.latency, Ref(Set(evts_s_valid.latency)))
    evts_s = evts_s[kept, :]
    evts_r = evts_r[kept, :]
    evts_trimmed = sort(vcat(evts_s, evts_r), [:latency])

    return data_epoched, evts_s, evts_r, evts_trimmed, number_epochs
end

"""
    c_search_range(cfg::RideConfig)

The range of C latencies (samples from the epoch start to the beginning of the `c_range`) that are considered
in the cross correlation: The C onset has to be within `cfg.tukey_window` (relative to the stimulus onset).
"""
function c_search_range(cfg::RideConfig)
    first_lag =
        round(Int, (cfg.tukey_window[1] - cfg.epoch_range[1] + cfg.c_range[1]) * cfg.sfreq)
    last_lag =
        round(Int, (cfg.tukey_window[2] - cfg.epoch_range[1] + cfg.c_range[1]) * cfg.sfreq)
    return first_lag:last_lag
end

"""
    c_pattern_matching(residue::Matrix{Float64}, c_erp::Matrix{Float64}, evts_s, cfg::RideConfig)

Cross correlate the C component with the residue (the data minus the S and R components) of every epoch, like
the pattern matching of the original RIDE.

The residue is epoched (S events), and if `cfg.filtering[1]` is set, low-pass filtered (`cfg.xcorr_lowpass`),
like the template. Like in the original RIDE the template has the length of an epoch: the C component at its expected
position ([`c_nominal_start`](@ref)) and zeros elsewhere ([`epoch_template`](@ref)); it is low-pass filtered as a
whole epoch. Every epoch is linearly detrended over the window the C component is expected in (so that drifts do not
influence the latency) and cross-correlated with the template (both mean removed over the whole epoch, normalised). The curves are averaged over channels and the central part of the curve (the latencies up to half an
epoch length around the expected C latency, as in the original RIDE) is low-passed (`cfg.filtering[1]`) and detrended.
Only latencies for which the C onset is within `cfg.tukey_window` are considered.

# Arguments
- `residue::Matrix{Float64}`: Continuous residue in shape (channels, samples).
- `c_erp::Matrix{Float64}`: C component in shape (channels, samples).
- `evts_s::DataFrame`: S events used to epoch the residue.
- `cfg::RideConfig`: Configuration for the RIDE algorithm.

# Returns
- `xc`, `maxima`, `onset`: See [`findxcorrpeak`](@ref).
"""
function c_pattern_matching(
    residue::Matrix{Float64},
    c_erp::Matrix{Float64},
    evts_s,
    cfg::RideConfig,
)
    epoched, _ =
        Unfold.epoch(data = residue, tbl = evts_s, τ = cfg.epoch_range, sfreq = cfg.sfreq)
    _, epoched = Unfold.drop_missing_epochs(evts_s, epoched)
    n_channels, n_samples, n_epochs = size(epoched)

    # the template is an epoch with the C component at its expected position and zeros elsewhere
    # (like the original RIDE): it is low-passed as a whole, so the filtered C may reach beyond its window, and its
    # mean is removed over the whole epoch
    expected_start = c_nominal_start(cfg)
    window = max(1, expected_start+1):min(n_samples, expected_start+size(c_erp, 2))
    template = epoch_template(c_erp, expected_start, n_samples)
    if cfg.filtering[1]
        for c = 1:n_channels
            template[c, :] = lowpass_filter(template[c, :], cfg.xcorr_lowpass, cfg.sfreq)
            for e = 1:n_epochs
                epoched[c, :, e] =
                    lowpass_filter(epoched[c, :, e], cfg.xcorr_lowpass, cfg.sfreq)
            end
        end
    end

    # detrend over the window the C component is expected in
    for c = 1:n_channels, e = 1:n_epochs
        epoched[c, :, e] = detrend_linear(epoched[c, :, e], cfg.taper_fraction; window)
    end

    function curve_filter(x)
        if cfg.filtering[1]
            x = lowpass_filter(x, cfg.xcorr_lowpass, cfg.sfreq)
        end
        return detrend_linear(x, cfg.taper_fraction)
    end
    # a shift of the template by `lag` samples corresponds to the C latency `expected_start + lag`
    search_range = c_search_range(cfg)
    xc, maxima, onset = findxcorrpeak(
        epoched,
        template;
        normalized = true,
        lags = (first(search_range)-expected_start):(last(search_range)-expected_start),
        curve_filter = curve_filter,
        filter_lags = (-(n_samples÷2)):(n_samples÷2),
    )
    return xc, maxima .+ expected_start, onset - expected_start
end

"""
    epoch_template(c_erp::Matrix{Float64}, start::Int, n_samples::Int)

Place the C component (channels, samples) into an epoch of `n_samples` samples (zeros elsewhere), so that it starts
after `start` samples (the C latency). Parts of the component outside the epoch are cut off.
"""
function epoch_template(c_erp::Matrix{Float64}, start::Int, n_samples::Int)
    template = zeros(size(c_erp, 1), n_samples)
    for i in axes(c_erp, 2)
        j = start + i
        if 1 <= j <= n_samples
            template[:, j] = c_erp[:, i]
        end
    end
    return template
end

"""
    filter_before(data, cfg::RideConfig)

Apply a 20Hz low-pass filter to the data before the iterative decomposition.
Every channel (row of a matrix) is filtered separately.

# Arguments
- data: The input data, a vector or a matrix of shape (channels, samples)
- cfg: The RIDE configuration

# Returns
- The filtered data and the original data
"""
function filter_before(data, cfg::RideConfig)
    if cfg.filtering[2]
        filtered = mapslices(x -> dspfilter(x, 20, cfg.sfreq), data; dims = ndims(data))
    else
        filtered = deepcopy(data)
    end
    return filtered, data
end

"""
    filter_epochs_before(filtered, raw_data, evts_s, cfg::RideConfig)

Apply the 20 Hz low-pass filter of the decomposition to every epoch separately, like the original RIDE: every epoch
(`cfg.epoch_range` around the S events) of the unfiltered data is filtered on its own ([`lowpass_filter`](@ref)). The
filtered epochs are written into a copy of `filtered` (the continuous 20 Hz filtered data, see [`filter_before`](@ref)),
so samples outside the epochs keep the continuous filter. Where epochs overlap, the filtered epochs are averaged.
By default the mean of the epochs is kept: component windows (C at late latencies, R of slow trials) can reach beyond the
epoch into the continuously filtered data, and overlapping epochs share samples, so removing the mean per epoch would create
steps at the epoch boundaries. With `cfg.epoch_mean_removal` the mean of every epoch is removed like in the original RIDE,
which suits epoched data joined with zeros between the epochs (the mean-free epochs then match the zero gaps).
Does nothing if `cfg.filtering[2]` or `cfg.epochwise_prefilter` is false.

# Arguments
- `filtered::Matrix{Float64}`: Continuous filtered data of shape (channels, samples).
- `raw_data::Matrix{Float64}`: Continuous unfiltered data of shape (channels, samples).
- `evts_s::DataFrame`: S events of the (complete) epochs.
- `cfg::RideConfig`: Configuration for the RIDE algorithm.

# Returns
- The data in which every epoch is filtered separately, shape (channels, samples).
"""
function filter_epochs_before(filtered, raw_data, evts_s, cfg::RideConfig)
    if !(cfg.filtering[2] && cfg.epochwise_prefilter)
        return filtered
    end
    first_offset = round(Int, cfg.epoch_range[1] * cfg.sfreq)
    n = window_length(cfg.epoch_range, cfg.sfreq)
    summed = zeros(size(filtered))
    counts = zeros(Int, size(filtered, 2))
    for latency in round.(Int, evts_s.latency)
        epoch = (latency+first_offset):(latency+first_offset+n-1)
        (first(epoch) < 1 || last(epoch) > size(raw_data, 2)) && continue
        for c in axes(raw_data, 1)
            x = raw_data[c, epoch]
            summed[c, epoch] .+=
                lowpass_filter(x, 20, cfg.sfreq) .- (cfg.epoch_mean_removal ? mean(x) : 0.0)
        end
        counts[epoch] .+= 1
    end
    any(>(1), counts) &&
        @debug "Epochs overlap, the 20 Hz filtered epochs are averaged where they overlap"
    result = copy(filtered)
    covered = counts .> 0
    result[:, covered] = summed[:, covered] ./ counts[covered]'
    return result
end
