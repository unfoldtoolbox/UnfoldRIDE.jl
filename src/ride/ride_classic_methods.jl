function subtract_to_data(data, others_evts_erp_tuples, sfreq)
    data_subtracted = copy(data)
    for (evts, erp, range) in others_evts_erp_tuples
        for i in evts.latency
            sub_start = round(Int, i + range[1] * sfreq)
            sub_end = round(Int, i + (range[1] * sfreq) + size(erp[1, :, 1], 1) - 1)
            sub_range = sub_start:sub_end

            # Check both start and end bounds
            if sub_start < 1 || sub_end > length(data_subtracted)
                continue
            end
            data_subtracted[1, sub_range] -= erp[1, :, 1]
        end
    end
    return data_subtracted
end

function subtract_to_data_epoched(
    data,
    target_evts,
    target_range,
    others_evts_erp_tuples,
    sfreq,
)
    data_subtracted = subtract_to_data(data, others_evts_erp_tuples, sfreq)
    data_epoched_subtracted, _ = Unfold.epoch(
        data = data_subtracted,
        tbl = target_evts,
        τ = target_range,
        sfreq = sfreq,
    )
    _, data_epoched_subtracted =
        Unfold.drop_missing_epochs(target_evts, data_epoched_subtracted)
    return data_epoched_subtracted
end


"""
    estimate_component(epoched, cfg; average = median, taper = true)

Estimate a component from its epochs (data minus the other components). Like the original RIDE every epoch
is linearly detrended over the window (the trend is estimated from the first and last `cfg.taper_fraction` of
the window), the epochs are combined with `average` and the result is tapered with a Tukey window
(`alpha = 2 * cfg.taper_fraction`), so that the component smoothly goes to zero at the edges of its window.

# Arguments
- `epoched::Array{Float64,3}`: Epochs in shape (1, samples, epochs).
- `cfg::RideConfig`: Configuration for the RIDE algorithm.

# Keyword arguments
- `average = median`: Function (`median` or `mean`) used to combine the epochs, called with `dims = 3`.
- `taper::Bool = true`: Detrend the epochs and taper the component. Not done if false or if `cfg.taper_fraction` is 0.

# Returns
- `erp::Array{Float64,3}`: The component in shape (1, samples, 1).
"""
function estimate_component(
    epoched::Array{Float64,3},
    cfg::RideConfig;
    average = median,
    taper::Bool = true,
)
    taper = taper && cfg.taper_fraction > 0
    x = epoched
    if taper
        x = copy(epoched)
        for e in axes(x, 3)
            x[1, :, e] = detrend_linear(x[1, :, e], cfg.taper_fraction)
        end
    end
    erp = average(x, dims = 3)
    if taper
        erp = erp .* reshape(tukey(size(erp, 2), 2 * cfg.taper_fraction), 1, :, 1)
    end
    return erp
end

"""
    classic_decomposition(data, evts_s, evts_r, evts_c, cfg; iterations = cfg.inner_iteration_limit, average = median, taper = true, start = nothing)

Decompose the data of a single channel into the S, R and C component by alternately estimating
each component from the data minus the other two.

The estimation starts from zero components (as the original RIDE does in every outer iteration), so the result
only depends on the C latencies and not on the components of the previous iteration. A component is
not updated anymore as soon as it converged: The changes of a component between iterations are tracked and the
component has converged if the decrease of the change from one iteration to the next is smaller
than `cfg.inner_convergence` times the decrease between the first two changes (or if the change stays the same).
The decomposition ends when all components converged or after `iterations` iterations.

# Arguments
- `data::Matrix`: Continuous data of shape (1, samples).
- `evts_s`, `evts_r`, `evts_c`: Event tables of the S, R and C events. C latencies are the window onsets.
- `cfg::RideConfig`: Configuration for the RIDE algorithm.

# Keyword arguments
- `iterations::Int = cfg.inner_iteration_limit`: Maximum number of alternating estimation rounds.
- `average = median`: Function (`median` or `mean`) used to combine the epochs of a component, called with `dims = 3`.
- `taper::Bool = true`: Detrend the epochs and taper every component, see [`estimate_component`](@ref).
- `start = nothing`: Tuple `(s_erp, r_erp)` of components to start from instead of zeros.

# Returns
- `s_erp`, `r_erp`, `c_erp`: The components, shape (1, samples, 1).
- `iterations::Int`: The number of iterations that were run.
"""
function classic_decomposition(
    data,
    evts_s,
    evts_r,
    evts_c,
    cfg::RideConfig;
    iterations::Int = cfg.inner_iteration_limit,
    average = median,
    taper::Bool = true,
    start = nothing,
)
    c_range_adj = c_range_adjusted(cfg.c_range)
    c_erp = zeros(1, window_length(c_range_adj, cfg.sfreq), 1)
    if isnothing(start)
        s_erp = zeros(1, window_length(cfg.s_range, cfg.sfreq), 1)
        r_erp = zeros(1, window_length(cfg.r_range, cfg.sfreq), 1)
    else
        s_erp, r_erp = start
    end

    # the components are estimated in the order C, S, R
    events = [evts_c, evts_s, evts_r]
    ranges = [c_range_adj, cfg.s_range, cfg.r_range]
    erps = [c_erp, s_erp, r_erp]
    previous = deepcopy(erps)
    changes = [Float64[] for _ = 1:3]
    converged = falses(3)
    n_iterations = 0
    for iteration = 1:iterations
        n_iterations = iteration
        if iteration > 2
            # track the convergence of every component
            for k = 1:3
                push!(changes[k], sum(abs, erps[k] .- previous[k]))
                n = length(changes[k])
                if n > 1 && (
                    changes[k][n-1] - changes[k][n] <
                    cfg.inner_convergence * (changes[k][1] - changes[k][2]) ||
                    changes[k][n-1] == changes[k][n]
                )
                    converged[k] = true
                end
            end
        end
        previous = deepcopy(erps)

        for k = 1:3
            converged[k] && continue
            # estimate component k from the data minus the other two
            others = [(events[j], erps[j], ranges[j]) for j = 1:3 if j != k]
            data_subtracted =
                subtract_to_data_epoched(data, events[k], ranges[k], others, cfg.sfreq)
            erps[k] = estimate_component(data_subtracted, cfg; average, taper)
        end
        all(converged) && break
    end
    c_erp, s_erp, r_erp = erps
    return s_erp, r_erp, c_erp, n_iterations
end

"""
    classic_final_decomposition(data, evts_s, evts_r, evts_c, s_erp, r_erp, cfg)

The final pass of the classic decomposition on the unfiltered data of a single channel, with released windows like
in the original RIDE.

Starting from the (windowed) S and R of the last iteration the components are re-estimated with the mean in the
order C, S, R, C: S is estimated over the whole epoch (`cfg.epoch_range`), R over the whole epoch aligned to the
median reaction time and C from the start of its window (`cfg.c_range`) to the end of the epoch for the median C
latency. The beginning of C is tapered (rising half of the Tukey window of the C window). The released components
absorb slow trends in the data. The last estimation of C uses the released S and R.

# Arguments
- `data::Matrix`: Continuous (unfiltered) data of shape (1, samples).
- `evts_s`, `evts_r`, `evts_c`: Event tables of the S, R and C events. C latencies are the window onsets.
- `s_erp`, `r_erp`: S and R component of the last iteration, shape (1, samples, 1).
- `cfg::RideConfig`: Configuration for the RIDE algorithm.

# Returns
- `s_erp`, `r_erp`, `c_erp`: The released components, shape (1, samples, 1).
- `ranges`: Named tuple with the released ranges `s`, `r` and `c` (relative to the S, R and C event in seconds,
  like `cfg.s_range`, `cfg.r_range` and `c_range_adjusted(cfg.c_range)`).
"""
function classic_final_decomposition(
    data,
    evts_s,
    evts_r,
    evts_c,
    s_erp,
    r_erp,
    cfg::RideConfig,
)
    sfreq = cfg.sfreq
    median_reaction_time = median(evts_r.latency .- evts_s.latency) / sfreq
    c_range_adj = c_range_adjusted(cfg.c_range)

    # released windows
    s_full = cfg.epoch_range
    r_full = cfg.epoch_range .- median_reaction_time
    c_full = [0, cfg.epoch_range[2] - cfg.epoch_range[1] - c_nominal_start(cfg) / sfreq]

    # the beginning of C is tapered, the rest of its window is open
    c_length = window_length(c_range_adj, sfreq)
    c_taper = ones(window_length(c_full, sfreq))
    n_ramp = min(c_length ÷ 2, length(c_taper))
    c_taper[1:n_ramp] = tukey(c_length, 2 * cfg.taper_fraction)[1:n_ramp]
    c_taper = reshape(c_taper, 1, :, 1)

    mean_component(events, range, others) =
        mean(subtract_to_data_epoched(data, events, range, others, sfreq), dims = 3)

    c_erp =
        mean_component(
            evts_c,
            c_full,
            [(evts_s, s_erp, cfg.s_range), (evts_r, r_erp, cfg.r_range)],
        ) .* c_taper
    s_erp = mean_component(
        evts_s,
        s_full,
        [(evts_c, c_erp, c_full), (evts_r, r_erp, cfg.r_range)],
    )
    r_erp = mean_component(
        evts_r,
        r_full,
        [(evts_s, s_erp, s_full), (evts_c, c_erp, c_full)],
    )
    c_erp =
        mean_component(
            evts_c,
            c_full,
            [(evts_s, s_erp, s_full), (evts_r, r_erp, r_full)],
        ) .* c_taper
    return s_erp, r_erp, c_erp, (s = s_full, r = r_full, c = c_full)
end
