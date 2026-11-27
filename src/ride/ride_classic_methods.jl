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
    classic_decomposition(data, evts_s, evts_r, evts_c, cfg; iterations = cfg.inner_iteration_limit, average = median, start = nothing)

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
            erps[k] = average(data_subtracted, dims = 3)
        end
        all(converged) && break
    end
    c_erp, s_erp, r_erp = erps
    return s_erp, r_erp, c_erp, n_iterations
end
