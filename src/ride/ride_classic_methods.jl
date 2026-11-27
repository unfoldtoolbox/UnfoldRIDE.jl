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
    classic_decomposition(data, evts_s, evts_r, evts_c, cfg; iterations = 25, average = median, start = nothing)

Decompose the data of a single channel into the S, R and C component by alternately estimating
each component from the data minus the other two.

The estimation starts from zero components (as the original RIDE does in every outer iteration), so the result
only depends on the C latencies and not on the components of the previous iteration.

# Arguments
- `data::Matrix`: Continuous data of shape (1, samples).
- `evts_s`, `evts_r`, `evts_c`: Event tables of the S, R and C events. C latencies are the window onsets.
- `cfg::RideConfig`: Configuration for the RIDE algorithm.

# Keyword arguments
- `iterations::Int = 25`: Number of alternating estimation rounds.
- `average = median`: Function (`median` or `mean`) used to combine the epochs of a component, called with `dims = 3`.
- `start = nothing`: Tuple `(s_erp, r_erp)` of components to start from instead of zeros.

# Returns
- `s_erp`, `r_erp`, `c_erp`: The components, shape (1, samples, 1).
"""
function classic_decomposition(
    data,
    evts_s,
    evts_r,
    evts_c,
    cfg::RideConfig;
    iterations::Int = 25,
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
    for _ = 1:iterations
        #calculate erp of C by subtracting S and R from the data
        data_subtracted_s_and_r = subtract_to_data_epoched(
            data,
            evts_c,
            c_range_adj,
            [(evts_s, s_erp, cfg.s_range), (evts_r, r_erp, cfg.r_range)],
            cfg.sfreq,
        )
        c_erp = average(data_subtracted_s_and_r, dims = 3)
        #calculate erp of S
        data_subtracted_c_and_r = subtract_to_data_epoched(
            data,
            evts_s,
            cfg.s_range,
            [(evts_c, c_erp, c_range_adj), (evts_r, r_erp, cfg.r_range)],
            cfg.sfreq,
        )
        s_erp = average(data_subtracted_c_and_r, dims = 3)
        #calculate erp of R
        data_subtracted_s_and_c = subtract_to_data_epoched(
            data,
            evts_r,
            cfg.r_range,
            [(evts_s, s_erp, cfg.s_range), (evts_c, c_erp, c_range_adj)],
            cfg.sfreq,
        )
        r_erp = average(data_subtracted_s_and_c, dims = 3)
    end
    return s_erp, r_erp, c_erp
end
