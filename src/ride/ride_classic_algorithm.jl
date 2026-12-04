ride_algorithm(Modus::Type{ClassicMode}, data::Vector{Float64}, evts; kwargs...) =
    ride_algorithm(Modus, data, evts, RideConfig(; kwargs...))

ride_algorithm(Modus::Type{ClassicMode}, data::Array{Float64,2}, evts; kwargs...) =
    ride_algorithm(Modus, data, evts, RideConfig(; kwargs...))

"""
    ride_algorithm(ClassicMode, data::Array{Float64,2}, evts, cfg::RideConfig)

Run classic RIDE on multichannel data of shape (channels, samples). The C latencies are
estimated jointly for all channels (the cross-correlation curves are averaged over channels),
the decomposition is done for each channel separately.

# Returns
- `Vector{RideResults}`: one result per channel.
"""
function ride_algorithm(
    Modus::Type{ClassicMode},
    data::Array{Float64,2},
    evts,
    cfg::RideConfig,
)
    results, _ = ride_classic(data, evts, cfg)
    return results
end

"""
    ride_algorithm(ClassicMode, data::Vector{Float64}, evts, cfg::RideConfig)

Run classic RIDE on a single channel.

# Returns
- `RideResults`: the results.
- `DataFrame`: the event table with the estimated C events added.
"""
function ride_algorithm(
    Modus::Type{ClassicMode},
    data::Vector{Float64},
    evts,
    cfg::RideConfig,
)
    results, events_tbl = ride_classic(reshape(data, (1, :)), evts, cfg)
    return results[1], events_tbl
end

"""
    ride_classic(data::Array{Float64,2}, evts, cfg::RideConfig)

The classic RIDE algorithm for data of shape (channels, samples). Returns a vector with a
`RideResults` for every channel and the event table including the C events.
"""
function ride_classic(data::Array{Float64,2}, evts, cfg::RideConfig)
    @debug "Running RIDE algorithm with cfg: $cfg"

    @assert cfg.s_range[1] >= cfg.epoch_range[1] && cfg.s_range[2] <= cfg.epoch_range[2] "S range must be within the epoch range"
    @assert cfg.c_estimation_range[1] >= cfg.epoch_range[1] &&
            cfg.c_estimation_range[2] <= cfg.epoch_range[2] "C estimation range must be within the epoch range"

    n_channels = size(data, 1)

    ## data_preparation

    # Apply 20Hz low-pass filter to the data before running the RIDE algorithm, if enabled in the configuration
    # This is the original RIDE default, but can be disabled by the user if desired. According to Ouyang the filter is a bit arbitrary, but is used to reduce high frequency noise in the data before running the RIDE algorithm. We kept it here for consistency with the original RIDE implementation.
    # During the last iteration the original data is used.
    data, raw_data = filter_before(data, cfg)

    # the ERP and the components are post-processed relative to the unfiltered data
    data_epoched, evts_s, evts_r, evts, number_epochs =
        prepare_epoch_info(raw_data, evts, cfg)
    cfg = clip_r_range(cfg, evts_s, evts_r)
    raw_erp = mean(data_epoched, dims = 3)[:, :, 1]
    # like the original RIDE every epoch is 20 Hz filtered separately (and its mean removed if cfg.epoch_mean_removal)
    data = filter_epochs_before(data, raw_data, evts_s, cfg)
    interim_results = [Vector{RideResults}() for _ = 1:n_channels]
    ##

    ## initial C latency estimation, shared by all channels
    # (on the unfiltered data like the original RIDE, the estimation low-passes the data on its own)
    c_latencies_df = initial_peak_estimation(raw_data, evts_s, cfg)
    evts_c = build_c_evts_table(c_latencies_df, evts_s, cfg)
    ##

    ## initial erp calculation
    #calculate initial erp of S
    data_epoched_s, data_epoched_s_times =
        Unfold.epoch(data = data, tbl = evts_s, τ = cfg.s_range, sfreq = cfg.sfreq)
    n, data_epoched_s = Unfold.drop_missing_epochs(evts_s, data_epoched_s)
    s_erp = median(data_epoched_s, dims = 3)

    #calculate initial erp of R
    data_epoched_r, data_epoched_r_times =
        Unfold.epoch(data = data, tbl = evts_r, τ = cfg.r_range, sfreq = cfg.sfreq)
    n, data_epoched_r = Unfold.drop_missing_epochs(evts_r, data_epoched_r)
    r_erp = median(data_epoched_r, dims = 3)

    c_erp = zeros(n_channels, 1, 1)

    ## save interim results
    if cfg.save_interim_results
        save_interim_results!(
            interim_results,
            evts,
            raw_erp,
            s_erp[:, :, 1],
            r_erp[:, :, 1],
            c_erp[:, :, 1],
            c_latencies_df,
            cfg,
        )
    end

    # the initial estimate counts as history (like in the original RIDE)
    c_latencies_history = (prev = deepcopy(c_latencies_df), prev_prev = nothing)

    ## iteration start
    final_ranges = (s = cfg.s_range, r = cfg.r_range, c = c_range_adjusted(cfg.c_range))
    for iteration = 1:cfg.iteration_limit
        # the last iteration is the final pass, also if (almost) all latencies are fixed
        final = iteration == cfg.iteration_limit || latencies_converged(c_latencies_df)

        ## decompose data into S, R and C components using the current C latencies
        decomposed = [
            classic_decomposition(
                data[ch:ch, :],
                evts_s,
                evts_r,
                evts_c,
                cfg,
            ) for ch = 1:n_channels
        ]
        s_erp, r_erp, c_erp = [reduce(vcat, getindex.(decomposed, k)) for k = 1:3]
        ##

        if final
            ##final pass using the mean instead of median on the original (unfiltered) data
            if cfg.release_windows_in_final
                # the windows of the components are released (S and R over the whole epoch, C open to the end of the epoch)
                final_decomposition = [
                    classic_final_decomposition(
                        raw_data[ch:ch, :],
                        evts_s,
                        evts_r,
                        evts_c,
                        s_erp[ch:ch, :, :],
                        r_erp[ch:ch, :, :],
                        cfg,
                    ) for ch = 1:n_channels
                ]
                s_erp, r_erp, c_erp =
                    [reduce(vcat, getindex.(final_decomposition, k)) for k = 1:3]
                final_ranges = final_decomposition[1][4]
            else
                final_decomposition = [
                    classic_decomposition(
                        raw_data[ch:ch, :],
                        evts_s,
                        evts_r,
                        evts_c,
                        cfg;
                        start = (s_erp[ch:ch, :, :], r_erp[ch:ch, :, :]),
                        iterations = 1,
                        average = mean,
                        taper = false,
                    ) for ch = 1:n_channels
                ]
                s_erp, r_erp, c_erp =
                    [reduce(vcat, getindex.(final_decomposition, k)) for k = 1:3]
            end
            break
            ##
        end

        ## update C latencies via pattern matching
        #perform the pattern matching on the data with the S and R components subtracted
        data_subtracted_s_and_r = reduce(
            vcat,
            subtract_to_data(
                raw_data[ch:ch, :],
                [
                    (evts_s, s_erp[ch:ch, :, :], cfg.s_range),
                    (evts_r, r_erp[ch:ch, :, :], cfg.r_range),
                ],
                cfg.sfreq,
            ) for ch = 1:n_channels
        )
        ##

        ## update latencies and apply heuristics
        c_latencies_history = update_latencies_from_residue!(
            c_latencies_df,
            c_latencies_history,
            data_subtracted_s_and_r,
            c_erp[:, :, 1],
            evts_s,
            cfg,
        )
        evts_c = build_c_evts_table(c_latencies_df, evts_s, cfg)
        ##

        ## save interim results
        if cfg.save_interim_results
            save_interim_results!(
                interim_results,
                evts,
                raw_erp,
                s_erp[:, :, 1],
                r_erp[:, :, 1],
                c_erp[:, :, 1],
                c_latencies_df,
                cfg,
            )
        end
    end

    results = Vector{RideResults}()
    for ch = 1:n_channels
        r = create_results(
            evts,
            raw_erp[ch, :],
            s_erp[ch, :, 1],
            r_erp[ch, :, 1],
            c_erp[ch, :, 1],
            c_latencies_df,
            cfg;
            s_range = final_ranges.s,
            r_range = final_ranges.r,
            c_range = final_ranges.c,
            evts_c = evts_c,
            data_length = size(raw_data, 2),
        )
        r.interim_results = interim_results[ch]
        push!(results, r)
    end

    events_tbl = sort(vcat(evts, evts_c), [:latency]) # return final events table with C latencies added

    return results, events_tbl
end
