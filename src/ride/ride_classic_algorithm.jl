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

    data_epoched, evts_s, evts_r, evts, number_epochs =
        prepare_epoch_info(data, evts, cfg)
    raw_erp = mean(data_epoched, dims = 3)[:, :, 1]
    interim_results = [Vector{RideResults}() for _ = 1:n_channels]
    ##

    ## initial C latency estimation, shared by all channels
    c_latencies_df = initial_peak_estimation(data, evts_s, cfg)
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

    c_latencies_df_prev_prev = nothing
    c_latencies_df_prev = nothing

    ## iteration start
    for i in range(1, cfg.iteration_limit)
        ## decompose data into S, R and C components using the current C latencies
        decomposed = [
            classic_decomposition(
                data[ch:ch, :],
                evts_s,
                evts_r,
                evts_c,
                s_erp[ch:ch, :, :],
                r_erp[ch:ch, :, :],
                cfg,
            ) for ch = 1:n_channels
        ]
        s_erp, r_erp, c_erp = [reduce(vcat, getindex.(decomposed, k)) for k = 1:3]
        ##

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
        if cfg.filtering[1] # TODO: Check if this is correct; also check for filter artefacts
            data_subtracted_s_and_r =
                mapslices(x -> dspfilter(x, 5, cfg.sfreq), data_subtracted_s_and_r; dims = 2)
        end
        data_epoched_subtracted_s_and_r, n = Unfold.epoch(
            data = data_subtracted_s_and_r,
            tbl = evts_s,
            τ = cfg.epoch_range,
            sfreq = cfg.sfreq,
        )

        @debug "Size before dropping missing epochs: " size(data_epoched_subtracted_s_and_r)

        n, data_epoched_subtracted_s_and_r =
            Unfold.drop_missing_epochs(evts_s, data_epoched_subtracted_s_and_r)

        @debug "Size after dropping missing epochs: " size(data_epoched_subtracted_s_and_r)

        data_epoched_subtracted_s_and_r = tukey_window(
            data_epoched_subtracted_s_and_r,
            cfg.epoch_range,
            cfg.tukey_window,
            cfg,
        )

        xcorr, m, onset = findxcorrpeak(data_epoched_subtracted_s_and_r, c_erp[:, :, 1])
        ##

        ## update latencies and apply heuristics
        update_c_latencies!(
            c_latencies_df,
            c_latencies_df_prev,
            c_latencies_df_prev_prev,
            xcorr,
            m,
            onset,
            cfg,
        )

        c_latencies_df_prev_prev = deepcopy(c_latencies_df_prev)
        c_latencies_df_prev = deepcopy(c_latencies_df)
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

    ##last iteration using the mean instead of median on the original (unfiltered) data
    decomposed = [
        classic_decomposition(
            raw_data[ch:ch, :],
            evts_s,
            evts_r,
            evts_c,
            s_erp[ch:ch, :, :],
            r_erp[ch:ch, :, :],
            cfg;
            iterations = 1,
            average = mean,
        ) for ch = 1:n_channels
    ]
    s_erp, r_erp, c_erp = [reduce(vcat, getindex.(decomposed, k)) for k = 1:3]
    ##

    results = Vector{RideResults}()
    for ch = 1:n_channels
        r = create_results(
            evts,
            raw_erp[ch, :],
            s_erp[ch, :, 1],
            r_erp[ch, :, 1],
            c_erp[ch, :, 1],
            c_latencies_df,
            cfg,
        )
        r.interim_results = interim_results[ch]
        push!(results, r)
    end

    events_tbl = sort(vcat(evts, evts_c), [:latency]) # return final events table with C latencies added

    return results, events_tbl
end
