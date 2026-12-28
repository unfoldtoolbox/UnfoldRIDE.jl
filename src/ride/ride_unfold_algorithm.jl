ride_algorithm(
    Modus::Type{UnfoldMode},
    data::Array{Float64},
    evts,
    cfg::RideConfig;
    kwargs...,
) = ride_algorithm(Modus, reshape(data, (1, :)), evts, cfg; kwargs...)

function ride_algorithm(
    Modus::Type{UnfoldMode},
    data::Array{Float64,2},
    evts,
    cfg::RideConfig;
    kwargs...,
)
    @debug "Running RIDE algorithm with cfg: $cfg"
    @assert cfg.s_range[1] >= cfg.epoch_range[1] && cfg.s_range[2] <= cfg.epoch_range[2] "S range must be within the epoch range"
    @assert cfg.c_estimation_range[1] >= cfg.epoch_range[1] &&
            cfg.c_estimation_range[2] <= cfg.epoch_range[2] "C estimation range must be within the epoch range"

    # Check kwargs
    fit_keys = (
        :fit,
        :contrasts,
        :eventcolumn,
        :solver,
        :show_progress,
        :eventfields,
        :show_warnings,
    )
    fit_kwargs = (; (k => v for (k, v) in pairs(kwargs) if k ∈ fit_keys)...)

    ## data_preparation
    interim_results = Vector{Vector}()
    for i in axes(data, 1)
        push!(interim_results, Vector{RideResults}())
    end

    # Apply 20Hz low-pass filter to the data before running the RIDE algorithm, if enabled in the configuration
    # This is the original RIDE default, but can be disabled by the user if desired. According to Ouyang the filter is a bit arbitrary, but is used to reduce high frequency noise in the data before running the RIDE algorithm. We kept it here for consistency with the original RIDE implementation.
    # During the last iteration the original data is used.
    data, raw_data = filter_before(data, cfg)

    # the ERP and the components are post-processed relative to the unfiltered data
    data_epoched, evts_s, evts_r, evts, number_epochs =
        prepare_epoch_info(raw_data, evts, cfg)
    cfg = clip_r_range(cfg, evts_s, evts_r)
    raw_erp = mean(data_epoched, dims = 3)[:, :, 1]
    ##

    ## initial C latency estimation, the same as in ClassicMode
    # (on the unfiltered data like the original RIDE, the estimation low-passes the data on its own)
    c_latencies_df = initial_peak_estimation(raw_data, evts_s, cfg)
    evts_c = build_c_evts_table(c_latencies_df, evts_s, cfg)
    c_latencies_history = (prev = deepcopy(c_latencies_df), prev_prev = nothing)
    ##

    ## iteration start
    s_erp, r_erp, c_erp, model = nothing, nothing, nothing, nothing
    for iteration = 1:cfg.iteration_limit
        # the last iteration is the final pass, also if (almost) all latencies are fixed
        final = iteration == cfg.iteration_limit || latencies_converged(c_latencies_df)
        evts_with_c = sort(vcat(evts, evts_c), [:latency])

        if final
            # Do a last model fit with the final C latencies to get the final S, R and C ERPs on the original data;
            # this one should always be done without the robust solver
            final_fit_keys = (
                :fit,
                :contrasts,
                :eventcolumn,
                :show_progress,
                :eventfields,
                :show_warnings,
            )
            final_fit_kwargs =
                (; (k => v for (k, v) in pairs(kwargs) if k ∈ final_fit_keys)...)
            @debug "Running final model fit with final C latencies"
            @debug final_fit_kwargs
            s_erp, r_erp, c_erp, _, model = unfold_decomposition(
                raw_data,
                evts_with_c,
                cfg;
                fit_kwargs = final_fit_kwargs,
            )
            break
        end

        ## decompose data into S, R and C components using the current C latencies
        s_erp, r_erp, c_erp, residue, model = unfold_decomposition(
            data,
            evts_with_c,
            cfg;
            fit_kwargs = fit_kwargs,
            residue_data = raw_data,
        )
        ##

        ## update C latencies via pattern matching and apply heuristics (the same as in ClassicMode)
        # the template is detrended and tapered like the C component of ClassicMode
        c_latencies_history = update_latencies_from_residue!(
            c_latencies_df,
            c_latencies_history,
            residue,
            c_template_from_unfold(c_erp, cfg),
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
                s_erp,
                r_erp,
                c_erp,
                c_latencies_df,
                cfg,
            )
        end
    end

    results = Vector{RideResults}()
    for i in axes(data, 1)
        r = create_results(
            evts,
            raw_erp[i, :],
            s_erp[i, :],
            r_erp[i, :],
            c_erp[i, :],
            c_latencies_df,
            cfg;
            evts_c = evts_c,
            data_length = size(raw_data, 2),
        )
        r.interim_results = interim_results[i]
        push!(results, r)
    end

    events_tbl = sort(vcat(evts, evts_c), [:latency]) # return final events table with C latencies added
    return results, events_tbl, model # Return both the full results and the final model
end
