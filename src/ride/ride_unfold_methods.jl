"""
    unfold_pattern_matching(data_residuals_continous, c_erp, evts, cfg)

Cross correlate the C component with the (S and R free) residue of all channels.

# Arguments
- `data_residuals_continous::Matrix{Float64}`: Continuous residue of shape (channels, samples).
- `c_erp::Matrix{Float64}`: C component of shape (channels, samples).
- `evts`: Event table, S events are used to epoch the residue.
- `cfg::RideConfig`: Configuration for the RIDE algorithm.

# Returns
- `xc`, `maxima`, `onset`: see [`findxcorrpeak`](@ref).
"""
function unfold_pattern_matching(
    data_residuals_continous::Matrix{Float64},
    c_erp::Matrix{Float64},
    evts,
    cfg,
)
    #epoch residue
    evts_s = @subset(evts, :event .== 'S')
    data_residuals_epoched, times = Unfold.epoch(
        data = data_residuals_continous,
        tbl = evts_s,
        τ = cfg.epoch_range,
        sfreq = cfg.sfreq,
    )
    n, data_residuals_epoched = Unfold.drop_missing_epochs(evts_s, data_residuals_epoched)

    data_residuals_epoched =
        tukey_window(data_residuals_epoched, cfg.epoch_range, cfg.tukey_window, cfg)

    return findxcorrpeak(data_residuals_epoched, c_erp)
end

"""
    unfold_decomposition(data, evts_with_c, cfg; fit_kwargs, residue_data = data)

Fit the S, R and C components with an Unfold model on `data` (channels, samples).

# Keyword arguments
- `fit_kwargs`: keyword arguments passed to `fit`.
- `residue_data = data`: The data the returned residue is calculated from (this residue is the residue of S and R
  only, C is not subtracted). The residue is used for the C latency estimation, which uses the unfiltered data like
  the original RIDE; the model itself is fitted on `data`.

# Returns
- `s_erp`, `r_erp`, `c_erp`, `residue`, `model`
"""
function unfold_decomposition(data, evts_with_c, cfg; fit_kwargs, residue_data = data)
    #unfold deconvolution; TODO: make the fit more general, i.e. let the user provide the model structure
    m = fit(
        UnfoldModel,
        [
            'S' => (cfg.formulas[1], firbasis(cfg.s_range, cfg.sfreq, "")), # TODO: Let user supply bfdict
            'R' => (cfg.formulas[2], firbasis(cfg.r_range, cfg.sfreq, "")),
            'C' => (
                cfg.formulas[3],
                firbasis(c_range_adjusted(cfg.c_range), cfg.sfreq, ""),
            ),
        ],
        evts_with_c,
        data;
        fit_kwargs...
    )
    c_table = coeftable(m)
    erps = extract_erps_from_coeftable(c_table, size(data, 1), ['S', 'R', 'C'])
    s_erp = erps['S']
    r_erp = erps['R']
    c_erp = erps['C']

    yhat = predict(m, exclude_basis = 'C', overlap = true)
    y = residue_data
    residuals_without_SR = Unfold._residuals(UnfoldModel, yhat, y)

    return s_erp, r_erp, c_erp, residuals_without_SR, m
end
