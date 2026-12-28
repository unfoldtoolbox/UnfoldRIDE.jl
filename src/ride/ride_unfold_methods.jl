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
        fit_kwargs...,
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

"""
    c_template_from_unfold(c_erp::Matrix{Float64}, cfg::RideConfig)

Prepare the C component of the Unfold deconvolution as template for the C latency estimation: every channel is linearly
detrended over its window and tapered with a Tukey window (`alpha = 2 * cfg.taper_fraction`), like the C template of
ClassicMode and the original RIDE. The deconvolution itself does not detrend or taper, so its C component usually does not
go to zero at the edges of its window; in the full-epoch template of the cross-correlation these edges would act as steps.
Returns `c_erp` unchanged if `cfg.taper_fraction` is 0. Only the template is changed, not the returned C component.

# Arguments
- `c_erp::Matrix{Float64}`: C component of shape (channels, samples).
- `cfg::RideConfig`: Configuration for the RIDE algorithm.

# Returns
- The detrended and tapered C component, shape (channels, samples).
"""
function c_template_from_unfold(c_erp::Matrix{Float64}, cfg::RideConfig)
    cfg.taper_fraction > 0 || return c_erp
    taper = tukey(size(c_erp, 2), 2 * cfg.taper_fraction)
    template = similar(c_erp)
    for c in axes(c_erp, 1)
        template[c, :] = detrend_linear(c_erp[c, :], cfg.taper_fraction) .* taper
    end
    return template
end
