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
