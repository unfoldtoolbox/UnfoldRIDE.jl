# Why did the UnfoldMode latency agreement with MATLAB drop with the full-epoch template?
# Variants of the C template used in the pattern matching, everything else as in ride_algorithm(UnfoldMode, ...)
using HDF5, DataFrames, DataFramesMeta, Statistics, Unfold, Random, DSP
const REPO = normpath(joinpath(@__DIR__, "..", ".."))
include(joinpath(REPO, "dev", "compare_with_matlab.jl"))
const R = UnfoldRIDE
const MD = joinpath(@__DIR__, "mdbg")
mread(f) = h5open(f) do h
    Dict(
        k => (
            h[k] isa HDF5.Group ? Dict(kk => read(h[k][kk]) for kk in keys(h[k])) :
            read(h[k])
        ) for k in keys(h)
    )
end
rel(x) = Float64.(x) .- median(x)
agree(j, m) = (
    j = rel(j);
    m = rel(m);
    "r = $(round(cor(j, m), digits = 3)), ±2 = $(round(100 * mean(abs.(j .- m) .<= 2), digits = 1)) %"
)

# the pattern matching before commit 6fab3bd (only the C window as kernel)
function old_pattern_matching(residue, c_erp, evts_s, cfg)
    epoched, _ =
        Unfold.epoch(data = residue, tbl = evts_s, τ = cfg.epoch_range, sfreq = cfg.sfreq)
    _, epoched = Unfold.drop_missing_epochs(evts_s, epoched)
    epoched = Float64.(epoched)
    nc, ns, ne = size(epoched)
    template = copy(c_erp)
    for c = 1:nc
        template[c, :] = R.lowpass_filter(template[c, :], cfg.xcorr_lowpass, cfg.sfreq)
        for e = 1:ne
            epoched[c, :, e] =
                R.lowpass_filter(epoched[c, :, e], cfg.xcorr_lowpass, cfg.sfreq)
        end
    end
    es = R.c_nominal_start(cfg)
    window = max(1, es+1):min(ns, es+size(template, 2))
    for c = 1:nc, e = 1:ne
        epoched[c, :, e] = R.detrend_linear(epoched[c, :, e], cfg.taper_fraction; window)
    end
    cf(x) = R.detrend_linear(
        R.lowpass_filter(x, cfg.xcorr_lowpass, cfg.sfreq),
        cfg.taper_fraction,
    )
    return R.findxcorrpeak(
        epoched,
        template;
        normalized = true,
        lags = R.c_search_range(cfg),
        curve_filter = cf,
        filter_lags = (es-ns÷2):(es+ns÷2),
    )
end
taper(c_erp, cfg) = c_erp .* tukey(size(c_erp, 2), 2 * cfg.taper_fraction)'
detrend_taper(c_erp, cfg) = reduce(
    vcat,
    (
        R.detrend_linear(c_erp[c, :], cfg.taper_fraction) .*
        tukey(size(c_erp, 2), 2 * cfg.taper_fraction)
    )' for c in axes(c_erp, 1)
)

variants = Dict(
    "old window kernel" => (res, c, e, cfg) -> old_pattern_matching(res, c, e, cfg),
    "full template (current)" =>
        (res, c, e, cfg) -> R.c_pattern_matching(res, c, e, cfg),
    "full template, C tapered" =>
        (res, c, e, cfg) -> R.c_pattern_matching(res, taper(c, cfg), e, cfg),
    "full template, C detrended+tapered" =>
        (res, c, e, cfg) -> R.c_pattern_matching(res, detrend_taper(c, cfg), e, cfg),
)
which = ["full template (current)", "full template, C detrended+tapered"]

file = joinpath(REPO, "dev", "data", "matlab_ride_samp_face.h5")
data, evts, _ = load_samp_face(file)
m = mread(joinpath(MD, "dbg_all.h5"))
cfg0 = samp_face_config()
fdata, raw = R.filter_before(data, cfg0)
_, evts_s, evts_r, evts2, _ = R.prepare_epoch_info(raw, evts, cfg0)
cfg = R.clip_r_range(cfg0, evts_s, evts_r)
cs = R.c_nominal_start(cfg)
lat0 = R.initial_peak_estimation(raw, evts_s, cfg)

for seed in (1, 2, 3, 4, 5), name in which
    global cfg = R.reconstruct(cfg, heuristic2_rng = MersenneTwister(seed))
    f = variants[name]
    lat = deepcopy(lat0)
    hist = (prev = deepcopy(lat), prev_prev = nothing)
    println("\n=== $name")
    for it = 1:3
        evts_c = R.build_c_evts_table(lat, evts_s, cfg)
        evts_with_c = sort(vcat(evts2, evts_c), [:latency])
        s_erp, r_erp, c_erp, residue, _ = R.unfold_decomposition(
            fdata,
            evts_with_c,
            cfg;
            fit_kwargs = (; show_progress = false),
            residue_data = raw,
        )
        if it == 1
            mc = m["it1"]["comp"]
            rc = [cor(c_erp[c, :][1:399], mc[(cs+1):(cs+399), c, 2]) for c = 1:65]
            edge = mean(abs.(c_erp[:, [1, end]])) / mean(maximum(abs.(c_erp), dims = 2))
            println(
                "it1 Unfold C vs MATLAB C (window): mean r ",
                round(mean(rc), digits = 3),
                "; |C| at window edges / peak |C| = ",
                round(edge, digits = 3),
            )
        end
        xc, maxima, onset = f(residue, c_erp, evts_s, cfg)
        npk = count(
            i ->
                !lat.fixed[i] && isempty([
                    k for k = 2:(length(xc[i])-1) if
                    xc[i][k] > xc[i][k-1] && xc[i][k] > xc[i][k+1]
                ]),
            eachindex(xc),
        )
        println("   trials without peak (random latency): $npk")
        R.update_c_latencies!(lat, hist.prev, hist.prev_prev, xc, maxima, onset, cfg)
        hist = (prev = deepcopy(lat), prev_prev = hist.prev)
        println(
            "after update $it: vs MATLAB latency used in iteration $(it+1): ",
            agree(lat.latency, vec(m["it$(it+1)"]["lat_used"])),
            "   fixed ",
            count(lat.fixed),
        )
    end
end
