# (a) heuristic bookkeeping: feed MATLAB's curves/history into UnfoldRIDE.update_c_latencies!
# (b) scratch prototype (NOT in src): pattern matching with a full-epoch template, run the whole loop
using HDF5, DataFrames, DataFramesMeta, Statistics, Unfold, Random, FFTW
function filtering10(x, a, b)
    x = x .- mean(x)
    n = 10 * length(x)
    Y = fft(vcat(x, zeros(n - length(x))))
    H = zeros(ComplexF64, n)
    H[(a+1):(b+1)] = Y[(a+1):(b+1)]
    H[(n-b+1):(n-a+1)] = Y[(n-b+1):(n-a+1)]
    return real(ifft(H))[1:length(x)]
end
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
agree(name, j, m) = (
    j = rel(j);
    m = rel(m);
    println(
        rpad(name, 60),
        " r = ",
        round(cor(j, m), digits = 3),
        "  within±2 = ",
        round(100 * mean(abs.(j .- m) .<= 2), digits = 1),
        " %  exact = ",
        round(100 * mean(j .== m), digits = 1),
        " %",
    )
)
peaks(x) = [i for i = 2:(length(x)-1) if x[i] > x[i-1] && x[i] > x[i+1]]

file = joinpath(REPO, "dev", "data", "matlab_ride_samp_face.h5")
data_all, evts, epochs = load_samp_face(file)

for (label, chans, mfile) in (("ch44", 44:44, "dbg_ch44.h5"), ("all", 1:65, "dbg_all.h5"))
    println("\n################ $label")
    m = mread(joinpath(MD, mfile))
    cfg = samp_face_config()
    cstart = R.c_nominal_start(cfg)

    # ---------- (b) prototype: full-epoch template
    data = data_all[chans, :]
    fdata, raw = R.filter_before(data, cfg)
    _, evts_s, evts_r, _, _ = R.prepare_epoch_info(raw, evts, cfg)
    cfg = R.clip_r_range(cfg, evts_s, evts_r)
    nch = length(chans)
    fdata = zeros(size(raw))
    for s in evts_s.latency, c = 1:nch
        idx = (s-50):(s+499)
        fdata[c, idx] = filtering10(raw[c, idx], 1, 220)
    end

    function pattern_full(residue, c_erp)
        ep, _ = Unfold.epoch(
            data = residue,
            tbl = evts_s,
            τ = cfg.epoch_range,
            sfreq = cfg.sfreq,
        )
        _, ep = Unfold.drop_missing_epochs(evts_s, ep)
        nc, ns, ne = size(ep)
        tmpl = zeros(nc, ns)
        w = (cstart+1):min(ns, cstart+size(c_erp, 2))
        tmpl[:, w] = c_erp[:, 1:length(w)]
        for c = 1:nc
            tmpl[c, :] = R.lowpass_filter(tmpl[c, :], cfg.xcorr_lowpass, cfg.sfreq)
            for e = 1:ne
                ep[c, :, e] = R.lowpass_filter(ep[c, :, e], cfg.xcorr_lowpass, cfg.sfreq)
            end
        end
        win = (cstart+1):min(ns, cstart+size(c_erp, 2))
        for c = 1:nc, e = 1:ne
            ep[c, :, e] = R.detrend_linear(ep[c, :, e], cfg.taper_fraction; window = win)
        end
        cf(x) = R.detrend_linear(
            R.lowpass_filter(x, cfg.xcorr_lowpass, cfg.sfreq),
            cfg.taper_fraction,
        )
        sr = R.c_search_range(cfg)
        xc, maxima, onset = R.findxcorrpeak(
            ep,
            tmpl;
            normalized = true,
            lags = (first(sr)-cstart):(last(sr)-cstart),
            curve_filter = cf,
            filter_lags = (-(ns÷2)):(ns÷2),
        )
        return xc, maxima .+ cstart, onset - cstart
    end

    lat = R.initial_peak_estimation(raw, evts_s, cfg)
    hist = (prev = deepcopy(lat), prev_prev = nothing)
    used = [copy(lat.latency)]
    for it = 1:3
        evts_c = R.build_c_evts_table(lat, evts_s, cfg)
        dec = [
            R.classic_decomposition(fdata[c:c, :], evts_s, evts_r, evts_c, cfg) for
            c = 1:nch
        ]
        s_erp, r_erp, c_erp = [reduce(vcat, getindex.(dec, k)) for k = 1:3]
        residue = reduce(
            vcat,
            R.subtract_to_data(
                raw[c:c, :],
                [
                    (evts_s, s_erp[c:c, :, :], cfg.s_range),
                    (evts_r, r_erp[c:c, :, :], cfg.r_range),
                ],
                cfg.sfreq,
            ) for c = 1:nch
        )
        xc, maxima, onset = pattern_full(residue, c_erp[:, :, 1])
        if it == 1
            mcur = m["it1"]["curves"]
            println(
                "(b) it1 curve r vs MATLAB (prototype): median ",
                round(
                    median([cor(xc[t][2:399], mcur[:, t]) for t in eachindex(xc)]),
                    digits = 4,
                ),
            )
        end
        R.update_c_latencies!(lat, hist.prev, hist.prev_prev, xc, maxima, onset, cfg)
        hist = (prev = deepcopy(lat), prev_prev = hist.prev)
        push!(used, copy(lat.latency))
        println(
            "    it$it fixed: prototype ",
            count(lat.fixed),
            "  MATLAB ",
            count(m["it$it"]["l_change"] .== 0),
        )
    end
    for it = 1:4
        agree(
            "(b) prototype: latency used in iteration $it",
            used[it],
            vec(m["it$it"]["lat_used"]),
        )
    end
    agree(
        "(b) prototype: final vs MATLAB reported latency_c",
        used[4],
        vec(m["latency_c"]) ./ 2,
    )
end
