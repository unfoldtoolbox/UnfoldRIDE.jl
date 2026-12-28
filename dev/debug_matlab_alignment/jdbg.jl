using HDF5, DataFrames, DataFramesMeta, Statistics, Unfold, Random
const REPO = normpath(joinpath(@__DIR__, "..", ".."))
include(joinpath(REPO, "dev", "compare_with_matlab.jl"))
const R = UnfoldRIDE
const MD = joinpath(@__DIR__, "mdbg")

rel(x) = Float64.(x) .- median(x)
function agree(name, j, m)
    j = rel(j)
    m = rel(m)
    println(
        rpad(name, 48),
        " r = ",
        round(cor(j, m), digits = 3),
        "  within±2 = ",
        round(100 * mean(abs.(j .- m) .<= 2), digits = 1),
        " %",
        "  exact = ",
        round(100 * mean(j .== m), digits = 1),
        " %",
    )
end

mread(f) = h5open(f) do h
    Dict(
        k => (
            h[k] isa HDF5.Group ? Dict(kk => read(h[k][kk]) for kk in keys(h[k])) :
            read(h[k])
        ) for k in keys(h)
    )
end

file = joinpath(REPO, "dev", "data", "matlab_ride_samp_face.h5")
data_all, evts, epochs = load_samp_face(file)

for (label, chans, mfile) in (("ch44", 44:44, "dbg_ch44.h5"), ("all", 1:65, "dbg_all.h5"))
    println("\n################ $label")
    m = mread(joinpath(MD, mfile))
    data = data_all[chans, :]
    cfg = samp_face_config()
    fdata, raw = R.filter_before(data, cfg)
    _, evts_s, evts_r, evts2, _ = R.prepare_epoch_info(raw, evts, cfg)
    cfg = R.clip_r_range(cfg, evts_s, evts_r)
    nch = length(chans)

    # ---- Julia run, iteration by iteration (mirrors ride_classic)
    lat = R.initial_peak_estimation(raw, evts_s, cfg)
    hist = (prev = deepcopy(lat), prev_prev = nothing)
    jl_used = [copy(lat.latency)]
    for it = 1:3
        evts_c = R.build_c_evts_table(lat, evts_s, cfg)
        dec = [
            R.classic_decomposition(fdata[c:c, :], evts_s, evts_r, evts_c, cfg) for
            c = 1:nch
        ]
        s_erp, r_erp, c_erp = [reduce(vcat, getindex.(dec, k)) for k = 1:3]
        mc = m["it$it"]["comp"] # samples x channels x 3 (s,c,r)
        # compare the C window of the components (MATLAB in epoch coords at median latency)
        cstart = R.c_nominal_start(cfg)
        cw = (cstart+1):(cstart+size(c_erp, 2))
        cw = cw[cw .<= 550]
        rc = [cor(vec(c_erp[c, 1:length(cw), 1]), mc[cw, c, 2]) for c = 1:nch]
        rs = [cor(vec(s_erp[c, :, 1]), mc[51:(51+size(s_erp, 2)-1), c, 1]) for c = 1:nch]
        println(
            "it$it decomposition  C r(mean,min) = ",
            round(mean(rc), digits = 3),
            ", ",
            round(minimum(rc), digits = 3),
            "   S r = ",
            round(mean(rs), digits = 3),
        )

        # Julia xcorr on Julia components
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
        xc, maxima, onset = R.c_pattern_matching(residue, c_erp[:, :, 1], evts_s, cfg)
        # MATLAB curves: 401 lags centred on median latency; Julia: lags c_search_range (nominal ±200)
        mcur = m["it$it"]["curves"]
        cc = [cor(xc[t][2:399], mcur[:, t]) for t in eachindex(xc)]
        println(
            "it$it curves Julia-vs-MATLAB: median r = ",
            round(median(cc), digits = 3),
            ", 10% quantile = ",
            round(quantile(cc, 0.1), digits = 3),
        )

        # same xcorr, but on MATLAB's components (isolates the pattern matching)
        mS = permutedims(mc[51:(51+size(s_erp, 2)-1), :, 1])
        rt_med = median(evts_r.latency .- evts_s.latency)
        r0 = 51 + round(Int, rt_med + cfg.r_range[1] * cfg.sfreq)
        mR = permutedims(mc[r0:(r0+size(r_erp, 2)-1), :, 3])
        mC = zeros(nch, size(c_erp, 2))
        mC[:, 1:length(cw)] = permutedims(mc[cw, :, 2])
        residue_m = reduce(
            vcat,
            R.subtract_to_data(
                raw[c:c, :],
                [
                    (evts_s, reshape(mS[c, :], 1, :, 1), cfg.s_range),
                    (evts_r, reshape(mR[c, :], 1, :, 1), cfg.r_range),
                ],
                cfg.sfreq,
            ) for c = 1:nch
        )
        xcm, _, _ = R.c_pattern_matching(residue_m, mC, evts_s, cfg)
        ccm = [cor(xcm[t][2:399], mcur[:, t]) for t in eachindex(xcm)]
        println(
            "it$it curves (MATLAB comps, Julia xcorr) vs MATLAB: median r = ",
            round(median(ccm), digits = 3),
            ", 10% q = ",
            round(quantile(ccm, 0.1), digits = 3),
        )
        # nearest peak to current latency on both
        function nearest(curves, cur, on)
            map(eachindex(curves)) do t
                x = curves[t]
                pk = [i for i = 2:(length(x)-1) if x[i] > x[i-1] && x[i] > x[i+1]]
                isempty(pk) ? missing : pk[argmin(abs.(pk .- (cur[t] + on)))] - on
            end
        end
        mlat_used = m["it$it"]["lat_used"]
        mon = 200 # MATLAB: index = rel lag + 200 (nearest_latency is called with lat+199)
        cand_m = nearest([mcur[:, t] for t = 1:size(mcur, 2)], mlat_used .- 1, mon)
        cand_jm = nearest(xcm, mlat_used .+ cstart, onset)  # Julia curve, MATLAB start latency
        ok = .!ismissing.(cand_m) .& .!ismissing.(cand_jm)
        d = abs.((cand_jm[ok] .- cstart) .- cand_m[ok])
        println(
            "it$it nearest-peak candidates, MATLAB comps+latency, Julia xcorr vs MATLAB: exact ",
            round(100 * mean(d .== 0), digits = 1),
            "%, within±2 ",
            round(100 * mean(d .<= 2), digits = 1),
            "%  (n = $(count(ok)))",
        )
        mraw = vec(m["it$it"]["cand_raw"]) .- mon
        println(
            "    check: my MATLAB-curve nearest vs dumped cand_raw: ",
            round(100 * mean(skipmissing(cand_m .== mraw)), digits = 1),
            "% equal",
        )

        hist = R.update_latencies_from_residue!(
            lat,
            hist,
            residue,
            c_erp[:, :, 1],
            evts_s,
            cfg,
        )
        push!(jl_used, copy(lat.latency))
        println(
            "   fixed: Julia ",
            count(lat.fixed),
            "   MATLAB l_change==0: ",
            count(m["it$it"]["l_change"] .== 0),
            "  c_change==0: ",
            count(m["it$it"]["c_change"] .== 0),
        )
    end
    for it = 1:4
        agree(
            "latency used in iteration $it (Julia vs MATLAB)",
            jl_used[it],
            vec(m["it$it"]["lat_used"]),
        )
    end
    println(
        "MATLAB latency spread (std, samples) per iteration: ",
        [round(std(m["it$it"]["lat_used"]), digits = 1) for it = 1:4],
    )
    println("Julia  latency spread: ", [round(std(j), digits = 1) for j in jl_used])
end
