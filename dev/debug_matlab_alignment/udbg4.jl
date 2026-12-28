# Why do UnfoldMode latencies differ from MATLAB? Everything at the first update, starting from MATLAB's initial
# latencies, so that only the decomposition (S/R -> residue, C -> template) differs.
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
peaks(x) = [i for i = 2:(length(x)-1) if x[i] > x[i-1] && x[i] > x[i+1]]
nearest(x, ref) = (p = peaks(x); isempty(p) ? missing : p[argmin(abs.(p .- ref))])

file = joinpath(REPO, "dev", "data", "matlab_ride_samp_face.h5")
data, evts, _ = load_samp_face(file)
m = mread(joinpath(MD, "dbg_all.h5"))
cfg0 = samp_face_config()
fdata, raw = R.filter_before(data, cfg0)
_, evts_s, evts_r, evts2, _ = R.prepare_epoch_info(raw, evts, cfg0)
cfg = R.clip_r_range(cfg0, evts_s, evts_r)
fdata_e = R.filter_epochs_before(fdata, raw, evts_s, cfg)
cs = R.c_nominal_start(cfg)
nch = 65
mlat = round.(Int, vec(m["it1"]["lat_used"]))
mc = m["it1"]["comp"]
mcand = vec(m["it1"]["cand_raw"]) .- 200 # MATLAB candidate lag (relative to the median latency)
lat = DataFrame(latency = mlat .+ cs, fixed = false)
evts_c = R.build_c_evts_table(lat, evts_s, cfg)
evts_with_c = sort(vcat(evts2, evts_c), [:latency])

slen = R.window_length(cfg.s_range, cfg.sfreq);
rlen = R.window_length(cfg.r_range, cfg.sfreq)
clen = R.window_length(R.c_range_adjusted(cfg.c_range), cfg.sfreq)
rt_med = median(evts_r.latency .- evts_s.latency)
r0 = 51 + round(Int, rt_med + cfg.r_range[1] * cfg.sfreq)
mS = permutedims(mc[51:(51+slen-1), :, 1]);
mR = permutedims(mc[r0:(r0+rlen-1), :, 3])
mC = zeros(nch, clen);
mC[:, 1:399] = permutedims(mc[(cs+1):(cs+399), :, 2])

residue_of(S, Rr) = reduce(
    vcat,
    R.subtract_to_data(
        raw[c:c, :],
        [
            (evts_s, reshape(S[c, :], 1, :, 1), cfg.s_range),
            (evts_r, reshape(Rr[c, :], 1, :, 1), cfg.r_range),
        ],
        cfg.sfreq,
    ) for c = 1:nch
)
compr(a, b) = round(mean(cor(a[c, :], b[c, :]) for c = 1:nch), digits = 3)
function evaluate(name, residue, template; S = nothing, Rr = nothing, C = nothing)
    xc, maxima, onset = R.c_pattern_matching(residue, template, evts_s, cfg)
    cand = [nearest(xc[t], mlat[t] + cs + onset) for t in eachindex(xc)]
    ok = .!ismissing.(cand)
    j = cand[ok] .- onset .- cs
    d = abs.(j .- mcand[ok])
    comps =
        isnothing(S) ? "" :
        "  S r $(compr(S, mS))  R r $(compr(Rr, mR))  C r $(compr(C[:, 1:399], mC[:, 1:399]))"
    println(
        rpad(name, 52),
        "cand ±2 ",
        rpad(string(round(100 * mean(d .<= 2), digits = 1)) * "%", 7),
        " r ",
        round(cor(j, mcand[ok]), digits = 3),
        "  no peak ",
        count(.!ok),
        comps,
    )
end

println("Reference: MATLAB S/R/C -> MATLAB residue + MATLAB template")
evaluate("MATLAB S, R, C", residue_of(mS, mR), mC)

println("\nClassic decomposition variants (bridge towards a least-squares fit)")
for (name, fd, avg, tp) in (
    ("classic: median, taper, epochwise filter", fdata_e, median, true),
    ("classic: median, taper, FIR filter", fdata, median, true),
    ("classic: mean, taper, epochwise", fdata_e, mean, true),
    ("classic: median, no taper, epochwise", fdata_e, median, false),
    ("classic: mean, no taper, FIR (~least squares)", fdata, mean, false),
)
    dec = [
        R.classic_decomposition(
            fd[c:c, :],
            evts_s,
            evts_r,
            evts_c,
            cfg;
            average = avg,
            taper = tp,
        ) for c = 1:nch
    ]
    S, Rr, C = [reduce(vcat, getindex.(dec, k))[:, :, 1] for k = 1:3]
    evaluate(name, residue_of(S, Rr), tp ? C : R.c_template_from_unfold(C, cfg); S, Rr, C)
end

println("\nUnfold decomposition")
for (name, fd) in
    (("unfold: FIR filter (current)", fdata), ("unfold: epochwise filter", fdata_e))
    S, Rr, C, residue, _ = R.unfold_decomposition(
        fd,
        evts_with_c,
        cfg;
        fit_kwargs = (; show_progress = false),
        residue_data = raw,
    )
    T = R.c_template_from_unfold(C, cfg)
    evaluate(name, residue, T; S, Rr, C)
    evaluate("  " * name * ", MATLAB template", residue, mC)
    evaluate("  " * name * ", MATLAB residue", residue_of(mS, mR), T)
    evaluate("  " * name * ", raw C template (no taper)", residue, C)
    println(
        "  edge |C| / peak |C|: ",
        round(mean(abs.(C[:, [1, end]])) / mean(maximum(abs.(C), dims = 2)), digits = 3),
        "   S at window end / peak: ",
        round(mean(abs.(S[:, end])) / mean(maximum(abs.(S), dims = 2)), digits = 3),
        "   R at window edges / peak: ",
        round(mean(abs.(Rr[:, [1, end]])) / mean(maximum(abs.(Rr), dims = 2)), digits = 3),
    )
end
