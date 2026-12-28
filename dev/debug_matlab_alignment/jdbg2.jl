using HDF5, DataFrames, DataFramesMeta, Statistics, Unfold, Random
countmap(v) = (d = Dict{eltype(v),Int}(); for x in v
    d[x] = get(d, x, 0) + 1
end; d)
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
data_all, evts, epochs = load_samp_face(file)
m = mread(joinpath(MD, "dbg_ch44.h5"))
data = data_all[44:44, :]
cfg = samp_face_config()
fdata, raw = R.filter_before(data, cfg)
_, evts_s, evts_r, _, _ = R.prepare_epoch_info(raw, evts, cfg)
cfg = R.clip_r_range(cfg, evts_s, evts_r)
cstart = R.c_nominal_start(cfg)
mc = m["it1"]["comp"]
mcur = m["it1"]["curves"]
ntr = size(mcur, 2)

clen = R.window_length(R.c_range_adjusted(cfg.c_range), cfg.sfreq)
cw = (cstart+1):min(550, cstart+clen)
rt_med = median(evts_r.latency .- evts_s.latency)
slen = R.window_length(cfg.s_range, cfg.sfreq);
rlen = R.window_length(cfg.r_range, cfg.sfreq)
r0 = 51 + round(Int, rt_med + cfg.r_range[1] * cfg.sfreq)
println("clen=$clen cw=$cw  r_range=$(cfg.r_range) r0=$r0  rt_med=$rt_med")
mS = reshape(mc[51:(51+slen-1), 1, 1], 1, :, 1)
mR = reshape(mc[r0:(r0+rlen-1), 1, 3], 1, :, 1)
mC = zeros(1, clen);
mC[1, 1:length(cw)] = mc[cw, 1, 2]
# is MATLAB's S/R nonzero outside the windows Julia uses?
println(
    "MATLAB S outside [51,301]: max ",
    maximum(abs.(mc[setdiff(1:550, 51:(51+slen-1)), 1, 1])),
    " ; R outside: ",
    maximum(abs.(mc[setdiff(1:550, r0:(r0+rlen-1)), 1, 3])),
    " ; C outside: ",
    maximum(abs.(mc[setdiff(1:550, cw), 1, 2])),
)
residue_m = R.subtract_to_data(
    raw,
    [(evts_s, mS, cfg.s_range), (evts_r, mR, cfg.r_range)],
    cfg.sfreq,
)
xc, _, onset = R.c_pattern_matching(residue_m, mC, evts_s, cfg)
println("onset = $onset, length = $(length(xc[1])), MATLAB curve length = $(size(mcur,1))")

# best alignment shift between curves
for sh = -1:2
    rr = [cor(xc[t][(2+sh):(399+sh)], mcur[:, t]) for t = 1:ntr]
    println("shift $sh: median curve r = ", round(median(rr), digits = 4))
end
# argmax positions
am_j = [argmax(xc[t][2:399]) for t = 1:ntr];
am_m = [argmax(mcur[:, t]) for t = 1:ntr]
println(
    "argmax diff (Julia - MATLAB) counts: ",
    sort(collect(countmap(am_j .- am_m)), by = x -> -x[2])[1:min(10, end)],
)
lat = vec(m["it1"]["lat_used"])
cj = [nearest(xc[t][2:399], lat[t] + 199) for t = 1:ntr]
cm = [nearest(mcur[:, t], lat[t] + 199) for t = 1:ntr]
ok = .!ismissing.(cj) .& .!ismissing.(cm)
println(
    "nearest-peak diff (Julia - MATLAB) counts: ",
    sort(collect(countmap(cj[ok] .- cm[ok])), by = x -> -x[2])[1:min(12, end)],
)
println(
    "number of peaks per curve: Julia median ",
    median(length.(peaks.(xc))),
    ", MATLAB ",
    median([length(peaks(mcur[:, t])) for t = 1:ntr]),
)
# write a few curves for inspection
h5open(joinpath(@__DIR__, "curves_it1.h5"), "w") do f
    f["julia"] = reduce(hcat, [x[2:399] for x in xc])
    f["matlab"] = mcur
    f["lat"] = lat
end
