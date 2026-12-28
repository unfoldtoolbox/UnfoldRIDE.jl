# remaining differences: random (no-peak) trials and the 20 Hz pre-filter of the decomposition
using HDF5, DataFrames, DataFramesMeta, Statistics, Unfold, Random, FFTW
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
function filtering10(x, a, b)
    x = x .- mean(x)
    n = 10 * length(x)
    Y = fft(vcat(x, zeros(n - length(x))))
    H = zeros(ComplexF64, n)
    H[(a+1):(b+1)] = Y[(a+1):(b+1)]
    H[(n-b+1):(n-a+1)] = Y[(n-b+1):(n-a+1)]
    return real(ifft(H))[1:length(x)]
end

file = joinpath(REPO, "dev", "data", "matlab_ride_samp_face.h5")
data_all, evts, epochs = load_samp_face(file)
for (label, mfile) in (("ch44", "dbg_ch44.h5"), ("all", "dbg_all.h5"))
    m = mread(joinpath(MD, mfile))
    println(
        "$label: MATLAB trials without x-corr peak (random latency) per update: ",
        [count(m["it$it"]["no_p"] .== 0) for it = 1:3],
        " of ",
        length(m["it1"]["no_p"]),
    )
end

# decomposition with MATLAB's initial latencies, all channels; Julia 20 Hz FIR vs MATLAB-style per-epoch FFT filter
m = mread(joinpath(MD, "dbg_all.h5"))
cfg = samp_face_config()
fdata, raw = R.filter_before(data_all, cfg)
_, evts_s, evts_r, _, _ = R.prepare_epoch_info(raw, evts, cfg)
cfg = R.clip_r_range(cfg, evts_s, evts_r)
cstart = R.c_nominal_start(cfg)
lat = DataFrame(latency = round.(Int, vec(m["it1"]["lat_used"])) .+ cstart, fixed = false)
evts_c = R.build_c_evts_table(lat, evts_s, cfg)
# MATLAB-style filtered continuous data: every epoch filtered on its own (removes the epoch mean), gaps stay zero
fdata_m = zeros(size(raw))
for (t, s) in enumerate(evts_s.latency), c = 1:65
    idx = (s-50):(s+499)
    fdata_m[c, idx] = filtering10(raw[c, idx], 1, 220)
end
mc = m["it1"]["comp"]
for (name, fd) in (
    ("Julia FIR 20 Hz (continuous)", fdata),
    ("per-epoch FFT 20 Hz, mean removed (MATLAB)", fdata_m),
)
    dec = [R.classic_decomposition(fd[c:c, :], evts_s, evts_r, evts_c, cfg) for c = 1:65]
    s_erp, r_erp, c_erp = [reduce(vcat, getindex.(dec, k)) for k = 1:3]
    cw = (cstart+1):(cstart+401)
    rc = [cor(vec(c_erp[c, 1:length(cw), 1]), mc[cw, c, 2]) for c = 1:65]
    rs = [cor(vec(s_erp[c, :, 1]), mc[51:(51+size(s_erp, 2)-1), c, 1]) for c = 1:65]
    println(
        rpad(name, 46),
        " C r mean ",
        round(mean(rc), digits = 4),
        " min ",
        round(minimum(rc), digits = 3),
        " | S r mean ",
        round(mean(rs), digits = 4),
        " min ",
        round(minimum(rs), digits = 3),
    )
end
