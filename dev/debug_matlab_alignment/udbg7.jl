# Prototype (scratch only): deconvolution with per-trial trend regressors (offset + slope of every trial within every
# component window), the least-squares analogue of RIDE's per-trial detrending.
using HDF5,
    DataFrames, DataFramesMeta, Statistics, Unfold, Random, DSP, SparseArrays, LinearAlgebra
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
rel(x) = Float64.(x) .- median(x)
agree(j, m) = (
    j = rel(j);
    m = rel(m);
    "r = $(round(cor(j, m), digits = 3)), ±2 = $(round(100 * mean(abs.(j .- m) .<= 2), digits = 1)) %"
)

file = joinpath(REPO, "dev", "data", "matlab_ride_samp_face.h5")
data, evts, _ = load_samp_face(file)
m = mread(joinpath(MD, "dbg_all.h5"))
cfg0 = samp_face_config()
fdata, raw = R.filter_before(data, cfg0)
_, evts_s, evts_r, evts2, _ = R.prepare_epoch_info(raw, evts, cfg0)
cfg = R.clip_r_range(cfg0, evts_s, evts_r)
cs = R.c_nominal_start(cfg)
nch, ns = size(data)
mlat = round.(Int, vec(m["it1"]["lat_used"]))
mc = m["it1"]["comp"]
mcand = vec(m["it1"]["cand_raw"]) .- 200
offsets(range) = round(Int, range[1]*cfg.sfreq):round(Int, range[2]*cfg.sfreq)
ranges = [cfg.s_range, cfg.r_range, R.c_range_adjusted(cfg.c_range)]

"""Least-squares deconvolution of S, R, C (FIR) on `y` (channels, samples); with `nuisance`, every trial gets an
offset and a slope column within each component window (ridge `λ` on these columns only, since their sum is
collinear with the FIR columns)."""
function deconvolve(y, evts_list; nuisance = true, λ = 1e-3, taper = false)
    weights = Vector{Vector{Float64}}()
    I = Int[]
    J = Int[]
    V = Float64[]
    col = 0
    fir_cols = UnitRange{Int}[]
    for (ev, rg) in zip(evts_list, ranges)
        o = offsets(rg)
        w = taper ? tukey(length(o), 2 * cfg.taper_fraction) : ones(length(o))
        for lat in ev.latency, (k, off) in enumerate(o)
            row = lat + off
            1 <= row <= ns || continue
            push!(I, row)
            push!(J, col + k)
            push!(V, w[k])
        end
        push!(fir_cols, (col+1):(col+length(o)))
        push!(weights, w)
        col += length(o)
    end
    nfir = col
    if nuisance
        for (ev, rg) in zip(evts_list, ranges)
            o = offsets(rg)
            ramp = range(-1, 1, length = length(o))
            for lat in ev.latency
                for (k, off) in enumerate(o)
                    row = lat + off
                    1 <= row <= ns || continue
                    push!(I, row)
                    push!(J, col + 1)
                    push!(V, 1.0)
                    push!(I, row)
                    push!(J, col + 2)
                    push!(V, ramp[k])
                end
                col += 2
            end
        end
    end
    X = sparse(I, J, V, ns, col)
    XtX = Matrix(X' * X)
    for j = (nfir+1):col
        XtX[j, j] += λ * XtX[j, j]
    end
    B = cholesky(Symmetric(XtX + 1e-10 * LinearAlgebra.I)) \ Matrix(X' * permutedims(y))  # cols x channels
    return [permutedims(B[c, :] .* w) for (c, w) in zip(fir_cols, weights)]
end

dt(X) = R.c_template_from_unfold(X, cfg)
slen = length(offsets(cfg.s_range));
rlen = length(offsets(cfg.r_range))
rt_med = median(evts_r.latency .- evts_s.latency)
r0 = 51 + round(Int, rt_med + cfg.r_range[1] * cfg.sfreq)
mS = permutedims(mc[51:(51+slen-1), :, 1]);
mR = permutedims(mc[r0:(r0+rlen-1), :, 3]);
mC = permutedims(mc[(cs+1):(cs+399), :, 2])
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
compr(a, b) = round(mean(cor(a[c, 1:size(b, 2)], b[c, :]) for c = 1:nch), digits = 3)
function evaluate(name, S, Rr, C)
    xc, _, onset = R.c_pattern_matching(residue_of(S, Rr), C, evts_s, cfg)
    cand = [nearest(xc[t], mlat[t] + cs + onset) for t in eachindex(xc)]
    ok = .!ismissing.(cand)
    j = cand[ok] .- onset .- cs
    d = abs.(j .- mcand[ok])
    println(
        rpad(name, 50),
        "cand ±2 ",
        rpad(string(round(100 * mean(d .<= 2), digits = 1)) * "%", 7),
        " r ",
        round(cor(j, mcand[ok]), digits = 3),
        "  S r ",
        compr(S, mS),
        "  R r ",
        compr(Rr, mR),
        "  C r ",
        compr(C, mC),
    )
end

dtr(X) = reduce(
    vcat,
    permutedims(R.detrend_linear(X[c, :], cfg.taper_fraction)) for c in axes(X, 1)
)  # detrend only

lat = DataFrame(latency = mlat .+ cs, fixed = false)
evts_c = R.build_c_evts_table(lat, evts_s, cfg)
fdata_e = R.filter_epochs_before(fdata, raw, evts_s, cfg)
ev3 = [evts_s, evts_r, evts_c]
println("First update, starting from MATLAB's initial latencies")
S, Rr, C = deconvolve(fdata, ev3; nuisance = false)
evaluate("plain basis (= UnfoldMode)", S, Rr, dt(C))
S, Rr, C = deconvolve(fdata, ev3; nuisance = false, taper = true)
evaluate("tapered basis", S, Rr, C)
evaluate("tapered basis, C template detr.+tapered", S, Rr, dt(C))
evaluate("tapered basis, S/R/C detrended afterwards", dtr(S), dtr(Rr), dt(C))
S, Rr, C = deconvolve(fdata, ev3; nuisance = true, taper = true)
evaluate("tapered basis + trend regressors", S, Rr, dt(C))
evaluate("tapered basis + trend regr., S/R detrended", dtr(S), dtr(Rr), dt(C))
S, Rr, C = deconvolve(fdata_e, ev3; nuisance = false, taper = true)
evaluate("tapered basis, epochwise filter", S, Rr, dt(C))
S, Rr, C = deconvolve(fdata_e, ev3; nuisance = true, taper = true)
evaluate("tapered basis + trend regr., epochwise", S, Rr, dt(C))
evaluate("tapered + trend regr., epochwise, S/R detr.", dtr(S), dtr(Rr), dt(C))

function full_loop(name, decomp)
    l = R.initial_peak_estimation(raw, evts_s, cfg)
    hist = (prev = deepcopy(l), prev_prev = nothing)
    c = R.reconstruct(cfg, heuristic2_rng = MersenneTwister(1))
    for it = 1:3
        ec = R.build_c_evts_table(l, evts_s, c)
        S, Rr, C = decomp(ec)
        xc, maxima, onset = R.c_pattern_matching(residue_of(S, Rr), C, evts_s, c)
        R.update_c_latencies!(l, hist.prev, hist.prev_prev, xc, maxima, onset, c)
        hist = (prev = deepcopy(l), prev_prev = hist.prev)
        it == 3 && println(
            rpad("  $name", 52),
            "after update 3: ",
            agree(l.latency, vec(m["it4"]["lat_used"])),
            "  fixed ",
            count(l.fixed),
        )
    end
end
println("\nFull loop (3 updates) vs MATLAB")
full_loop(
    "plain basis (= UnfoldMode)",
    ec -> (
        (S, Rr, C) = deconvolve(fdata, [evts_s, evts_r, ec]; nuisance = false);
        (S, Rr, dt(C))
    ),
)
full_loop(
    "tapered basis",
    ec -> (
        (S, Rr, C) = deconvolve(
            fdata,
            [evts_s, evts_r, ec];
            nuisance = false,
            taper = true,
        );
        (S, Rr, dt(C))
    ),
)
full_loop(
    "tapered basis, S/R detrended",
    ec -> (
        (S, Rr, C) = deconvolve(
            fdata,
            [evts_s, evts_r, ec];
            nuisance = false,
            taper = true,
        );
        (dtr(S), dtr(Rr), dt(C))
    ),
)
full_loop(
    "tapered basis + trend regressors",
    ec -> (
        (S, Rr, C) = deconvolve(fdata, [evts_s, evts_r, ec]; taper = true);
        (S, Rr, dt(C))
    ),
)
full_loop(
    "tapered + trend regr., S/R detrended",
    ec -> (
        (S, Rr, C) = deconvolve(fdata, [evts_s, evts_r, ec]; taper = true);
        (dtr(S), dtr(Rr), dt(C))
    ),
)
