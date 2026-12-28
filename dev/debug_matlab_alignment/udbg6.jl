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
function deconvolve(y, evts_list; nuisance = true, λ = 1e-3)
    I = Int[]
    J = Int[]
    V = Float64[]
    col = 0
    fir_cols = UnitRange{Int}[]
    for (ev, rg) in zip(evts_list, ranges)
        o = offsets(rg)
        for lat in ev.latency, (k, off) in enumerate(o)
            row = lat + off
            1 <= row <= ns || continue
            push!(I, row)
            push!(J, col + k)
            push!(V, 1.0)
        end
        push!(fir_cols, (col+1):(col+length(o)))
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
    return [permutedims(B[c, :]) for c in fir_cols]   # S, R, C each (channels, samples)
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

# ---- first update from MATLAB's initial latencies
lat = DataFrame(latency = mlat .+ cs, fixed = false)
evts_c = R.build_c_evts_table(lat, evts_s, cfg)
evts_with_c = sort(vcat(evts2, evts_c), [:latency])
uS, uR, uC, _, _ = R.unfold_decomposition(
    fdata,
    evts_with_c,
    cfg;
    fit_kwargs = (; show_progress = false),
    residue_data = raw,
)
S0, R0, C0 = deconvolve(fdata, [evts_s, evts_r, evts_c]; nuisance = false)
println(
    "sanity: own LS vs Unfold  S r ",
    compr(S0, uS),
    "  R r ",
    compr(R0, uR),
    "  C r ",
    compr(C0, uC),
)
println("\nFirst update, starting from MATLAB's initial latencies")
evaluate("own LS, no trend regressors (= UnfoldMode)", S0, R0, dt(C0))
for λ in (1e-3, 1e-1)
    S1, R1, C1 = deconvolve(fdata, [evts_s, evts_r, evts_c]; λ)
    evaluate("trend regressors λ=$λ", S1, R1, dt(C1))
    evaluate("trend regressors λ=$λ, S/R detrended+tapered", dt(S1), dt(R1), dt(C1))
end
fdata_e = R.filter_epochs_before(fdata, raw, evts_s, cfg)
S2, R2, C2 = deconvolve(fdata_e, [evts_s, evts_r, evts_c])
evaluate("trend regressors, epochwise filter", S2, R2, dt(C2))
evaluate("trend regressors, epochwise, S/R detr.+tapered", dt(S2), dt(R2), dt(C2))

# ---- full loop (Julia's Woody start, heuristics) like ride_algorithm(UnfoldMode)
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
        println(
            "  $name, after update $it: ",
            agree(l.latency, vec(m["it$(it+1)"]["lat_used"])),
            "  fixed ",
            count(l.fixed),
        )
    end
end
println("\nFull loop (3 updates) vs MATLAB")
full_loop(
    "no trend regressors",
    ec -> (
        (S, Rr, C) = deconvolve(fdata, [evts_s, evts_r, ec]; nuisance = false);
        (S, Rr, dt(C))
    ),
)
full_loop(
    "trend regressors",
    ec -> ((S, Rr, C) = deconvolve(fdata, [evts_s, evts_r, ec]); (S, Rr, dt(C))),
)
full_loop(
    "trend regressors + S/R detr.+tapered",
    ec -> ((S, Rr, C) = deconvolve(fdata, [evts_s, evts_r, ec]); (dt(S), dt(Rr), dt(C))),
)
