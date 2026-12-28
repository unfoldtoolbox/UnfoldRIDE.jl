# Compare UnfoldRIDE (ClassicMode and UnfoldMode) with the original MATLAB RIDE
# on the sample data `samp_face.mat`.
#
# 1. Run `matlab -batch "run('dev/MATLAB_RIDE_export.m')"` once to create
#    dev/data/matlab_results_{all,ch44}.h5.
# 2. Run this script from the repository root, e.g.
#       julia --project=dev dev/compare_with_matlab.jl
#    (any environment that provides Unfold, DataFrames(Meta), HDF5 and Statistics works).
#
# Reported per mode: correlation of the single-trial C latencies (relative to their
# median) with MATLAB, share of trials within +-2 samples, and correlation/RMSE of the
# S, C and R waveforms. Numerical identity is not the goal: random latencies for
# trials without an x-corr peak differ between the languages and MATLAB works on
# slightly shorter component windows.

using HDF5, DataFrames, DataFramesMeta, Statistics, Unfold, Random
# use the installed/developed package if the active environment has it, else the local sources
if isnothing(Base.find_package("UnfoldRIDE"))
    include(joinpath(@__DIR__, "..", "src", "UnfoldRIDE.jl"))
    using .UnfoldRIDE
else
    using UnfoldRIDE
end

const SAMPLES_PER_TRIAL_GAP = 800  # zeros between two trials in the continuous data
const SFREQ = 500                  # samp_face.mat is sampled with 2 ms

"""
    load_samp_face(file; gap = SAMPLES_PER_TRIAL_GAP)

Concatenate the epoched sample data (samples x channels x trials) to continuous data
(channels x samples) separated by `gap` zeros and create the S/R event table.
Time 0 of an epoch (-100 ms before ...) is sample 51 of the 550 samples per epoch.
"""
function load_samp_face(file; gap = SAMPLES_PER_TRIAL_GAP)
    epochs = h5read(file, "/dataset_data") # samples x channels x trials
    rt = h5read(file, "/dataset_rt")      # ms
    n_samples, n_channels, n_trials = size(epochs)
    stim_index = 51 # epoch [-100, 1000] ms at 2 ms => 0 ms is the 51st sample

    data = zeros(n_channels, gap + n_trials * (n_samples + gap))
    evts = DataFrame(event = Char[], latency = Int[])
    for t = 1:n_trials
        first_sample = gap + (t - 1) * (n_samples + gap) + 1
        data[:, first_sample:(first_sample+n_samples-1)] = permutedims(epochs[:, :, t])
        s = first_sample + stim_index - 1
        push!(evts, (event = 'S', latency = s))
        push!(evts, (event = 'R', latency = s + round(Int, rt[t] / 2)))
    end
    return data, evts, epochs
end

function samp_face_config(; kwargs...)
    return RideConfig(;
        sfreq = SFREQ,
        s_range = [0.0, 0.5],
        r_range = [-0.3, 0.3],
        c_range = [-0.4, 0.4],            # centred at the centre of c_estimation_range
        c_estimation_range = [0.1, 0.9],
        tukey_window = [0.1, 0.9],
        epoch_range = [-0.1, 0.998],      # 550 samples, like the MATLAB epochs
        iteration_limit = 4,
        epoch_mean_removal = true,        # the epochs are joined with zero gaps, like the zero padding of MATLAB RIDE
        kwargs...,
    )
end

pearson(a, b) = cor(vec(a), vec(b))
rmse(a, b) = sqrt(mean((vec(a) .- vec(b)) .^ 2))

function compare_to_matlab(name, results, matlab_file; channels = nothing)
    m = h5open(matlab_file) do f
        Dict(k => read(f[k]) for k in keys(f))
    end
    # HDF5.jl returns the arrays in MATLAB layout: waveforms are (samples, channels)
    n_chan_matlab = size(m["s"], 2)
    channels = isnothing(channels) ? (1:n_chan_matlab) : channels
    lat_channel = length(results) >= 44 ? 44 : 1

    println("\n=== $name vs. $(basename(matlab_file)) ===")
    # latencies: relative to the median, in samples
    j = results[lat_channel].c_latencies
    j = Float64.(j) .- median(j)
    matlab_candidates = Dict(
        "latency used in final decomposition" => vec(m["latency_i"][:, end]),
        "reported final latency (one update later)" => vec(m["latency_c"]) ./ 2,
    )
    for (label, l) in matlab_candidates
        l = l .- median(l)
        within = mean(abs.(j .- l) .<= 2)
        println(
            "C latency vs MATLAB ($label): r = $(round(pearson(j, l), digits = 3)), " *
            "within ±2 samples = $(round(100 * within, digits = 1)) %",
        )
    end

    # waveforms
    for (label, key, field) in (
        ("S", "s", :s_erp),
        ("C", "c", :c_erp),
        ("R", "r", :r_erp),
        ("ERP", "erp", :raw_erp),
    )
        cs = Float64[]
        rs = Float64[]
        for (k, ch) in enumerate(channels)
            ridx = length(results) == 1 ? 1 : ch
            ridx > length(results) && continue
            jw = getfield(results[ridx], field)
            mw = m[key][:, ch]
            push!(cs, pearson(jw, mw))
            push!(rs, rmse(jw, mw))
        end
        println(
            "$label waveform: mean r = $(round(mean(cs), digits = 3)) " *
            "(min $(round(minimum(cs), digits = 3))), mean RMSE = $(round(mean(rs), digits = 3))",
        )
    end
    return nothing
end

function main()
    file = joinpath(@__DIR__, "data", "matlab_ride_samp_face.h5")
    data, evts, epochs = load_samp_face(file)
    # every run gets a fresh config: heuristic2_rng is mutable, a shared config would make the results depend on the run order
    fresh_cfg() = samp_face_config(heuristic2_rng = MersenneTwister(1))
    cfg = fresh_cfg()

    # sanity check of the import: re-epoching must give back the original epochs
    evts_s = @subset(evts, :event .== 'S')
    re_epoched = Unfold.epoch(
        data = data[44:44, :],
        tbl = evts_s,
        τ = cfg.epoch_range,
        sfreq = cfg.sfreq,
    )[1]
    @assert re_epoched[1, :, 1] == epochs[:, 44, 1] "re-epoched data differs from the original epochs (S misplaced?)"

    all_file = joinpath(@__DIR__, "data", "matlab_results_all.h5")
    ch44_file = joinpath(@__DIR__, "data", "matlab_results_ch44.h5")

    # ClassicMode, all channels (shared latencies in MATLAB)
    t = @elapsed r_classic = ride_algorithm(ClassicMode, data, evts, fresh_cfg())
    println("ClassicMode, 65 channels: $(round(t, digits = 1)) s")
    results_classic = r_classic isa Tuple ? r_classic[1] : r_classic
    compare_to_matlab("ClassicMode (all channels)", results_classic, all_file)

    # ClassicMode, channel 44 only
    r44 = ride_algorithm(ClassicMode, data[44:44, :], evts, fresh_cfg())
    r44 = r44 isa Tuple ? r44[1] : r44
    compare_to_matlab("ClassicMode (channel 44)", r44, ch44_file; channels = [1])

    # UnfoldMode, all channels
    t = @elapsed r_unfold = ride_algorithm(UnfoldMode, data, evts, fresh_cfg())
    println("UnfoldMode, 65 channels: $(round(t, digits = 1)) s")
    compare_to_matlab("UnfoldMode (all channels)", r_unfold[1], all_file)
    return nothing
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
