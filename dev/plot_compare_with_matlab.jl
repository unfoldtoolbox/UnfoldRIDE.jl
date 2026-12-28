# Comparison plots of UnfoldRIDE (ClassicMode, UnfoldMode) against the original MATLAB RIDE on samp_face.
# Writes PNGs to dev/figures/matlab_comparison/ (used by dev/CHANGES_matlab_alignment.md).
#
#   julia --project=dev dev/plot_compare_with_matlab.jl
#
# Needs dev/data/matlab_results_all.h5 (see dev/MATLAB_RIDE_export.m). Each mode gets its own seeded
# heuristic-2 RNG, so the figures do not depend on the run order.

using CairoMakie, Random
include(joinpath(@__DIR__, "compare_with_matlab.jl"))

const OUT = joinpath(@__DIR__, "figures", "matlab_comparison")
const CHANNEL = 44
# validated default categorical slots 1 and 2 (dataviz palette); MATLAB = reference in neutral ink
const COL_MATLAB = colorant"#52514e"
const COL_CLASSIC = colorant"#2a78d6"
const COL_UNFOLD = colorant"#eb6834"
const MS_PER_SAMPLE = 1000 / SFREQ

firstresult(r) = r isa Tuple ? r[1] : r

function run_modes()
    file = joinpath(@__DIR__, "data", "matlab_ride_samp_face.h5")
    data, evts, _ = load_samp_face(file)
    t = @elapsed classic = firstresult(
        ride_algorithm(
            ClassicMode,
            data,
            evts,
            samp_face_config(heuristic2_rng = MersenneTwister(1)),
        ),
    )
    println("ClassicMode: $(round(t, digits = 1)) s")
    t = @elapsed unfold = firstresult(
        ride_algorithm(
            UnfoldMode,
            data,
            evts,
            samp_face_config(heuristic2_rng = MersenneTwister(1)),
        ),
    )
    println("UnfoldMode: $(round(t, digits = 1)) s")
    return classic, unfold
end

rel(x) = Float64.(vec(x)) .- median(x)

function latency_panel!(ax, julia_lat, matlab_lat, color)
    j = rel(julia_lat) .* MS_PER_SAMPLE
    m = rel(matlab_lat) .* MS_PER_SAMPLE
    lims = extrema(vcat(j, m)) .+ (-10, 10)
    band = 2 * MS_PER_SAMPLE
    xs = [lims[1], lims[2]]
    band!(ax, xs, xs .- band, xs .+ band; color = (COL_MATLAB, 0.15))
    lines!(ax, xs, xs; color = COL_MATLAB, linewidth = 1, linestyle = :dash)
    scatter!(
        ax,
        m,
        j;
        color = (color, 0.7),
        markersize = 8,
        strokecolor = :white,
        strokewidth = 1,
    )
    limits!(ax, lims..., lims...)
    r = cor(j, m)
    within = mean(abs.(j .- m) .<= band)
    return r, within
end

function plot_latencies(classic, unfold, m)
    matlab_lat = vec(m["latency_i"][:, end])
    fig = Figure(size = (900, 460), fontsize = 14)
    for (k, (name, res, col)) in enumerate((
        ("ClassicMode", classic, COL_CLASSIC),
        ("UnfoldMode", unfold, COL_UNFOLD),
    ))
        ax = Axis(
            fig[1, k];
            xlabel = "MATLAB C latency (ms, relative to median)",
            ylabel = k == 1 ? "UnfoldRIDE C latency (ms, relative to median)" : "",
            aspect = DataAspect(),
            xgridcolor = (:black, 0.06),
            ygridcolor = (:black, 0.06),
        )
        r, within = latency_panel!(ax, res[CHANNEL].c_latencies, matlab_lat, col)
        ax.title = "$name: r = $(round(r, digits = 3)), $(round(Int, 100 * within)) % within ±2 samples"
        println(
            "$name latencies: r = $(round(r, digits = 3)), within ±2 = $(round(100 * within, digits = 1)) %",
        )
    end
    Label(
        fig[2, 1:2],
        "Single-trial C latencies, 65 channels (shared latencies). Dashed: identity; shaded: ±2 samples (±4 ms).";
        fontsize = 12,
        color = COL_MATLAB,
    )
    save(joinpath(OUT, "latencies.png"), fig; px_per_unit = 2)
end

function plot_waveforms(classic, unfold, m)
    fig = Figure(size = (1000, 360), fontsize = 14)
    n = size(m["s"], 1)
    t = (-0.1 .+ (0:(n-1)) ./ SFREQ) .* 1000
    local handles
    for (k, (label, key, field)) in
        enumerate((("S", "s", :s_erp), ("C", "c", :c_erp), ("R", "r", :r_erp)))
        ax = Axis(
            fig[1, k];
            title = "$label component, channel $CHANNEL",
            xlabel = "time (ms)",
            ylabel = k == 1 ? "amplitude (µV)" : "",
            xgridcolor = (:black, 0.06),
            ygridcolor = (:black, 0.06),
        )
        mw = m[key][:, CHANNEL]
        cw = vec(getfield(classic[CHANNEL], field))
        uw = vec(getfield(unfold[CHANNEL], field))
        @assert length(cw) == length(uw) == n "waveform lengths differ: MATLAB $n, Classic $(length(cw)), Unfold $(length(uw))"
        h1 = lines!(ax, t, mw; color = COL_MATLAB, linewidth = 3)
        h2 = lines!(ax, t, cw; color = COL_CLASSIC, linewidth = 2)
        h3 = lines!(ax, t, uw; color = COL_UNFOLD, linewidth = 2)
        handles = [h1, h2, h3]
    end
    Legend(
        fig[2, 1:3],
        handles,
        ["MATLAB RIDE", "ClassicMode", "UnfoldMode"];
        orientation = :horizontal,
        framevisible = false,
    )
    save(joinpath(OUT, "waveforms_ch$(CHANNEL).png"), fig; px_per_unit = 2)
end

function plot_channel_correlations(classic, unfold, m)
    fig = Figure(size = (700, 380), fontsize = 14)
    ax = Axis(
        fig[1, 1];
        ylabel = "waveform correlation with MATLAB (per channel)",
        xticks = (1:3, ["S", "C", "R"]),
        xgridvisible = false,
        ygridcolor = (:black, 0.06),
    )
    rng = MersenneTwister(0)
    nch = size(m["s"], 2)
    for (k, (key, field)) in enumerate((("s", :s_erp), ("c", :c_erp), ("r", :r_erp)))
        for (offset, res, col) in
            ((-0.17, classic, COL_CLASSIC), (0.17, unfold, COL_UNFOLD))
            r = [cor(vec(getfield(res[ch], field)), m[key][:, ch]) for ch = 1:nch]
            x = k + offset .+ 0.08 .* (rand(rng, nch) .- 0.5)
            scatter!(
                ax,
                x,
                r;
                color = (col, 0.7),
                markersize = 8,
                strokecolor = :white,
                strokewidth = 1,
            )
            lines!(
                ax,
                [k + offset - 0.12, k + offset + 0.12],
                fill(median(r), 2);
                color = :black,
                linewidth = 2,
            )
        end
    end
    Legend(
        fig[1, 2],
        [
            MarkerElement(color = c, marker = :circle, markersize = 10) for
            c in (COL_CLASSIC, COL_UNFOLD)
        ],
        ["ClassicMode", "UnfoldMode"];
        framevisible = false,
    )
    Label(
        fig[2, 1:2],
        "One dot per channel (65); black bar: median.",
        fontsize = 12,
        color = COL_MATLAB,
    )
    save(joinpath(OUT, "channel_correlations.png"), fig; px_per_unit = 2)
end

function main_plots()
    mkpath(OUT)
    m = h5open(joinpath(@__DIR__, "data", "matlab_results_all.h5")) do f
        Dict(k => read(f[k]) for k in keys(f))
    end
    classic, unfold = run_modes()
    plot_latencies(classic, unfold, m)
    plot_waveforms(classic, unfold, m)
    plot_channel_correlations(classic, unfold, m)
    println("figures written to $OUT")
end

main_plots()
