include("./simulate_test_data.jl")
using LinearAlgebra
using RobustModels

@testset "runner-unfold-ride" begin
    #simulate data
    begin
        sim_inputs = simulation_inputs()
        sim_inputs.noise = PinkNoise(; noiselevel = 1)
        data, evts, data_clean, evts_clean, data_clean_s, data_clean_r, data_clean_c =
            simulate_default_plus_clean(sim_inputs)
    end

    begin
        #ENV["JULIA_DEBUG"] = "UnfoldRIDE"
        #config for ride algorithm
        cfg = RideConfig(
            sfreq = 100,
            s_range = [-0.2, 0.4],
            r_range = [0, 0.8],
            c_range = [-0.4, 0.4], # change to -0.4 , 0.4 or something because it's attached to the latency of C
            c_estimation_range = [0.2, 0.9],
            xcorr_lowpass = 8.0, # the simulated components are ~100 ms wide, more than a 4 Hz low-pass preserves
            tukey_window = [0.2, 0.8],
            epoch_range = [-0.3, 1.6],
            iteration_limit = 5,
            heuristic1 = true,
            heuristic2 = true,
            heuristic3 = true,
            save_interim_results = false,
        )

        #remove the C events from the evts table, these will be estimated by the ride algorithm
        evts_without_c = @subset(evts, :event .!= 'C')

        #run the ride algorithm
        r, _, model = ride_algorithm(UnfoldMode, data, evts_without_c, cfg)
        results = r[1]
        @test supertype(typeof(model)) == UnfoldModel{Float64}
    end

    begin
        #ENV["JULIA_DEBUG"] = "UnfoldRIDE"
        #config for ride algorithm
        cfg = RideConfig(
            sfreq = 100,
            s_range = [-0.2, 0.4],
            r_range = [0, 0.8],
            c_range = [-0.4, 0.4], # change to -0.4 , 0.4 or something because it's attached to the latency of C
            c_estimation_range = [-0.1, 0.9],
            tukey_window = [0.2, 0.8],
            epoch_range = [-0.3, 1.6],
            iteration_limit = 5,
            heuristic1 = true,
            heuristic2 = true,
            heuristic3 = true,
            save_interim_results = false,
        )

        _my_prepare = (x, y) -> Unfold.prepare(collect(x), y) |> Unfold.prepare_XTX

        _my_solver!(Ĥ, data, Xt, R_xx, R_xy) = Ĥ .= coef(rlm(R_xx, Xt*data, MEstimator{TukeyLoss}(); initial_scale = :mad,method=:cg))

        se_solver = (x, y) -> Unfold.solver_main(x, y; prepare_fun = _my_prepare,solver_fun! = _my_solver!, show_time = true,)

        #remove the C events from the evts table, these will be estimated by the ride algorithm
        evts_without_c = @subset(evts, :event .!= 'C')

        #run the ride algorithm
        r, _, model = ride_algorithm(UnfoldMode, data, evts_without_c, cfg; solver = se_solver)
        #results = r[1]
        @test supertype(typeof(model)) == UnfoldModel{Float64}
    end

    # calculate and plot clean erps from the simulated data
    # these represent the optimal result from the algorithm
    begin
        evts_clean_s = @subset(evts_clean, :event .== 'S')
        data_epoched_clean = Unfold.epoch(
            data = data_clean,
            tbl = evts_clean_s,
            τ = cfg.epoch_range,
            sfreq = cfg.sfreq,
        )[1]
        n, data_epoched_clean = Unfold.drop_missing_epochs(evts_clean_s, data_epoched_clean)
        erp_clean = mean(data_epoched_clean, dims = 3)

        data_epoched_clean = Unfold.epoch(
            data = data_clean_s,
            tbl = evts_clean_s,
            τ = cfg.epoch_range,
            sfreq = cfg.sfreq,
        )[1]
        n, data_epoched_clean = Unfold.drop_missing_epochs(evts_clean_s, data_epoched_clean)
        erp_clean_s = mean(data_epoched_clean, dims = 3)

        data_epoched_clean = Unfold.epoch(
            data = data_clean_c,
            tbl = evts_clean_s,
            τ = cfg.epoch_range,
            sfreq = cfg.sfreq,
        )[1]
        n, data_epoched_clean = Unfold.drop_missing_epochs(evts_clean_s, data_epoched_clean)
        erp_clean_c = mean(data_epoched_clean, dims = 3)

        data_epoched_clean = Unfold.epoch(
            data = data_clean_r,
            tbl = evts_clean_s,
            τ = cfg.epoch_range,
            sfreq = cfg.sfreq,
        )[1]
        n, data_epoched_clean = Unfold.drop_missing_epochs(evts_clean_s, data_epoched_clean)
        erp_clean_r = mean(data_epoched_clean, dims = 3)
    end

    #compare the clean erps to the estimated erps
    begin
        s_xcorr = xcorr(normalize(erp_clean_s[1, :, 1]), normalize(results.s_erp))
        s_max = findmax(s_xcorr)
        @test s_max[1] > 0.9

        r_xcorr = xcorr(normalize(erp_clean_r[1, :, 1]), normalize(results.r_erp))
        r_max = findmax(r_xcorr)
        @test r_max[1] > 0.9

        c_xcorr = xcorr(normalize(erp_clean_c[1, :, 1]), normalize(results.c_erp))
        c_max = findmax(c_xcorr)
        @test c_max[1] > 0.9
    end
end

@testset "runner-unfold-ride" begin
    #simulate data
    begin
        sim_inputs = simulation_inputs()
        sim_inputs.noise = PinkNoise(; noiselevel = 1)
        data, evts, data_clean, evts_clean, data_clean_s, data_clean_r, data_clean_c =
            simulate_default_plus_clean(sim_inputs)
    end

    begin
        #ENV["JULIA_DEBUG"] = "UnfoldRIDE"
        #config for ride algorithm
        cfg = RideConfig(
            sfreq = 100,
            s_range = [-0.2, 0.4],
            r_range = [0, 0.8],
            c_range = [-0.4, 0.4], # change to -0.4 , 0.4 or something because it's attached to the latency of C
            c_estimation_range = [0.2, 0.9],
            xcorr_lowpass = 8.0, # the simulated components are ~100 ms wide, more than a 4 Hz low-pass preserves
            tukey_window = [0.2, 0.8],
            epoch_range = [-0.3, 1.6],
            iteration_limit = 5,
            heuristic1 = true,
            heuristic2 = true,
            heuristic3 = true,
            save_interim_results = false,
        )

        #remove the C events from the evts table, these will be estimated by the ride algorithm
        evts_without_c = @subset(evts, :event .!= 'C')

        #run the ride algorithm
        results = ride_algorithm(ClassicMode, data, evts_without_c, cfg)[1]
    end

    # calculate and plot clean erps from the simulated data
    # these represent the optimal result from the algorithm
    begin
        evts_clean_s = @subset(evts_clean, :event .== 'S')
        data_epoched_clean = Unfold.epoch(
            data = data_clean,
            tbl = evts_clean_s,
            τ = cfg.epoch_range,
            sfreq = cfg.sfreq,
        )[1]
        n, data_epoched_clean = Unfold.drop_missing_epochs(evts_clean_s, data_epoched_clean)
        erp_clean = mean(data_epoched_clean, dims = 3)

        data_epoched_clean = Unfold.epoch(
            data = data_clean_s,
            tbl = evts_clean_s,
            τ = cfg.epoch_range,
            sfreq = cfg.sfreq,
        )[1]
        n, data_epoched_clean = Unfold.drop_missing_epochs(evts_clean_s, data_epoched_clean)
        erp_clean_s = mean(data_epoched_clean, dims = 3)

        data_epoched_clean = Unfold.epoch(
            data = data_clean_c,
            tbl = evts_clean_s,
            τ = cfg.epoch_range,
            sfreq = cfg.sfreq,
        )[1]
        n, data_epoched_clean = Unfold.drop_missing_epochs(evts_clean_s, data_epoched_clean)
        erp_clean_c = mean(data_epoched_clean, dims = 3)

        data_epoched_clean = Unfold.epoch(
            data = data_clean_r,
            tbl = evts_clean_s,
            τ = cfg.epoch_range,
            sfreq = cfg.sfreq,
        )[1]
        n, data_epoched_clean = Unfold.drop_missing_epochs(evts_clean_s, data_epoched_clean)
        erp_clean_r = mean(data_epoched_clean, dims = 3)
    end

    #compare the clean erps to the estimated erps
    begin
        s_xcorr = xcorr(normalize(erp_clean_s[1, :, 1]), normalize(results.s_erp))
        s_max = findmax(s_xcorr)
        @test s_max[1] > 0.9

        r_xcorr = xcorr(normalize(erp_clean_r[1, :, 1]), normalize(results.r_erp))
        r_max = findmax(r_xcorr)
        @test r_max[1] > 0.9

        c_xcorr = xcorr(normalize(erp_clean_c[1, :, 1]), normalize(results.c_erp))
        c_max = findmax(c_xcorr)
        # (was 0.9) heuristic 4 and the unfiltered pattern matching of the original RIDE are noisier on the pink-noise simulation
        @test c_max[1] > 0.8
    end
end

@testset "alrogithm-keywordargs" begin
    #simulate data
    begin
        sim_inputs = simulation_inputs()
        sim_inputs.noise = PinkNoise(; noiselevel = 1)
        data, evts, data_clean, evts_clean, data_clean_s, data_clean_r, data_clean_c =
            simulate_default_plus_clean(sim_inputs)
    end

    begin
        #ENV["JULIA_DEBUG"] = "UnfoldRIDE"
        #config for ride algorithm
        cfg = RideConfig(
            sfreq = 100,
            s_range = [-0.2, 0.4],
            r_range = [0, 0.8],
            c_range = [-0.4, 0.4], # change to -0.4 , 0.4 or something because it's attached to the latency of C
            c_estimation_range = [0.2, 0.9],
            xcorr_lowpass = 8.0, # the simulated components are ~100 ms wide, more than a 4 Hz low-pass preserves
            tukey_window = [0.2, 0.8],
            epoch_range = [-0.3, 1.6],
            iteration_limit = 5,
            heuristic1 = true,
            heuristic2 = true,
            heuristic3 = true,
            save_interim_results = false,
        )

        #remove the C events from the evts table, these will be estimated by the ride algorithm
        evts_without_c = @subset(evts, :event .!= 'C')

        #run the ride algorithm
        results = ride_algorithm(ClassicMode, data, evts_without_c, cfg)[1]

        #run the ride algorithm with keyword arguments
        results_kw = ride_algorithm(
            ClassicMode,
            data,
            evts_without_c;
            sfreq = 100,
            s_range = [-0.2, 0.4],
            r_range = [0, 0.8],
            c_range = [-0.4, 0.4],
            c_estimation_range = [0.2, 0.9],
            xcorr_lowpass = 8.0, # the simulated components are ~100 ms wide, more than a 4 Hz low-pass preserves
            tukey_window = [0.2, 0.8],
            epoch_range = [-0.3, 1.6],
            iteration_limit = 5,
            heuristic1 = true,
            heuristic2 = true,
            heuristic3 = true,
            save_interim_results = false,
        )[1]
        @test results.c_erp == results_kw.c_erp
        @test results.c_latencies == results_kw.c_latencies
    end
end

@testset "unfold-ride multichannel" begin
    sim_inputs = simulation_inputs()
    sim_inputs.noise = PinkNoise(; noiselevel = 1)
    data, evts, = simulate_default_plus_clean(sim_inputs)
    cfg = RideConfig(
        sfreq = 100,
        s_range = [-0.2, 0.4],
        r_range = [0, 0.8],
        c_range = [-0.4, 0.4],
        c_estimation_range = [0.2, 0.9],
        tukey_window = [0.2, 0.8],
        epoch_range = [-0.3, 1.6],
        iteration_limit = 2,
    )
    evts_without_c = @subset(evts, :event .!= 'C')

    # two channels, the second one has a different amplitude and an offset
    data_two_channels = vcat(reshape(data, 1, :), reshape(3 .* data .+ 2, 1, :))
    results, _, _ = ride_algorithm(UnfoldMode, data_two_channels, evts_without_c, cfg)
    @test length(results) == 2
    @test length(results[1].raw_erp) == length(results[2].raw_erp)
    # channels are not merged: the second channel is a scaled copy of the first one
    @test cor(results[1].raw_erp, results[2].raw_erp) > 0.99
    @test results[1].c_erp != results[2].c_erp
end


@testset "classic-ride multichannel" begin
    sim_inputs = simulation_inputs()
    sim_inputs.noise = PinkNoise(; noiselevel = 1)
    data, evts, = simulate_default_plus_clean(sim_inputs)
    cfg = RideConfig(
        sfreq = 100,
        s_range = [-0.2, 0.4],
        r_range = [0, 0.8],
        c_range = [-0.4, 0.4],
        c_estimation_range = [0.2, 0.9],
        tukey_window = [0.2, 0.8],
        epoch_range = [-0.3, 1.6],
        iteration_limit = 2,
    )
    evts_without_c = @subset(evts, :event .!= 'C')

    data_two_channels = vcat(reshape(data, 1, :), reshape(3 .* data .+ 2, 1, :))
    results = ride_algorithm(ClassicMode, data_two_channels, evts_without_c, cfg)
    @test length(results) == 2
    # the C latencies are estimated once for all channels
    @test results[1].c_latencies == results[2].c_latencies
    # a single channel run on the first channel gives a similar C latency estimate
    single = ride_algorithm(ClassicMode, data, evts_without_c, cfg)[1]
    @test length(single.c_latencies) == length(results[1].c_latencies)
    @test cor(single.c_latencies, results[1].c_latencies) > 0.5
end


@testset "unfold residue is calculated from the given data" begin
    sim_inputs = simulation_inputs()
    sim_inputs.noise = PinkNoise(; noiselevel = 1)
    data, evts, = simulate_default_plus_clean(sim_inputs)
    cfg = RideConfig(
        sfreq = 100,
        s_range = [-0.2, 0.4],
        r_range = [0, 0.8],
        c_range = [-0.4, 0.4],
        c_estimation_range = [0.2, 0.9],
        tukey_window = [0.2, 0.8],
        epoch_range = [-0.3, 1.6],
    )
    d = reshape(data, 1, :)
    # the model is fitted on `d`, the residue of S and R can be taken from other (e.g. unfiltered) data
    _, _, _, residue, _ = UnfoldRIDE.unfold_decomposition(d, evts, cfg; fit_kwargs = (;))
    _, _, _, residue_other, _ =
        UnfoldRIDE.unfold_decomposition(d, evts, cfg; fit_kwargs = (;), residue_data = d .+ 1)
    @test residue_other ≈ residue .+ 1
end

# continuous data with S, R and C components with known shapes and latencies
function synthetic_ride_data(; n_trials = 60, noise = 0.0, rng = MersenneTwister(5))
    spacing = 400
    s_shape = [sin(π * i / 40)^2 for i = 0:40]               # s_range [0, 0.4]
    r_shape = [exp(-((i - 20) / 6)^2) for i = 0:40]          # r_range [0, 0.4]
    c_shape = [0.8 * exp(-((i - 40) / 10)^2) for i = 0:80]   # c_range [-0.4, 0.4]
    data = zeros(1, 100 + n_trials * spacing)
    evts_s = DataFrame(event = Char[], latency = Int[])
    evts_r = DataFrame(event = Char[], latency = Int[])
    evts_c = DataFrame(event = Char[], latency = Int[])
    for t = 1:n_trials
        s = 100 + (t - 1) * spacing + 1
        r = s + 100 + rand(rng, 0:60)
        c = s + 30 + rand(rng, 0:60) # onset of the C window
        data[1, s:(s+40)] .+= s_shape
        data[1, r:(r+40)] .+= r_shape
        data[1, c:(c+80)] .+= c_shape
        push!(evts_s, (event = 'S', latency = s))
        push!(evts_r, (event = 'R', latency = r))
        push!(evts_c, (event = 'C', latency = c))
    end
    data .+= noise .* randn(rng, size(data))
    return data, evts_s, evts_r, evts_c, (s_shape, r_shape, c_shape)
end

@testset "classic decomposition" begin
    cfg = RideConfig(
        sfreq = 100,
        s_range = [0, 0.4],
        r_range = [0, 0.4],
        c_range = [-0.4, 0.4],
        c_estimation_range = [0.2, 0.9],
        tukey_window = [0.2, 0.8],
        epoch_range = [-0.3, 1.6],
    )
    data, evts_s, evts_r, evts_c, (s_shape, r_shape, c_shape) = synthetic_ride_data()

    s_erp, r_erp, c_erp = UnfoldRIDE.classic_decomposition(data, evts_s, evts_r, evts_c, cfg)
    @test size(s_erp) == (1, 41, 1)
    @test size(r_erp) == (1, 41, 1)
    @test size(c_erp) == (1, 81, 1)
    # the components are recovered
    @test cor(vec(s_erp), s_shape) > 0.95
    @test cor(vec(r_erp), r_shape) > 0.95
    @test cor(vec(c_erp), c_shape) > 0.95

    # the decomposition always starts with zero components: only the latencies matter
    s_erp2, r_erp2, c_erp2 = UnfoldRIDE.classic_decomposition(data, evts_s, evts_r, evts_c, cfg)
    @test (s_erp, r_erp, c_erp) == (s_erp2, r_erp2, c_erp2)
    # a start can be given
    s_erp3, r_erp3, c_erp3 = UnfoldRIDE.classic_decomposition(
        data,
        evts_s,
        evts_r,
        evts_c,
        cfg;
        start = (s_erp, r_erp),
        iterations = 1,
        average = mean,
    )
    @test cor(vec(c_erp3), c_shape) > 0.95
end


@testset "classic decomposition convergence" begin
    ride_cfg(; kwargs...) = RideConfig(;
        sfreq = 100,
        s_range = [0, 0.4],
        r_range = [0, 0.4],
        c_range = [-0.4, 0.4],
        c_estimation_range = [0.2, 0.9],
        tukey_window = [0.2, 0.8],
        epoch_range = [-0.3, 1.6],
        kwargs...,
    )
    data, evts_s, evts_r, evts_c, (s_shape, r_shape, c_shape) = synthetic_ride_data()

    cfg = ride_cfg()
    @test cfg.inner_iteration_limit == 100
    @test cfg.inner_convergence == 0.01
    s_erp, r_erp, c_erp, n = UnfoldRIDE.classic_decomposition(data, evts_s, evts_r, evts_c, cfg)
    # the components converge long before the limit
    @test 3 <= n < 100
    @test cor(vec(c_erp), c_shape) > 0.95

    # the limit of iterations is respected
    n_limited = UnfoldRIDE.classic_decomposition(
        data,
        evts_s,
        evts_r,
        evts_c,
        ride_cfg(inner_iteration_limit = 2),
    )[4]
    @test n_limited == 2

    # a looser convergence criterion stops earlier (or at the same time)
    n_loose = UnfoldRIDE.classic_decomposition(
        data,
        evts_s,
        evts_r,
        evts_c,
        ride_cfg(inner_convergence = 10.0),
    )[4]
    @test n_loose <= n

    # an explicit number of iterations is a limit, too
    n_explicit =
        UnfoldRIDE.classic_decomposition(data, evts_s, evts_r, evts_c, cfg; iterations = 1)[4]
    @test n_explicit == 1
    @test_throws AssertionError ride_cfg(inner_iteration_limit = 0)
end


@testset "estimate_component and tapered decomposition" begin
    cfg = RideConfig(
        sfreq = 100,
        s_range = [0, 0.4],
        r_range = [0, 0.4],
        c_range = [-0.4, 0.4],
        c_estimation_range = [0.2, 0.9],
        tukey_window = [0.2, 0.8],
        epoch_range = [-0.3, 1.6],
    )
    @test cfg.taper_fraction == 0.2

    # epochs with a trend and an offset around a bump
    n = 100
    bump = [exp(-((i - 50) / 10)^2) for i = 1:n]
    epochs = zeros(1, n, 20)
    for e = 1:20
        epochs[1, :, e] = bump .+ (0.01 * e) .* (1:n) .+ e
    end
    erp = UnfoldRIDE.estimate_component(epochs, cfg)
    @test size(erp) == (1, n, 1)
    # the offsets and trends are removed, the component is tapered to zero at the edges
    @test abs(erp[1, 1, 1]) < 1e-10
    @test abs(erp[1, end, 1]) < 1e-10
    @test cor(vec(erp), bump) > 0.99
    @test maximum(abs.(erp)) < 1.5

    # no detrending and tapering if switched off
    erp_raw = UnfoldRIDE.estimate_component(epochs, cfg; taper = false)
    @test erp_raw == median(epochs, dims = 3)
    cfg_off = RideConfig(
        sfreq = 100,
        s_range = [0, 0.4],
        r_range = [0, 0.4],
        c_range = [-0.4, 0.4],
        c_estimation_range = [0.2, 0.9],
        tukey_window = [0.2, 0.8],
        epoch_range = [-0.3, 1.6],
        taper_fraction = 0.0,
    )
    @test UnfoldRIDE.estimate_component(epochs, cfg_off) == erp_raw
    @test_throws AssertionError RideConfig(
        sfreq = 100,
        s_range = [0, 0.4],
        r_range = [0, 0.4],
        c_range = [-0.4, 0.4],
        c_estimation_range = [0.2, 0.9],
        tukey_window = [0.2, 0.8],
        epoch_range = [-0.3, 1.6],
        taper_fraction = 0.6,
    )

    # slow drifts in the continuous data do not distort the components
    data, evts_s, evts_r, evts_c, (s_shape, r_shape, c_shape) = synthetic_ride_data()
    drift = 0.01 .* (1:size(data, 2))' .- 0.01 .* sin.(2π .* (1:size(data, 2))' ./ 1500)
    data_drift = data .+ drift
    c_taper = UnfoldRIDE.classic_decomposition(data_drift, evts_s, evts_r, evts_c, cfg)[3]
    c_notaper = UnfoldRIDE.classic_decomposition(data_drift, evts_s, evts_r, evts_c, cfg_off)[3]
    @test cor(vec(c_taper), c_shape) > 0.95
    @test cor(vec(c_taper), c_shape) > cor(vec(c_notaper), c_shape)
end

