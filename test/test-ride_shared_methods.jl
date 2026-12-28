include("../src/ride/ride_shared_methods.jl")
include("../src/ride/ride_classic_methods.jl")
include("../src/ride/ride_unfold_methods.jl")

@testset "ride_shared_methods.jl" begin

    @testset "findxcorrpeak" begin
        d = UnfoldSim.pad_array(hanning(10), -35, 0)
        kernel = hanning(20)


        f = lineplot(d, title = "data + kernel")
        lineplot!(f, kernel)
        display(f)
        xc, m, onset = findxcorrpeak(d, kernel)
        display(lineplot(xc[1], title = "xcorr"))

        f = lineplot(d, title = "data + kernel corrected")
        lineplot!(f, vcat(zeros(m[1]), kernel))
        display(f)

        using Test
        @test findxcorrpeak(d, kernel)[2] == [30]
        @test findxcorrpeak(d, kernel; window = true)[2] == [30]
    end

    ## test heuristic1
    @testset "heuristic1" begin
        latencies_df = DataFrame(latency = [75, 33], fixed = [false, false])
        latencies_df_old = DataFrame(latency = [70, 30], fixed = [false, false])
        latencies_df_old_old = DataFrame(latency = [50, 40], fixed = [false, false])

        heuristic1_monoton_latency_changes!(
            latencies_df,
            latencies_df_old,
            latencies_df_old_old,
        )

        @test latencies_df.latency == [75, 30]
        @test latencies_df.fixed == [false, true]
    end

    @testset "heuristic1 converged" begin
        # no change in the latency (or in the previous latency) counts as converged
        latencies_df = DataFrame(latency = [70, 20, 31], fixed = [false, false, false])
        latencies_df_old = DataFrame(latency = [70, 30, 30], fixed = [false, false, false])
        latencies_df_old_old =
            DataFrame(latency = [60, 40, 30], fixed = [false, false, false])

        heuristic1_monoton_latency_changes!(
            latencies_df,
            latencies_df_old,
            latencies_df_old_old,
        )
        # no new change / continued decrease / no previous change
        @test latencies_df.latency == [70, 20, 30]
        @test latencies_df.fixed == [true, false, true]

        # fixed latencies are not touched
        latencies_df = DataFrame(latency = [75], fixed = [true])
        heuristic1_monoton_latency_changes!(
            latencies_df,
            DataFrame(latency = [70], fixed = [true]),
            DataFrame(latency = [75], fixed = [true]),
        )
        @test latencies_df.latency == [75]
    end

    @testset "heuristic3 epochs without peaks" begin
        # without any peak the latency stays untouched (heuristic 2 takes care of it)
        xc = [hanning(100) .* -1, vcat(zeros(30), hanning(40), zeros(30))]
        latencies_df = DataFrame(latency = [5, 7], fixed = [false, false])
        old = DataFrame(latency = [5, 7], fixed = [false, false])
        heuristic3_pick_closest_xcorr_peak!(latencies_df, old, xc)
        @test latencies_df.latency[1] == 5
        @test latencies_df.latency[2] in 50:51
    end

    ## test heuristic2
    @testset "heuristic2" begin
        epoch1 = reshape(vcat(zeros(100), hanning(100) .* -1), (1, :, 1))
        epoch2 = reshape(vcat(zeros(100), hanning(100)), (1, :, 1))
        data_epoched = cat(epoch1, epoch2, dims = 3)

        latencies_df = DataFrame(latency = [0, 100], fixed = [false, false])
        latencies_df_old = DataFrame(latency = [50, 60], fixed = [false, false])

        xc, xc_values = findxcorrpeak(data_epoched[1, :, :], hanning(100))
        latencies_df_old = copy(latencies_df)
        latencies_df.latency = copy(xc_values)

        xc = [hanning(100) .* -1, hanning(100)]

        rng = MersenneTwister(12345)
        heuristic2_randomize_latency_on_convex_xcorr!(
            latencies_df,
            latencies_df_old,
            xc,
            rng,
        )

        #check that latencies_df.latency was randomized during the heuristic
        @test latencies_df.latency != xc_values
        #the randomized latency is not fixed (it can change in the next iteration)
        @test latencies_df.fixed == [false, false]
        #the epoch with a peak keeps its latency
        @test latencies_df.latency[2] == xc_values[2]
    end

    @testset "heuristic2 distribution" begin
        # many epochs with a peak at a latency of ~50 and some without any peak
        rng = MersenneTwister(1)
        xc_peak = [vcat(zeros(30), hanning(40), zeros(30)) for _ = 1:50]
        xc_convex = [hanning(100) .* -1 for _ = 1:20]
        xc = vcat(xc_peak, xc_convex)
        latencies = vcat(round.(Int, 50 .+ 5 .* randn(rng, 50)), zeros(Int, 20))
        df = DataFrame(latency = copy(latencies), fixed = false)
        df_old = DataFrame(latency = copy(latencies), fixed = false)
        heuristic2_randomize_latency_on_convex_xcorr!(df, df_old, xc, MersenneTwister(2))
        random = df.latency[51:70]
        @test df.latency[1:50] == latencies[1:50]
        @test all(.!df.fixed)
        # drawn around the median of the epochs with a peak, with their standard deviation
        @test abs(median(random) - median(latencies[1:50])) < 5
        @test 0 < std(random) < 3 * std(latencies[1:50])

        # the random latencies are kept in the range covered by the cross correlation
        df = DataFrame(latency = copy(latencies), fixed = false)
        heuristic2_randomize_latency_on_convex_xcorr!(
            df,
            df_old,
            xc,
            MersenneTwister(2);
            onset = 100,
        )
        @test all(df.latency[51:70] .<= 0)

        # already fixed latencies are not touched
        df = DataFrame(latency = copy(latencies), fixed = vcat(falses(50), trues(20)))
        heuristic2_randomize_latency_on_convex_xcorr!(df, df_old, xc, MersenneTwister(2))
        @test df.latency == latencies
    end

    ## test heuristic3
    @testset "heuristic3" begin
        cfg = RideConfig(
            sfreq = 100,
            c_range = [-0.4, 0.4],
            s_range = [0, 0],
            r_range = [0, 0],
            c_estimation_range = [0.2, 1.2],
            tukey_window = [0.2, 0.8],
            epoch_range = [-0.3, 1.6],
        )
        #identical epochs with perfect match at 100 and subpar match at 300
        epoch1 = reshape(
            vcat(zeros(100), hanning(100), zeros(100), hanning(100) .* 0.9, zeros(100)),
            (1, :, 1),
        )
        epoch2 = reshape(
            vcat(zeros(100), hanning(100), zeros(100), hanning(100) .* 0.9, zeros(100)),
            (1, :, 1),
        )
        data_epoched = cat(epoch1, epoch2, dims = 3)

        #same latency for both epochs
        latencies_df = DataFrame(latency = [100, 100], fixed = [false, false])
        #201 is closer to the subpar 300 peak in the previous latencies, should trigger heuristic
        latencies_df_old = DataFrame(latency = [201, 200], fixed = [false, false])
        xc, xc_values, onset = findxcorrpeak(data_epoched[1, :, :], hanning(100))

        heuristic3_pick_closest_xcorr_peak!(
            latencies_df,
            latencies_df_old,
            xc;
            equality_threshold = 0.8,
            onset = onset,
        )

        @test latencies_df.latency == [300, 100]
        @test latencies_df.fixed == [false, false]
    end

    @testset "heuristic3 all peaks compete" begin
        # a large peak at 100 and a small one at 300, the previous latency is closer to the small one
        epoch = reshape(
            vcat(zeros(100), hanning(100), zeros(100), hanning(100) .* 0.3, zeros(100)),
            (1, :, 1),
        )
        data_epoched = cat(epoch, epoch, dims = 3)
        xc, xc_values, onset = findxcorrpeak(data_epoched[1, :, :], hanning(100))
        old = DataFrame(latency = [250, 250], fixed = [false, false])

        # default: all peaks compete, the nearest one is chosen
        latencies_df = DataFrame(latency = copy(xc_values), fixed = [false, false])
        heuristic3_pick_closest_xcorr_peak!(latencies_df, old, xc; onset = onset)
        @test latencies_df.latency == [300, 300]

        # only the peaks above 0.5 * maximum compete
        latencies_df = DataFrame(latency = copy(xc_values), fixed = [false, false])
        heuristic3_pick_closest_xcorr_peak!(
            latencies_df,
            old,
            xc;
            equality_threshold = 0.5,
            onset = onset,
        )
        @test latencies_df.latency == [100, 100]

        # the default of the config is that all peaks compete
        @test RideConfig(
            sfreq = 100,
            c_range = [-0.4, 0.4],
            s_range = [0, 0],
            r_range = [0, 0],
            c_estimation_range = [0.2, 1.2],
            tukey_window = [0.2, 0.8],
            epoch_range = [-0.3, 1.6],
        ).heuristic3_threshhold == 0.0
    end


    ## test heuristic4
    @testset "heuristic4" begin
        latencies_df = DataFrame(
            latency = [20, 30, 40, 50],
            fixed = [false, false, false, true],
            correlation = [0.5, 0.5, -Inf, 0.9],
        )
        latencies_df_old = DataFrame(
            latency = [10, 10, 10, 10],
            fixed = [false, false, false, true],
            correlation = [0.5, 0.5, -Inf, 0.9],
        )
        correlations = [0.6, 0.4, 0.1, 0.0]

        heuristic4_require_improved_correlation!(
            latencies_df,
            latencies_df_old,
            correlations,
        )
        # improved: accepted; not improved: previous latency; first value: always accepted; fixed: untouched
        @test latencies_df.latency == [20, 10, 40, 50]
        @test latencies_df.correlation == [0.6, 0.5, 0.1, 0.9]
        @test latencies_df.fixed == [false, false, false, true]
    end

    @testset "update_c_latencies! with heuristic4" begin
        cfg = RideConfig(
            sfreq = 100,
            s_range = [0, 0.4],
            r_range = [0, 0.4],
            c_range = [-0.2, 0.2],
            c_estimation_range = [0.2, 0.9],
            tukey_window = [0.2, 0.8],
            epoch_range = [-0.3, 1.6],
            heuristic1 = false,
            heuristic2 = false,
            heuristic3 = false,
        )
        # the cross correlation values of the first epoch get better, of the second one worse
        xc_first = [vcat(zeros(24), 0.5, zeros(25)), vcat(zeros(24), 0.5, zeros(25))]
        xc_second = [vcat(zeros(34), 0.8, zeros(15)), vcat(zeros(44), 0.3, zeros(5))]
        latencies_df = DataFrame(latency = [10, 10], fixed = false, correlation = -Inf)

        update_c_latencies!(latencies_df, nothing, nothing, xc_first, [25, 25], 0, cfg)
        @test latencies_df.correlation == [0.5, 0.5]
        @test diff(latencies_df.latency) == [0]
        prev = deepcopy(latencies_df)

        update_c_latencies!(latencies_df, prev, nothing, xc_second, [35, 45], 0, cfg)
        @test latencies_df.correlation == [0.8, 0.5]
        # the first latency moved (improved correlation), the second one was rejected and kept its latency
        @test diff(latencies_df.latency) == [5]
    end

    #test dspfilter
    @testset "dspfilter" begin
        xcorr_max = []
        xcorr_max_noisy = []
        for i = 1:10000
            data = vcat(zeros(100), hanning(100), hanning(100) .* -1)

            noisetype = PinkNoise(; noiselevel = 0.1)
            data_noisy = copy(data)

            # Add noise to data; this is a copy/paste from UnfoldSim.add_noise! for now because of a minor bug
            noise = simulate_noise(MersenneTwister(i), noisetype, prod(size(data_noisy)))

            noise = reshape(noise, size(data_noisy))

            # add noise to data
            data_noisy .+= noise

            data_filtered = dspfilter(data_noisy, 5, 100)

            xcorr_result = xcorr(normalize(data), normalize(data_filtered); padmode = :none)
            push!(xcorr_max, findmax(xcorr_result)[1])

            xcorr_noisy = xcorr(normalize(data), normalize(data_noisy); padmode = :none)
            push!(xcorr_max_noisy, findmax(xcorr_noisy)[1])
        end
        @test !(false in (xcorr_max .> 0.9))
        @test !(0 in (xcorr_max_noisy .< xcorr_max))
    end
end

@testset "prepare_epoch_info" begin
    cfg = RideConfig(
        sfreq = 100,
        s_range = [0, 0.4],
        r_range = [0, 0.4],
        c_range = [-0.2, 0.2],
        c_estimation_range = [0.2, 0.9],
        tukey_window = [0.2, 0.8],
        epoch_range = [-0.3, 1.6],
    )
    data = reshape(collect(1.0:1000.0), (1, :))

    # all epochs fully covered: nothing is dropped
    evts = DataFrame(event = ['S', 'R', 'S', 'R'], latency = [100, 150, 400, 480])
    data_epoched, evts_s, evts_r, evts_trimmed, n = prepare_epoch_info(data, evts, cfg)
    @test n == 2
    @test size(data_epoched) == (1, 191, 2)
    @test evts_trimmed == evts

    # the last S event is too close to the end of the data: the epoch (and its S and R
    # events) is dropped instead of looping forever
    evts = DataFrame(
        event = ['S', 'R', 'S', 'R', 'S', 'R'],
        latency = [100, 150, 400, 480, 950, 990],
    )
    data_epoched, evts_s, evts_r, evts_trimmed, n = prepare_epoch_info(data, evts, cfg)
    @test n == 2
    @test size(data_epoched, 3) == 2
    @test evts_s.latency == [100, 400]
    @test evts_r.latency == [150, 480]
    @test evts_trimmed.latency == [100, 150, 400, 480]

    # also works if the incomplete epoch is not the last one
    evts = DataFrame(event = ['S', 'R', 'S', 'R'], latency = [10, 60, 400, 480])
    _, evts_s, evts_r, evts_trimmed, n = prepare_epoch_info(data, evts, cfg)
    @test n == 1
    @test evts_s.latency == [400]
    @test evts_r.latency == [480]
    @test size(evts_trimmed, 1) == 2
end

@testset "filter_before" begin
    cfg = RideConfig(
        sfreq = 100,
        s_range = [0, 0.4],
        r_range = [0, 0.4],
        c_range = [-0.2, 0.2],
        c_estimation_range = [0.2, 0.9],
        tukey_window = [0.2, 0.8],
        epoch_range = [-0.3, 1.6],
    )
    rng = MersenneTwister(1)
    data = randn(rng, 3, 500)

    filtered, original = filter_before(data, cfg)
    @test size(filtered) == size(data)
    @test original == data
    # every channel is filtered on its own
    for c = 1:3
        @test filtered[c, :] ≈ dspfilter(data[c, :], 20, cfg.sfreq)
    end
    # vector input is still supported
    @test filter_before(data[1, :], cfg)[1] ≈ filtered[1, :]

    # no filtering if disabled
    cfg_nofilter = RideConfig(
        sfreq = 100,
        s_range = [0, 0.4],
        r_range = [0, 0.4],
        c_range = [-0.2, 0.2],
        c_estimation_range = [0.2, 0.9],
        tukey_window = [0.2, 0.8],
        epoch_range = [-0.3, 1.6],
        filtering = (true, false),
    )
    @test filter_before(data, cfg_nofilter)[1] == data
end

@testset "filter_epochs_before" begin
    cfg = RideConfig(
        sfreq = 100,
        s_range = [0, 0.4],
        r_range = [0, 0.4],
        c_range = [-0.2, 0.2],
        c_estimation_range = [0.2, 0.9],
        tukey_window = [0.2, 0.8],
        epoch_range = [-0.3, 1.6],
    )
    rng = MersenneTwister(3)
    raw = randn(rng, 2, 1000) .+ 5 # offset, kept in every epoch
    filtered, _ = filter_before(raw, cfg)
    evts_s = DataFrame(event = ['S', 'S'], latency = [101, 501])
    result = filter_epochs_before(filtered, raw, evts_s, cfg)
    @test size(result) == size(raw)
    # every epoch (-0.3 s to 1.6 s = 191 samples) is filtered on its own, its mean is kept
    for (c, s) in Iterators.product(1:2, evts_s.latency)
        epoch = (s-30):(s+160)
        @test result[c, epoch] ≈ lowpass_filter(raw[c, epoch], 20, cfg.sfreq)
        @test mean(result[c, epoch]) ≈ mean(raw[c, epoch]) atol = 0.01
    end
    # outside the epochs the continuous filter is kept
    outside = setdiff(1:1000, union(71:261, 471:661))
    @test result[:, outside] == filtered[:, outside]
    # no offset step at the epoch boundaries: the level (offset 5) is the same on both sides; with the mean removed
    # in the epoch the step would be about 5
    for c = 1:2, (inside, beyond) in ((71:80, 61:70), (252:261, 262:271))
        @test abs(mean(result[c, inside]) - mean(result[c, beyond])) < 1
    end
    # the epochs are the same as cut by Unfold.epoch
    epoched =
        Unfold.epoch(data = result, tbl = evts_s, τ = cfg.epoch_range, sfreq = cfg.sfreq)[1]
    @test epoched[1, :, 1] ≈ lowpass_filter(raw[1, 71:261], 20, cfg.sfreq)

    # overlapping epochs (71:261 and 171:361) are averaged where they overlap
    evts_overlap = DataFrame(event = ['S', 'S'], latency = [101, 201])
    result_overlap = filter_epochs_before(filtered, raw, evts_overlap, cfg)
    first_epoch = lowpass_filter(raw[1, 71:261], 20, cfg.sfreq)
    second_epoch = lowpass_filter(raw[1, 171:361], 20, cfg.sfreq)
    @test result_overlap[1, 71:170] ≈ first_epoch[1:100]
    @test result_overlap[1, 171:261] ≈ (first_epoch[101:191] .+ second_epoch[1:91]) ./ 2
    @test result_overlap[1, 262:361] ≈ second_epoch[92:191]
    # independent of the order of the events
    @test filter_epochs_before(filtered, raw, evts_overlap[[2, 1], :], cfg) ≈ result_overlap

    # epoch_mean_removal: like the original RIDE the mean of every epoch is removed
    cfg_demean = reconstruct(cfg, epoch_mean_removal = true)
    result_demean = filter_epochs_before(filtered, raw, evts_s, cfg_demean)
    for (c, s) in Iterators.product(1:2, evts_s.latency)
        epoch = (s-30):(s+160)
        @test result_demean[c, epoch] ≈
              lowpass_filter(raw[c, epoch], 20, cfg.sfreq) .- mean(raw[c, epoch])
    end
    @test result_demean[:, outside] == filtered[:, outside]
    # overlapping mean-free epochs are averaged as well
    result_demean_overlap = filter_epochs_before(filtered, raw, evts_overlap, cfg_demean)
    @test result_demean_overlap[1, 171:261] ≈
          (
        (first_epoch[101:191] .- mean(raw[1, 71:261])) .+
        (second_epoch[1:91] .- mean(raw[1, 171:361]))
    ) ./ 2

    # disabled
    cfg_off = reconstruct(cfg, epochwise_prefilter = false)
    @test filter_epochs_before(filtered, raw, evts_s, cfg_off) == filtered
    cfg_nofilter = reconstruct(cfg, filtering = (true, false))
    @test filter_epochs_before(filtered, raw, evts_s, cfg_nofilter) == filtered
end


@testset "multichannel latency estimation" begin
    kernel = hanning(20)
    # two epochs with the pattern at different latencies, the second channel has a 2x amplitude
    function make_epoch(latency)
        x = zeros(100)
        x[(latency+1):(latency+20)] = hanning(20)
        return x
    end
    d = zeros(2, 100, 2)
    for (e, latency) in enumerate([30, 60])
        d[1, :, e] = make_epoch(latency)
        d[2, :, e] = 2 .* make_epoch(latency)
    end
    kernel_two_channels = vcat(kernel', 2 .* kernel')

    xc, m, onset = findxcorrpeak(d, kernel_two_channels)
    @test m == [30, 60]
    @test onset == 20
    @test length(xc) == 2

    # one channel gives the same result as the single channel method
    xc1, m1, onset1 = findxcorrpeak(d[1:1, :, :], kernel_two_channels[1:1, :])
    xc_single, m_single, onset_single = findxcorrpeak(d[1, :, :], kernel)
    @test xc1 == xc_single
    @test m1 == m_single

    # the channels are averaged: a noisy channel does not change a clear peak in the other channel
    d_noisy = copy(d)
    d_noisy[2, :, :] .= 0
    @test findxcorrpeak(d_noisy, kernel_two_channels)[2] == [30, 60]
end

@testset "initial_peak_estimation multichannel" begin
    cfg = RideConfig(
        sfreq = 100,
        s_range = [0, 0.4],
        r_range = [0, 0.4],
        c_range = [-0.2, 0.2],
        c_estimation_range = [0.2, 1.2],
        tukey_window = [0.2, 0.8],
        epoch_range = [-0.3, 1.6],
        initial_latency_method = :peak,
    )
    # three trials, a peak at a different latency in each
    data = zeros(2, 1500)
    evts = DataFrame(event = 'S', latency = [300, 800, 1200])
    for (i, peak) in enumerate([60, 90, 120])
        data[1, evts.latency[i]-30+peak] = 1.0
        data[2, evts.latency[i]-30+peak] = -2.0
    end

    df = initial_peak_estimation(data, evts, cfg)
    @test df isa DataFrame
    @test size(df, 1) == 3
    @test df.fixed == [false, false, false]
    # both channels have the same peak positions, so the latencies equal the single channel ones
    @test df.latency == initial_peak_estimation(data[1, :], evts, cfg).latency
    # latencies of consecutive trials differ by the peak shifts
    @test diff(df.latency) == [30, 30]
end

@testset "update_c_latencies!" begin
    cfg = RideConfig(
        sfreq = 100,
        s_range = [0, 0.4],
        r_range = [0, 0.4],
        c_range = [-0.2, 0.2],
        c_estimation_range = [0.2, 0.9],
        tukey_window = [0.2, 0.8],
        epoch_range = [-0.3, 1.6],
        heuristic1 = false,
        heuristic2 = false,
        heuristic3 = false,
    )
    xc = [hanning(50), hanning(50)]
    latencies_df = DataFrame(latency = [10, 10], fixed = [false, true])
    # fixed latencies are not updated, all others are set to the maximum of the xcorr
    update_c_latencies!(latencies_df, nothing, nothing, xc, [25, 25], 0, cfg)
    # the latencies are centred on the nominal latency (their differences stay the same)
    @test diff(latencies_df.latency) == [-15]
    @test abs(median(latencies_df.latency) - c_nominal_start(cfg)) <= 0.5

    @testset "center_latencies!" begin
        df = DataFrame(latency = [10, 20, 33], fixed = false)
        center_latencies!(df, cfg)
        @test df.latency == [10, 20, 33] .- 20 .+ c_nominal_start(cfg)
        @test median(df.latency) == c_nominal_start(cfg)
    end
end


@testset "lowpass_filter and detrend_linear" begin
    sfreq = 100
    t = (0:299) ./ sfreq
    slow = sin.(2π .* 1 .* t)
    fast = sin.(2π .* 20 .* t)
    filtered = lowpass_filter(slow .+ fast, 4, sfreq)
    @test length(filtered) == 300
    # the fast oscillation is removed, the slow one stays (apart from the edges)
    @test cor(filtered[50:250], slow[50:250]) > 0.99
    @test maximum(abs.(filtered[50:250] .- slow[50:250])) < 0.1
    # works on short signals
    @test length(lowpass_filter(randn(MersenneTwister(1), 20), 4, sfreq)) == 20

    # linear trend is removed and the signal starts at zero
    x = 3 .+ 0.5 .* (1:100) .+ sin.(2π .* (1:100) ./ 50)
    y = detrend_linear(x, 0.2)
    @test abs(mean(y[1:20])) < 1e-10
    @test abs(mean(y[81:100]) - mean(y[1:20])) < 0.1 # the edges are on the same level
    @test maximum(abs.(y)) < 2
    # a window restricts the edges that determine the trend
    z = detrend_linear(x, 0.2; window = 21:80)
    @test abs(mean(z[21:32])) < 1e-8
    @test abs(mean(z[69:80]) - mean(z[21:32])) < 0.1
end

@testset "woody latency estimation" begin
    cfg = RideConfig(
        sfreq = 100,
        s_range = [0, 0.4],
        r_range = [0, 0.4],
        c_range = [-0.2, 0.2],
        c_estimation_range = [0.2, 0.9],
        tukey_window = [0.2, 0.8],
        epoch_range = [-0.3, 1.6],
    )
    @test cfg.initial_latency_method == :woody
    @test_throws AssertionError RideConfig(
        sfreq = 100,
        s_range = [0, 0.4],
        r_range = [0, 0.4],
        c_range = [-0.2, 0.2],
        c_estimation_range = [0.2, 0.9],
        tukey_window = [0.2, 0.8],
        epoch_range = [-0.3, 1.6],
        initial_latency_method = :nonsense,
    )
    # centre of c_estimation_range (0.55 s) + c_range[1] (-0.2 s), relative to the epoch start (-0.3 s)
    @test c_nominal_start(cfg) == round(Int, (0.55 + 0.3 - 0.2) * 100)

    # trials with a C-like bump at varying latencies (plus noise), two channels
    rng = MersenneTwister(42)
    n_trials = 40
    shifts = rand(rng, -15:15, n_trials)
    epoch_length = 191
    gap = 200
    data = zeros(2, gap + n_trials * (epoch_length + gap))
    evts = DataFrame(event = Char[], latency = Int[])
    for t = 1:n_trials
        epoch_start = gap + (t - 1) * (epoch_length + gap) + 1
        # epoch sample 86 is 0.55 s after the stimulus
        bump = [exp(-((i - (86 + shifts[t])) / 8)^2) for i = 1:epoch_length]
        data[1, epoch_start:(epoch_start+epoch_length-1)] =
            bump .+ 0.05 .* randn(rng, epoch_length)
        data[2, epoch_start:(epoch_start+epoch_length-1)] =
            -0.5 .* bump .+ 0.05 .* randn(rng, epoch_length)
        push!(evts, (event = 'S', latency = epoch_start + 30))
    end

    df = initial_peak_estimation(data, evts, cfg)
    @test size(df, 1) == n_trials
    @test df.fixed == fill(false, n_trials)
    # the latencies are centred on the nominal position ...
    @test abs(median(df.latency) - c_nominal_start(cfg)) <= 0.5
    # ... and follow the true shifts (relative to their median)
    @test cor(df.latency, shifts) > 0.9
    @test mean(abs.((df.latency .- median(df.latency)) .- (shifts .- median(shifts)))) < 2

    # the peak method finds the maximum, not centred
    cfg_peak = RideConfig(
        sfreq = 100,
        s_range = [0, 0.4],
        r_range = [0, 0.4],
        c_range = [-0.2, 0.2],
        c_estimation_range = [0.2, 0.9],
        tukey_window = [0.2, 0.8],
        epoch_range = [-0.3, 1.6],
        initial_latency_method = :peak,
    )
    df_peak = initial_peak_estimation(data[1, :], evts, cfg_peak)
    @test cor(df_peak.latency, shifts) > 0.9
    # bump maximum at epoch sample 86 + shift (1-based) => start of the c_range at (85 + shift) - 20
    @test mean(abs.(df_peak.latency .- (65 .+ shifts))) < 1
end


@testset "normalised and restricted xcorr" begin
    kernel = reshape(hanning(20), 1, :)
    x = zeros(120)
    x[41:60] = 10 .* hanning(20)
    x[81:100] = 10 .* hanning(20)
    data = reshape(x, 1, :, 1)

    xc, m, onset = findxcorrpeak(data, kernel; normalized = true)
    # the epoch contains two copies of the kernel, so the normalised correlation is well below 1 but positive
    @test maximum(xc[1]) ≤ 1.0
    @test maximum(xc[1]) > 0.4
    @test m[1] in (40, 80)

    # restrict the latencies the peak is searched in
    xc, m, onset = findxcorrpeak(data, kernel; lags = 60:100)
    @test m == [80]
    @test length(xc[1]) == 41
    @test onset == 1 - 60
    # index i of xc is latency i - onset
    @test xc[1][80+onset] == maximum(xc[1])

    # latencies outside of the possible range are ignored
    xc, m, onset = findxcorrpeak(data, kernel; lags = -100:5)
    @test length(xc[1]) == 5 + 19 + 1
    @test first(m) <= 5

    # curve_filter is applied to the cross-correlation before the range is selected
    xc, m, onset = findxcorrpeak(data, kernel; curve_filter = x -> -x, lags = 0:100)
    @test m[1] != 40 && m[1] != 80
end

@testset "c_search_range and c_pattern_matching" begin
    cfg = RideConfig(
        sfreq = 100,
        s_range = [0, 0.4],
        r_range = [0, 0.4],
        c_range = [-0.2, 0.2],
        c_estimation_range = [0.2, 0.9],
        tukey_window = [0.2, 0.8],
        epoch_range = [-0.3, 1.6],
    )
    # onset of C (centre of the c_range) in [0.2, 0.8] s => start of the window in [0.0, 0.6] s from the epoch start + 0.3 - 0.2
    @test c_search_range(cfg) == 30:90

    rng = MersenneTwister(7)
    n_trials = 30
    shifts = rand(rng, -15:15, n_trials)
    epoch_length = 191
    gap = 200
    data = zeros(1, gap + n_trials * (epoch_length + gap))
    evts = DataFrame(event = Char[], latency = Int[])
    for t = 1:n_trials
        epoch_start = gap + (t - 1) * (epoch_length + gap) + 1
        bump = [exp(-((i - (86 + shifts[t])) / 8)^2) for i = 1:epoch_length]
        drift = 0.02 .* (1:epoch_length) # slow linear drift in every epoch
        data[1, epoch_start:(epoch_start+epoch_length-1)] =
            bump .+ drift .+ 0.05 .* randn(rng, epoch_length)
        push!(evts, (event = 'S', latency = epoch_start + 30))
    end
    template = reshape([exp(-((i - 21) / 8)^2) for i = 1:41], 1, :)
    expected_latencies = 65 .+ shifts

    for filtering in ((true, true), (false, false))
        cfg_f = RideConfig(
            sfreq = 100,
            s_range = [0, 0.4],
            r_range = [0, 0.4],
            c_range = [-0.2, 0.2],
            c_estimation_range = [0.2, 0.9],
            tukey_window = [0.2, 0.8],
            epoch_range = [-0.3, 1.6],
            filtering = filtering,
        )
        xc, m, onset = c_pattern_matching(data, template, evts, cfg_f)
        @test length(xc) == n_trials
        @test length(xc[1]) == length(c_search_range(cfg_f))
        @test mean(abs.(m .- expected_latencies)) < 2
        # the curve is detrended after the normalised cross-correlation (like the original RIDE), so its values are
        # not bounded by 1, but every epoch has a clear positive peak
        @test all(isfinite, reduce(vcat, xc))
        @test all(maximum.(xc) .> 0)
    end

    # the template is an epoch with the C component at its expected position (zeros elsewhere), like the original RIDE
    cfg_nf = RideConfig(
        sfreq = 100,
        s_range = [0, 0.4],
        r_range = [0, 0.4],
        c_range = [-0.2, 0.2],
        c_estimation_range = [0.2, 0.9],
        tukey_window = [0.2, 0.8],
        epoch_range = [-0.3, 1.6],
        filtering = (false, false),
    )
    xc, m, onset = c_pattern_matching(data, template, evts, cfg_nf)
    epoched, _ =
        Unfold.epoch(data = data, tbl = evts, τ = cfg_nf.epoch_range, sfreq = cfg_nf.sfreq)
    epoched = Float64.(epoched)
    start = c_nominal_start(cfg_nf)
    for e in axes(epoched, 3)
        epoched[1, :, e] = detrend_linear(
            epoched[1, :, e],
            cfg_nf.taper_fraction;
            window = (start+1):(start+size(template, 2)),
        )
    end
    full_template = epoch_template(template, start, size(epoched, 2))
    xc_ref, m_ref, onset_ref = findxcorrpeak(
        epoched,
        full_template;
        normalized = true,
        lags = (first(c_search_range(cfg_nf))-start):(last(c_search_range(cfg_nf))-start),
        curve_filter = x -> detrend_linear(x, cfg_nf.taper_fraction),
        filter_lags = (-(size(epoched, 2)÷2)):(size(epoched, 2)÷2),
    )
    @test xc ≈ xc_ref
    @test m == m_ref .+ start
    @test onset == onset_ref - start
end

@testset "epoch_template" begin
    c = [1.0 2.0 3.0; 4.0 5.0 6.0]
    @test epoch_template(c, 2, 7) == [0 0 1 2 3 0 0; 0 0 4 5 6 0 0]
    # parts outside the epoch are cut off
    @test epoch_template(c, 5, 7) == [0 0 0 0 0 1 2; 0 0 0 0 0 4 5]
    @test epoch_template(c, -1, 4) == [2 3 0 0; 5 6 0 0]
end

@testset "clip_r_range" begin
    function cfg_with(; kwargs...)
        return RideConfig(;
            sfreq = 100,
            s_range = [0, 0.4],
            r_range = [-0.3, 0.3],
            c_range = [-0.2, 0.2],
            c_estimation_range = [0.2, 0.9],
            tukey_window = [0.2, 0.8],
            epoch_range = [-0.3, 1.6],
            kwargs...,
        )
    end
    evts_s = DataFrame(event = 'S', latency = [100, 400, 700])
    # median reaction time 0.5 s: the R window starts 0.2 s after the stimulus, nothing to limit
    evts_r = DataFrame(event = 'R', latency = [100, 400, 700] .+ [40, 50, 60])
    cfg = cfg_with()
    @test cfg.r_min_onset == 0.2
    @test clip_r_range(cfg, evts_s, evts_r).r_range == [-0.3, 0.3]

    # median reaction time 0.3 s: the window would start at 0 s, but may not start before 0.2 s
    evts_r = DataFrame(event = 'R', latency = [100, 400, 700] .+ [20, 30, 40])
    clipped = clip_r_range(cfg, evts_s, evts_r)
    @test clipped.r_range[1] ≈ -0.1
    @test clipped.r_range[2] == 0.3
    @test cfg.r_range == [-0.3, 0.3] # the config is not changed
    # other settings are kept
    @test clipped.sfreq == cfg.sfreq && clipped.epoch_range == cfg.epoch_range

    # disabled
    @test clip_r_range(cfg_with(r_min_onset = nothing), evts_s, evts_r).r_range ==
          [-0.3, 0.3]

    # the end of the window is limited to the epoch end (1.6 s) in any case
    cfg_long = cfg_with(r_range = [-0.3, 2.0], r_min_onset = nothing)
    evts_r = DataFrame(event = 'R', latency = [100, 400, 700] .+ [50, 50, 50])
    @test clip_r_range(cfg_long, evts_s, evts_r).r_range[2] ≈ 1.1
end

@testset "latencies_converged" begin
    df = DataFrame(latency = 1:100, fixed = vcat(trues(98), falses(2)))
    @test !latencies_converged(df)
    df.fixed[99] = true
    @test latencies_converged(df)
    @test !latencies_converged(df; fraction = 1.0)
    @test !latencies_converged(DataFrame(latency = 1:10, fixed = false))
end

@testset "stimulus_locked_component" begin
    cfg = RideConfig(
        sfreq = 100,
        s_range = [0, 0.4],
        r_range = [0, 0.4],
        c_range = [-0.2, 0.2],
        c_estimation_range = [0.2, 0.9],
        tukey_window = [0.2, 0.8],
        epoch_range = [-0.3, 1.6],
    )
    evts_s = DataFrame(event = 'S', latency = [300, 600])
    # the component is placed 30 and 50 samples after the stimuli
    evts_component = DataFrame(event = 'C', latency = [330, 650])
    sl = stimulus_locked_component(
        1000,
        evts_component,
        [1.0, 2.0, 3.0],
        [0.0, 0.02],
        evts_s,
        cfg,
    )
    @test length(sl) == 191
    # epoch sample 31 is the stimulus onset
    @test sl[61:63] ≈ [0.5, 1.0, 1.5]
    @test sl[81:83] ≈ [0.5, 1.0, 1.5]
    @test sum(abs, sl) ≈ 6.0
end

@testset "postprocess_components" begin
    function cfg_with(; kwargs...)
        return RideConfig(;
            sfreq = 100,
            s_range = [0, 0.4],
            r_range = [0, 0.4],
            c_range = [-0.2, 0.2],
            c_estimation_range = [0.2, 0.9],
            tukey_window = [0.2, 0.8],
            epoch_range = [-0.3, 1.6],
            kwargs...,
        )
    end
    rng = MersenneTwister(3)
    n = 191
    raw = randn(rng, n) .+ 3
    s, r, c, s_sl, r_sl, c_sl = [randn(rng, n) for _ = 1:6]
    bl = 31:50 # 0 to 0.2 s after the stimulus
    base(x) = x .- mean(x[bl])

    out = postprocess_components(raw, s, r, c, s_sl, r_sl, c_sl, cfg_with())
    residue = raw .- (base(s_sl) .+ base(r_sl) .+ base(c_sl))
    @test out.residue ≈ residue
    @test mean(out.r[bl]) ≈ 0 atol = 1e-10
    @test out.r ≈ base(r)
    # S gets the baseline level of the ERP
    @test mean(out.s[bl]) ≈ mean(raw[bl])
    @test out.s ≈ base(s) .+ mean(raw[bl])
    # C absorbs the residue
    @test out.c ≈ base(base(c) .+ residue)
    @test mean(out.c[bl]) ≈ 0 atol = 1e-10
    @test out.erp_new ≈ out.s .+ out.r .+ out.c
    # the stimulus-locked components explain the ERP (up to a constant)
    @test std((out.s_sl .+ out.r_sl .+ out.c_sl) .- raw) < 1e-10

    # the residue is only returned
    out2 = postprocess_components(
        raw,
        s,
        r,
        c,
        s_sl,
        r_sl,
        c_sl,
        cfg_with(residue_to_c = false),
    )
    @test out2.c ≈ base(c)
    @test out2.c_sl ≈ base(c_sl)
    @test out2.residue ≈ residue

    # no baseline correction
    out3 = postprocess_components(
        raw,
        s,
        r,
        c,
        s_sl,
        r_sl,
        c_sl,
        cfg_with(baseline_range = nothing),
    )
    @test out3.s == s
    @test out3.r == r
    @test out3.residue ≈ raw .- (s_sl .+ r_sl .+ c_sl)
    @test out3.c ≈ c .+ out3.residue

    @test_throws AssertionError cfg_with(baseline_range = [0.2, 0.0])
end

@testset "update_latencies_from_residue!" begin
    cfg = RideConfig(
        sfreq = 100,
        s_range = [0, 0.4],
        r_range = [0, 0.4],
        c_range = [-0.2, 0.2],
        c_estimation_range = [0.2, 0.9],
        tukey_window = [0.2, 0.8],
        epoch_range = [-0.3, 1.6],
        xcorr_lowpass = 8.0,
    )
    rng = MersenneTwister(11)
    n_trials = 25
    shifts = rand(rng, -15:15, n_trials)
    epoch_length = 191
    gap = 200
    residue = zeros(1, gap + n_trials * (epoch_length + gap))
    evts = DataFrame(event = Char[], latency = Int[])
    for t = 1:n_trials
        epoch_start = gap + (t - 1) * (epoch_length + gap) + 1
        bump = [exp(-((i - (86 + shifts[t])) / 8)^2) for i = 1:epoch_length]
        residue[1, epoch_start:(epoch_start+epoch_length-1)] =
            bump .+ 0.02 .* randn(rng, epoch_length)
        push!(evts, (event = 'S', latency = epoch_start + 30))
    end
    c_erp = reshape([exp(-((i - 21) / 8)^2) for i = 1:41], 1, :)

    latencies_df = DataFrame(
        latency = fill(c_nominal_start(cfg), n_trials),
        fixed = false,
        correlation = -Inf,
    )
    initial = deepcopy(latencies_df)
    history = (prev = deepcopy(latencies_df), prev_prev = nothing)

    history =
        update_latencies_from_residue!(latencies_df, history, residue, c_erp, evts, cfg)
    # the latencies follow the shifts (relative to their median)
    @test mean(
        abs.(
            (latencies_df.latency .- median(latencies_df.latency)) .-
            (shifts .- median(shifts)),
        ),
    ) < 3
    # the history contains the updated latencies and the initial estimate
    @test history.prev == latencies_df
    @test history.prev !== latencies_df
    @test history.prev_prev == initial
    # the correlation of every accepted latency is recorded (a peak of the detrended curve, not bounded by 1)
    @test all(isfinite, latencies_df.correlation)
    @test all(latencies_df.correlation .> 0)
    first_update = deepcopy(latencies_df)

    history =
        update_latencies_from_residue!(latencies_df, history, residue, c_erp, evts, cfg)
    @test history.prev_prev == first_update
    @test history.prev == latencies_df
    # the same data and template do not change the latencies anymore, so heuristic 1 fixes them
    @test latencies_df.latency == first_update.latency
    @test all(latencies_df.fixed)
end

@testset "lowpass_filter is a sharp frequency domain filter" begin
    sfreq = 500
    t = (0:399) ./ sfreq
    passed = sin.(2π .* 3 .* t)
    removed = sin.(2π .* 8 .* t)
    y = lowpass_filter(passed .+ removed, 4, sfreq)
    @test length(y) == 400
    # in the interior the 3 Hz oscillation is kept and the 8 Hz oscillation is removed
    @test std(y[100:300] .- passed[100:300]) < 0.05
    # the mean (offset) is kept
    @test lowpass_filter(fill(2.0, 100), 4, sfreq) ≈ fill(2.0, 100)
    @test_throws AssertionError lowpass_filter(randn(10), 300, sfreq)
end

@testset "findxcorrpeak filter_lags" begin
    kernel = reshape(hanning(20), 1, :)
    x = zeros(120)
    x[41:60] = hanning(20)
    data = reshape(x, 1, :, 1)

    # the curve filter (here: subtract the mean) is only applied to the part of the curve given by filter_lags
    curve_filter = c -> c .- mean(c)
    xc_part, m_part, onset_part =
        findxcorrpeak(data, kernel; curve_filter = curve_filter, filter_lags = 20:60)
    @test length(xc_part[1]) == 41
    @test onset_part == 1 - 20
    @test m_part == [40]
    xc_raw = findxcorrpeak(data, kernel)[1][1]
    part = xc_raw[(20+20):(60+20)] # index = latency + kernel length
    @test xc_part[1] ≈ part .- mean(part)

    # lags and filter_lags are combined: the peak search is limited to both
    xc_both, m_both, onset_both =
        findxcorrpeak(data, kernel; filter_lags = 20:60, lags = 30:50)
    @test length(xc_both[1]) == 21
    @test onset_both == 1 - 30
    @test m_both == [40]
    @test length(findxcorrpeak(data, kernel; filter_lags = 20:60, lags = 0:100)[1][1]) == 41
end

@testset "c_template_from_unfold" begin
    cfg = RideConfig(
        sfreq = 100,
        s_range = [0, 0.4],
        r_range = [0, 0.4],
        c_range = [-0.2, 0.2],
        c_estimation_range = [0.2, 0.9],
        tukey_window = [0.2, 0.8],
        epoch_range = [-0.3, 1.6],
    )
    n = 41
    bump = [exp(-((i - 21) / 6)^2) for i = 1:n]
    # an offset and a slope, as a deconvolution can produce (C does not go to zero at its window edges)
    c_erp = vcat((bump .+ 0.5 .+ 0.01 .* (1:n))', (2 .* bump .- 0.3)')
    template = c_template_from_unfold(c_erp, cfg)
    @test size(template) == size(c_erp)
    # the edges are tapered to zero
    @test all(abs.(template[:, [1, n]]) .< 1e-10)
    # every channel is detrended over its window and tapered, like the C component of ClassicMode
    taper = tukey(n, 2 * cfg.taper_fraction)
    for c = 1:2
        @test template[c, :] ≈ detrend_linear(c_erp[c, :], cfg.taper_fraction) .* taper
    end
    # the shape of the component is kept
    @test cor(template[1, :], bump) > 0.95
    # the input is not changed
    @test c_erp[1, 1] ≈ bump[1] + 0.5 + 0.01

    # no detrending/tapering with taper_fraction = 0
    @test c_template_from_unfold(c_erp, reconstruct(cfg, taper_fraction = 0.0)) === c_erp
end
