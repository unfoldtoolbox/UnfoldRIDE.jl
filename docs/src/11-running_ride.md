# Running Classic and Unfold RIDE

## Data preparation

If you want to use Classic/UnfoldRIDE we assume that your data has already been properly preprocessed.

> [!WARNING]
> Your data must absolutely be preprocessed before using UnfoldRIDE; noisy data can have a drastic influence on variable component estimation.

Additionaly, as opposed to the original [Matlab implementation of RIDE](https://github.com/guangouyang/RIDE), UnfoldRIDE works on continuous data (instead of epoched data). Thus your input data should typically be of `size() = channel x timepoints`. 

## Running Classic/ UnfoldRIDE

If you have your ```data``` and your ```evts_without_c::DataFrame``` we can define a suitable configuration for ride and run the algorithm. The ranges for the individual components have to be determined through manual observation of the data.

```julia
#minimal config for ride algorithm
cfg = RideConfig(
    sfreq = 100,
    s_range = [-0.1, 0.3],
    r_range = [0, 0.4],
    c_range = [-0.4, 0.4],
    tukey_window = [0.3, 0.8],
	c_estimation_range = [0.25, 0.55],
    epoch_range = [-0.1, 1]
)

#run the ride algorithm
#We only have one channel, so we only need the first entry from the results vector.
resultsClassic = ride_algorithm(ClassicMode, data_noisy, evts_without_c, cfg)[1]
resultsUnfold = ride_algorithm(UnfoldMode, data_noisy, evts_without_c, cfg)[1]
```

And that's it. The most important things to know about what happens:

- The C latencies are first estimated with Woody's method in the `c_estimation_range` (as the original RIDE does). The centre of this range is the C onset of the median trial, the `c_range` is placed around it.
- Then `iteration_limit` iterations of decomposition and latency update follow, the last one being the final pass on the unfiltered data. After the cross-correlation of the C component with the residue (data minus S and R) the latencies are updated with the help of the heuristics.
- The final components are baseline corrected, S gets the baseline level of the ERP and the C component absorbs the residue, see [The Config Struct](12-the_config_struct.md).

### Multichannel data
Pass a matrix of size `channels x timepoints` to estimate the C latencies from all channels: The cross-correlations are averaged over the channels, so all channels share one latency per trial (like in the original RIDE), the components are estimated per channel. `ClassicMode` returns one `RideResults` per channel; `UnfoldMode` returns `results, events, model`, where `results` has one entry per channel.

```julia
resultsClassic = ride_algorithm(ClassicMode, data, evts_without_c, cfg) # one RideResults per channel
resultsUnfold, evts_with_c, model = ride_algorithm(UnfoldMode, data, evts_without_c, cfg)
```

### Comparing with the original RIDE
The folder `dev` of the repository contains a script that runs the original MATLAB RIDE (`MATLAB_RIDE_export.m`) and one (`compare_with_matlab.jl`) that compares the latencies and components of both implementations on the sample data of the original RIDE.

Now, we can plot the results of both algorithm modes.

![Results for Classic and Unfold RIDE](https://github.com/unfoldtoolbox/UnfoldRIDE.jl/blob/main/docs/images/classicAndUnfoldTutorialResults.png "Results of running Classic and Unfold RIDE on the simulated dataset.")
<details>
<summary>Code used for Graph Creation</summary>

```julia
#plot the results
begin
    f = Figure(size = (1000, 400))

    #plot classic results
    ax = Axis(f[1, 1], yticks = -100:100, title="Classic RIDE")
    raw = lines!(resultsClassic.raw_erp; color = "black", linewidth = 3, label="ERP")
    s = lines!(resultsClassic.s_erp; color = "blue", label="S")
    c = lines!(resultsClassic.c_erp; color = "red", label="C")
    r = lines!(resultsClassic.r_erp; color = "green", label="R")
    
    #plot unfold results
    ax = Axis(f[1, 2], yticks = -100:100, title="Unfold RIDE")
    raw = lines!(resultsUnfold.raw_erp; color = "black", linewidth = 3, label="ERP")
    s = lines!(resultsUnfold.s_erp; color = "blue", label="S")
    c = lines!(resultsUnfold.c_erp; color = "red", label="C")
    r = lines!(resultsUnfold.r_erp; color = "green", label="R")
    axislegend(ax)

    display(f)
end
```
</details>