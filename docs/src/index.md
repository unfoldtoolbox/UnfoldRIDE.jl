```@meta
CurrentModule = UnfoldRIDE
```

# UnfoldRIDE.jl Documentation

Welcome to the documentation for [UnfoldRIDE](https://github.com/unfoldtoolbox/UnfoldRIDE.jl), a re-implementation of the [RIDE](https://cns.hkbu.edu.hk/RIDE.html) algorithm in Julia with an extension to replace the RIDEs iterative decomposition with an [Unfold](https://github.com/unfoldtoolbox/Unfold.jl) deconvolution.

```@raw html
<div style="width:60%; margin: auto;">
</div>
```

## Key features

- Component Decomposition using the RIDE method
- C-Latency Estimation
- RIDE with an Unfold deconvolution

## Installation

```julia-repl
julia> using Pkg; Pkg.add("UnfoldRIDE")
```

For more detailed instructions please refer to [Installing Julia & Unfold Packages](https://unfoldtoolbox.github.io/UnfoldDocs/main/installation/).

## Usage example

```Julia
#config for ride algorithm
cfg = RideConfig(
    #sfreq is the sampling frequency of the data
    sfreq = 100,
    #ranges for the individual components have to be determined through manual inspection of the data
    s_range = [-0.1, 0.3],
    r_range = [0, 0.4],
    c_range = [-0.4, 0.4],
    tukey_window = [0.3, 0.8], # Defines the range in which a C component can be found; in relation to S onset
 formulas = [@formula(0 ~ 1), @formula(0 ~ 1), @formula(0 ~ 1)], # Formulas for S-C-R in UnfoldRIDE; ignored in ClassicRIDE
    #the range in which the initial peak estimation for the C component is performed
    c_estimation_range = [0.25, 0.55],
    #the range for one epoch
    epoch_range = [-0.1, 1]
)
#run the ride algorithm
resultsClassic = ride_algorithm(ClassicMode, data_noisy, evts_without_c, cfg)
resultsUnfold = ride_algorithm(UnfoldMode, data_noisy, evts_without_c, cfg)
```

## Where to start: Learning roadmap

### 1. First steps

🔗 [Data Simulation](10-data_simulation.md)

🔗 [Running UnfoldRIDE](11-running_ride.md)

### 2. Intermediate topics

📌 Goal:
🔗

### 3. Advanced topics

📌 Goal:
🔗

## Statement of need

TBD
