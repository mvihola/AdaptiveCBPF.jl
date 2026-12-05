
# Experiments in the paper

This folder contains the code for the experiments reported in the [paper](https://arxiv.org/abs/2611.36478).

## Before running the code

Clone the repository to your own computer and launch Julia in this folder (`experiments`):

```sh
julia
```

Then, the following commands in Julia should install the required dependencies:

```julia
using Pkg
Pkg.activate(".")
Pkg.instantiate()
```

## Inspect data and recreate plots

The raw result data files (in [JLD2](https://juliadocs.org/juliadocs.org/docs/JLD2/) format) will be available in a GitHub release. With the result data files extracted to `experiments` folder, the plots in the paper may be recreated by running the following commands in Julia:

```julia
include("linear_gaussian/noisy_ar1_plots.jl")
include("calcium_fluorescence/cai3_plots.jl")
include("stochastic_volatility_leverage/sv_plots.jl")
```

## Re-run the experiments in the paper

Before running the experiments, you need to:

* download the data file `data.3.train.preprocessed.mat` into the folder `experiments/calcium_fluorescence` from [crcns.org](https://crcns.org/data-sets/methods/cai-3)

After this is done, you may re-run the simulations in the experiments using these shell scripts:

* [noisy_ar1_scenario_bootstrap_N126.sh](noisy_ar1_scenario_bootstrap_N126.sh)
* [noisy_ar1_scenario_bootstrap_N76_375.sh](noisy_ar1_scenario_bootstrap_N76_375.sh)
* [noisy_ar1_scenario_bootstrap.sh](noisy_ar1_scenario_bootstrap.sh)
* [noisy_ar1_scenario_kalman_N14_175.sh](noisy_ar1_scenario_kalman_N14_175.sh)
* [noisy_ar1_scenario_kalman_N40.sh](noisy_ar1_scenario_kalman_N40.sh)
* [noisy_ar1_scenario_kalman.sh](noisy_ar1_scenario_kalman.sh)
* [cai3_scenario_adapt.sh](cai3_scenario_adapt.sh)
* [cai3_scenario_fixed_N27.sh](cai3_scenario_fixed_N27.sh)
* [sv_scenario_adapt.sh](sv_scenario_adapt.sh)
* [sv_scenario_fixed_N43.sh](sv_scenario_fixed_N43.sh)

These are [Slurm](https://slurm.schedmd.com/overview.html) scripts, and should be modified for your compute cluster. They take some time to run.

Alternatively, you should be able to run these in any Linux/Macos, by running the command from each file that immediately follows the line that starts with `srun`. Note that you may want to change the number of threads `-t 14` to something appropriate for your own system.

Running the shell scripts overwrite the existing result JLD2 files, so that running the plots as instructed above should recreate similar plots from new data.

> Some plots involve hard-coded adjustments, which may produce artefacts. Changes necessary to rectify these should be obvious.
