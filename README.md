# AdaptiveCBPF.jl

AdaptiveCBPF.jl is a Julia module which implements a conditional backward sampling particle filter (CBPF) as originally suggested by Nick Whiteley in the discussion of [(Andrieu, Doucet & Holenstein, 2010)](https://doi.org/10.1111/j.1467-9868.2009.00736.x), but with varying number of particles (over time indices of the model). In particular, the module provides implementations of methods which tune the time-varying number of particles automatically as suggested in [arXiv:2611.36478](https://arxiv.org/abs/2611.36478).

If you are interested to repeat the experiments in the paper [arXiv:2611.36478](https://arxiv.org/abs/2611.36478), see the instrcutions in [experiments](experiments). If you want to test the adaptive CBPF algorithms with your own model, follow the instructions below.

## Install the package

If you want to use the package for your own model, you can install the package in Julia as follows:

```julia
using Pkg
Pkg.add(url="https://github.com/mvihola/AdaptiveCBPF.jl")
```

## Quick start

The adaptive CBPF is used for sampling from the smoothing distribution of the form:
$$
    \pi(x_{1:T}) \propto M_1(x_1)G_1(x_1) \prod_{t=2}^T M_t(x_{t-1}, x_t) G_t(x_{t-1}, x_t),
$$
where $M_1$ and $(M_t)_{t\ge 2}$ are the initial probability density and Markov transition densities, and $G_t$ are non-negative potential functions.

The necessary ingredients in the implementation are as follows:

* `particle`: A prototype particle, that is, the type of the variable $x_t$ above. Must be mutable and of type `T` having the following methods:
    - `Base.similar(particle::T)` creates a new variable of the same type
    - `Base.copyto!(dest::T, src::T)` copies the contents of `src` to `dest`
* `scratch`: The 'scratch space', that is, any parameters, data, and/or working space necessary for the implementation. Will be input to all functions defining the model. Must have a `copy` method, so that `copy(scratch)` creates a copy of `scratch` (for each thread; most importantly, any variables which may be mutated must be duplicated).
* `M!`: Function that simulates from $M_t(x_{t-1}, \;\cdot\;)$: `M!(x, rng, t, x_prev, scratch)` and writes the simulated value to `x`, with `x_prev` holding $x_{t-1}$.
* `logM`: Function that returns the value of $\log M_t(x_{t-1}, x_t)$ when called as `logM(t, x_prev, x, scratch)`. Note that with $t=1$, the function must not use `x_prev` at all.
* `logG`: Function that returns the value of $\log G_t(x_{t-1}, x_t)$ with the same syntax as `logM`.

Here's an example of $(M_t)$ which correspond to a random walk model with $N(0,1)$ increments and $(G_t)$ stem from likelihoods of the noisy observations $Y_t \sim N(X_t + \mu, 1)$, where $\mu\in\R$ is an offset parameter (mean).

```julia
using AdaptiveCBPF, Distributions, Random
Random.seed!(12345)

# Type for particle state 
# Must be mutable; must have Base.similar:
mutable struct MyParticle
    s::Float64
end
Base.similar(::MyParticle) = MyParticle(0.0)
Base.copyto!(dest::MyParticle, src::MyParticle) = (dest.s = src.s; nothing)

x0 = MyParticle(0.0)

# If you do not wish to define a custom type, you can also replace
# the above by just the following:
#using ComponentArrays
#x0 = ComponentVector(s=0.0)

# Type for (thread-specific) scratch storage (and e.g. data, parameters)
# Must have void constructor
mutable struct MyScratch
    μ::Float64
    y::Vector{Float64}
end
Base.copy(s::MyScratch) = MyScratch(s.μ, copy(s.y))

# Use synthetic data from the model:
x = cumsum(randn(T)); const y = x + randn(T)
# Scratch space contains reference to data:
scratch = MyScratch(0.0, y)

# To avoid defining a custom type MyScratch as above, you could simply use:
#scratch = ComponentVector(μ=0.0, y=y)

# Function that mutates x at time k based on previous x_prev,
# using random number generator rng and scratch 
# This corresponds to random walk model with N(0,1) increments
function M!(x, rng, t, x_prev, scratch)
    s_prev = (t > 1) ? x_prev.s : 0.0
    x.s = rand(rng, Normal(s_prev, 1.0))
    nothing
end

# Function that returns log density corresponding to M!
function logM(t, x_prev, x, scratch)
    s_prev = (t > 1) ? x_prev.s : 0.0
    logpdf(Normal(s_prev, 1.0), x.s)
end

# Log potential function value
function logG(t, x_prev, x, scratch) 
    logpdf(Normal(x.s + scratch.μ, 1.0), scratch.y[t])
end

# Tips for writing the functions M!, logM and logG (for performance):
# * Prefer pure functions (that only rely on inputs; put data to scratch)
# * Avoid heap allocations and/or type changes

# Test run: N particles, n iterations, time series length T
N_max=64; T=10; n=10000

# AdaptiveCBPFState data structures
state = AdaptiveCBPFState(T, N_max, x0, scratch, M!, logG, logM)

# Which Ns are timed:
N_values = [2,4,8,16,32,64]
# How many iterations each:
n_iter = 1000

# Timing (to determine cost):
timing!(state, N_values, n_iter)

# Run the adaptive CBPF for n iterations:
n = 10_000
X = adaptive_csmc(state, n)

# Optional: visualise quantiles:
#using Plots, Statistics
#Xs = hcat([[x.s for x in xs] for xs in X]...)
#plot(mapslices(quantile, Xs, dims=2), label=nothing, color=:black)
#plot!(x, color=:blue, label="x_t"); scatter!(y, color=:red, label="y_t")
```

## With ResamplingsVaryingNs.jl

The current version of the package only includes the option of using (the original) multinomial (conditional) resampling every step according to the weights defined by the potential $G_t$. Other resampling schemes are possible via supplying a `AdaptiveCBPF.ResamplingScheme` object via the `resampling` keyword argument. The object should have methods `resample!`, `conditional_resample!`, `sample_index` and `new_log_weight`.

In particular, there is a ready-made interface to [ResamplingsVaryingNs.jl](https://github.com/mvihola/ResamplingsVaryingNs.jl), with the helper `UnbiasedResamplingScheme`, that can be used to create a valid resampling scheme from any of the unbiased conditional resampling schemes defined in `ResamplingsVaryingNs.jl`; for instance the conditional systematic resampling (with mean partial prior order and circular post-randomisation); see [Karppinen, Singh & Vihola (2024)](https://doi.org/10.1080/10618600.2023.2231514):

```julia
# To install ResamplingsVaryingNs.jl, run these:
#using Pkg; Pkg.add(url = "https://github.com/mvihola/ResamplingsVaryingNs.jl")
using ResamplingsVaryingNs

# The specific resampling used in the paper's experiments:
rs = UnbiasedResamplingScheme(
        Resampling{:systematic}(N_max;
            randomisation=:circular, # Circular randomisation
            order=:partition,        # Mean partial order
            intent=:conditional);    # We want conditional resampling
        threshold=0.75)              # ESS threshold for non-uniform weight resampling

# Resampling is defined in AdaptiveCBPFState:
stateSyst = AdaptiveCBPFState(T, N_max, x0, scratch, M!, logG, logM; resampling=rs)

# Repeat timing & simulation with this resampling scheme:
timing!(stateSyst, N_values, n_iter)
X = adaptive_csmc(stateSyst, n)
```

## With AdaptiveParticleMCMC.jl

If you want to use AdaptiveCBPF.jl within particle Gibbs, you can use the interface to [AdaptiveParticleMCMC.jl](https://github.com/mvihola/AdaptiveParticleMCMC.jl) as illustrated below.

```julia
# If you have not installed AdaptiveParticleMCMC, run these commands before:
# using Pkg; # Pkg.add(url="https://github.com/mvihola/AdaptiveParticleMCMC.jl")
using AdaptiveParticleMCMC

# Parameter is just the mean; define initial value:
theta0 = [0.0]

# Prior log-density
log_prior(theta) = -.5theta[]^2

# Parameter update function: modify scratch to match current parameter values
set_parameters!(scratch, theta) = (scratch.μ = theta[1]; nothing)

# The parameter update function is supplied when creating the state:
state = AdaptiveCBPFState(T, N_max, x0, scratch, M!, logG, logM; set_param! = set_parameters!)

# Always initialise the adaptation state (SMC initialisation & reset adaptation) before:
initialise_adaptive_csmc!(state)

# Now we may run the adaptive particle Gibbs to infer μ:
out_pg = adaptive_pg(theta0, log_prior, state, n)

# Optional: Histogram of the posterior samples of μ
#histogram(out_pg.Theta[:])
```
