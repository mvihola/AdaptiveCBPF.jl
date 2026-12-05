using Distributions, Random

Random.seed!(12345)

x0 = [0.0]

mutable struct MyScratch
    μ::Float64
    ρ::Float64
    σ_x::Float64
    σ_y::Vector{Float64}
    y::Vector{Float64}
end
Base.copy(s::MyScratch) = MyScratch(s.μ, s.ρ, s.σ_x, copy(s.σ_y), copy(s.y))

# Function that mutates x at time k based on previous x_prev,
# using random number generator rng and scratch 
# This corresponds to random walk model with N(0,1) increments
function M!(x, rng, t, x_prev, scratch)
    s_prev = (t > 1) ? x_prev[] : 0.0
    σ_x = (t > 1) ? scratch.σ_x : scratch.σ_x/sqrt(1-scratch.ρ^2)
    x[] = rand(rng, Normal(scratch.μ + scratch.ρ*s_prev, σ_x))
    nothing
end

# Function that returns log density corresponding to M!
function logM(t, x_prev, x, scratch)
    s_prev = (t > 1) ? x_prev[] : 0.0
    σ_x = (t > 1) ? scratch.σ_x : scratch.σ_x/sqrt(1-scratch.ρ^2)
    logpdf(Normal(scratch.μ + scratch.ρ*s_prev, σ_x), x[])
end

function simulate!(scratch, rng=TaskLocalRNG())
    T = length(scratch.y)
    x = [[0.0] for _ in 1:T]
    x_ = x[1]
    for t = 1:T
        M!(x[t], rng, t, x_, scratch)
        x_ = x[t]
        scratch.y[t] = rand(rng, Normal(x_[], scratch.σ_y[t]))
    end
    x, scratch.y
end


# Log potential function value
function logG(t, x_prev, x, scratch) 
    logpdf(Normal(x[], scratch.σ_y[t]), scratch.y[t])
end 

function M_kalman!(x, rng, t, x_prev, scratch)
    s_prev = (t > 1) ? x_prev[] : 0.0
    σ_x = (t > 1) ? scratch.σ_x : scratch.σ_x/sqrt(1-scratch.ρ^2)
    m_x = scratch.μ + scratch.ρ*s_prev
    m_x_kalman, σ_x_kalman = posterior_normal(scratch.y[t], scratch.σ_y[t], m_x, σ_x)
    x[] = rand(rng, Normal(m_x_kalman, σ_x_kalman))
    nothing
end

# Function that returns log density corresponding to M!
function logM_kalman(t, x_prev, x, scratch)
    s_prev = (t > 1) ? x_prev[] : 0.0
    σ_x = (t > 1) ? scratch.σ_x : scratch.σ_x/sqrt(1-scratch.ρ^2)
    m_x = scratch.μ + scratch.ρ*s_prev
    m_x_kalman, σ_x_kalman = posterior_normal(scratch.y[t], scratch.σ_y[t], m_x, σ_x)
    logpdf(Normal(m_x_kalman, σ_x_kalman), x[])
end

# Log potential function value
function logG_kalman(t, x_prev, x, scratch) 
    s_prev = (t > 1) ? x_prev[] : 0.0
    σ_x = (t > 1) ? scratch.σ_x : scratch.σ_x/sqrt(1-scratch.ρ^2)
    m_x = scratch.μ + scratch.ρ*s_prev
    m_x_kalman, σ_x_kalman = posterior_normal(scratch.y[t], scratch.σ_y[t], m_x, σ_x)
    logpdf(Normal(x[], scratch.σ_y[t]), scratch.y[t]) + logpdf(Normal(m_x, σ_x), x[]) - logpdf(Normal(m_x_kalman, σ_x_kalman), x[])
end 


"""
    posterior_normal(y, sd_y, m, sd_x)

Posterior parameters for

    X ~ N(m, sd_x^2)
    Y | X ~ N(X, sd_y^2)

given an observation y.

Returns (μ, sd), where

    X | Y=y ~ N(μ, sd^2).
"""
function posterior_normal(y, sd_y, m, sd_x)
    v = sd_x^2
    s = sd_y^2

    post_var = v * s / (v + s)
    post_mean = (s * m + v * y) / (v + s)

    return post_mean, sqrt(post_var)
end

function kalman_smoother(model)
    (; y, μ, ρ, σ_x, σ_y) = model

    T = length(y)

    # Predicted and filtered means and variances
    a = Vector{Float64}(undef, T)
    R = similar(a)
    m = similar(a)
    P = similar(a)

    # Stationary initial distribution
    a[1] = μ
    R[1] = σ_x^2 / (1 - ρ^2)

    # Kalman filter
    for t in 1:T
        if t > 1
            a[t] = μ + ρ * (m[t-1] - μ)
            R[t] = ρ^2 * P[t-1] + σ_x^2
        end

        S = R[t] + σ_y[t]^2
        K = R[t] / S

        m[t] = a[t] + K * (y[t] - a[t])
        P[t] = (1 - K) * R[t]
    end

    # Rauch–Tung–Striebel smoother
    ms = copy(m)
    Ps = copy(P)

    for t in T-1:-1:1
        J = P[t] * ρ / R[t+1]
        ms[t] = m[t] + J * (ms[t+1] - a[t+1])
        Ps[t] = P[t] + J^2 * (Ps[t+1] - R[t+1])
    end

    return (
        filter_mean = m,
        filter_var  = P,
        smooth_mean = ms,
        smooth_var  = Ps,
    )
end
