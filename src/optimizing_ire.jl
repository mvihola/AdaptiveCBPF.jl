# Probability of rejection (1 + δN)^{-1}:
rejection_probability(t, δ) = 1.0/(1.0 + δ*t)

# (Approximate) inverse relative efficiency:
# IRE(N) = (1+ϵ(N))/(1-ϵ(N))cost(N)
# where ϵ(N) = the probability of rejection
# and cost(N) = a + bN
@inline function ire(t, δ, cost) 
    e = rejection_probability(t, δ)
    (1.0+e)/(1.0-e)*value(cost, t)
end

# Derivative of IRE wrt. t (up to a positive denumerator)
function d_ire(t, δ, cost)
    e = rejection_probability(t, δ)
    dvalue(cost, t)*(1.0 - e^2) - 2δ*e^2*value(cost, t)
end

# Function which finds the minimum of IRE (for generic cost)
function minimise_ire(δ, cost, Nmax::Int, Nmin::Int=1)
    Nl = Nmin; Nr = Nmax
    @assert Nr-Nl >= 1
    d_ire_l = d_ire(Nl, δ, cost)
    d_ire_r = d_ire(Nr, δ, cost)
    if d_ire_l < 0 && d_ire_r > 0
        # Standard case: bisection search
        while Nr-Nl > 1
            Nm = Nl + div(Nr-Nl, 2)
            d_ire_m = d_ire(Nm, δ, cost)
            if d_ire_m > 0
                Nr = Nm
            else
                Nl = Nm
            end
        end
    end
    ire_l = ire(Nl, δ, cost)
    ire_r = ire(Nr, δ, cost)
    if ire_l > ire_r
        return Nr
    else
        return Nl
    end
end

# Special case of linear cost (unique closed form minimiser):
function minimise_ire(δ, cost::LinearModel, Nmax::Int, Nmin::Int=1)
    if δ <= 0.0
        return Nmin
    end

    # Minimum of the continuous objective:
    λ_opt = sqrt(2*cost.a/(δ*cost.b))

    # The candidate solutions:
    Nl = max(Nmin, min(Nmax, floor(Int, λ_opt)))
    Nr = max(Nmin, min(Nmax, ceil(Int, λ_opt)))
    ire_l = ire(Nl, δ, cost)
    ire_r = ire(Nr, δ, cost)

    if ire_l > ire_r
        return Nr
    else
        return Nl
    end
end
