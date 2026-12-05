import Statistics: mean
import LinearAlgebra: dot

# Linear model y = ax + b
mutable struct LinearModel
    a::Float64
    b::Float64
end

# Void constructor
LinearModel() = LinearModel(1.0, 1.0)

# Evaluate the linear model at point x
value(lm::LinearModel, x) = lm.a + lm.b*x

# Evaluate the derivative of the linear model at x
dvalue(lm::LinearModel, λ) = lm.b

# Fit to data (linear regression, y_i = a x_i + b + ε_i);
# enforcing a >= 0 by default.
function fit!(lm::LinearModel, x, y; positive_intercept = true)
    n = length(y)
    @assert length(x) == n

    # Ordinary least squares:
    mx = mean(x)
    my = mean(y)

    num = zero(eltype(x))
    den = zero(eltype(x))

    @inbounds @simd for i in 1:n
        dx = x[i] - mx
        num += dx * (y[i] - my)
        den += dx * dx
    end
    a = my - lm.b * mx

    if (positive_intercept && (a < 0))
        # If want positive intercept but OLS gave negative, enforce:
        lm.a = zero(eltype(x))
        lm.b = dot(x,y) / dot(x,x)
    else
        # The original OLS estimate
        lm.b = num / den
        lm.a = a
    end

    lm
end

# Obvious copy methods:
import Base: copy, copy!
copy(lm::LinearModel) = LinearModel(lm.a, lm.b)
function copy!(dest::LinearModel, src::LinearModel)
    dest.a = src.a
    dest.b = src.b
    dest
end