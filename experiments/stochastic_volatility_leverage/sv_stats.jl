using Statistics

include("../common/initial_sequence_estimator.jl")

function sv_stats(out, scratch; thin = 100)
    X = only.(stack(out.X))
    X_asvar = mapslices(initial_sequence_estimator, X, dims=2)
    X_mean = mapslices(mean, X, dims=2)
    X_var = mapslices(var, X, dims=2)
    X_qs = mapslices(x -> quantile(x, [0.05,0.25,0.5,0.75,0.95]), X, dims=2)
    return (theta_accepted = out.acc, 
    proposal_cholesky = Matrix(out.adapt_state.L.L),
    X_asvar = X_asvar,
    X_mean = X_mean,
    X_var = X_var,
    X_qs = X_qs,
    Theta = copy(out.Theta))
end