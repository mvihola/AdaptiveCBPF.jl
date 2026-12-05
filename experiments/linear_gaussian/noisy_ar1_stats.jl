using Statistics

include("noisy_ar1_model.jl") # kalman_smoother
include("../common/initial_sequence_estimator.jl")

function ar1_stats(X, scratch)
    T = length(X[1])

    X_ = only.(stack(X))
    kfs = kalman_smoother(scratch)
    
    # Integrated autocorrelation times
    asvar = zeros(T)
    for t = 1:T
        # Asymptotic variance estimators with known means
        asvar[t] = initial_sequence_estimator(X_[t,:]; mean=kfs.smooth_mean[t])
    end
    # IACT is asymptotic variance divided by variance
    iact = asvar ./ kfs.smooth_var
    
    # Estimated means
    est_mean = mapslices(mean, X_, dims=2)
    
    # Estimation error
    est_error = est_mean - kfs.smooth_mean
    
    # Normalised estimation error
    norm_error = est_error ./ sqrt.(kfs.smooth_var)

    (iact = iact, 
    est_mean = est_mean,
    est_error = est_error, 
    normalised_error = norm_error)
end
