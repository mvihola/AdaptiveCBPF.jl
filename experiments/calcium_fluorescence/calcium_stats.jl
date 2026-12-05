include("../common/initial_sequence_estimator.jl")

function calcium_stats(X, scr)
    allCs = hcat([[x.C for x in X_] for X_ in X]...)
    allNs = hcat([[x.N for x in X_] for X_ in X]...)
    Ns_mean = mapslices(mean, allNs, dims=2)[:]
    Cs_mean = mapslices(mean, allCs, dims=2)[:]
    Ns_var = mapslices(var, allNs, dims=2)[:]
    Cs_var = mapslices(var, allCs, dims=2)[:]
    
    Cs_qs = mapslices(x -> quantile(x, [0.05,0.5,0.95]), allCs, dims=2)
    Cs_med = Cs_qs[:,2]
    Cs_upper = Cs_qs[:,3]
    Cs_lower = Cs_qs[:,1]

    T = length(X[1])
    # Integrated autocorrelation times
    asvar_Ns = zeros(T)
    asvar_Cs = zeros(T)
    for t = 1:T
        # Asymptotic variance estimators with known means
        asvar_Ns[t] = initial_sequence_estimator(allNs[t,:])
        asvar_Cs[t] = initial_sequence_estimator(allCs[t,:])
    end

    # Final sample residuals
    residuals = scr.y - allCs[:,end] 

    (N_est=Ns_mean, C_est=Cs_mean, 
    N_var=Ns_var, C_var=Cs_var,
    N_asvar=asvar_Ns, C_asvar=asvar_Cs,
    C_med=Cs_med, C_lower=Cs_lower, C_upper=Cs_upper,
    residuals=residuals)
end
