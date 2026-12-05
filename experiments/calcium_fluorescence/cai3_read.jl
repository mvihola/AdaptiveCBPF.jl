using MAT, JLD2

function cai3_read(data_id, cell_id; prefix=@__DIR__, drop_last=1)
    vars = matread(joinpath(prefix, "data.$(data_id).train.preprocessed.mat"))
    data = vars["data"][cell_id]
    
    F = data["calcium"][1:end-drop_last]
        
    # Scale to [0,1]:
    F = F .- minimum(F)
    F ./= maximum(F)

    N = Int.(data["spikes"][1:end-drop_last])

    # Time step:
    Δ = 1/data["fps"]

    # Time of data
    T = length(F)
    Ts = (1:T)*Δ

    F, N, Δ, Ts
end

# From the results of these: https://github.com/mvihola/CBPFCouplingPaperCodes/tree/main/paper-numerics/calcium_fluorescence
function cai3_parameters()
    ComponentVector(log_σ_F = -3.58062416287994, log_σ_C = -2.98821192365123, log_τ = 1.1056433424981922, logit_a = -2.7594494800345024, c_0 = 0.2256596061326319, log_p = -0.9652127746415134)
end