module AdaptiveCBPFAdaptiveParticleMCMCExt

using AdaptiveCBPF
using AdaptiveParticleMCMC

AdaptiveParticleMCMC._run_smc!(state::AdaptiveCBPFState, conditional=false) = AdaptiveCBPF._run_smc!(state, conditional)

AdaptiveParticleMCMC._run_csmc!(state::AdaptiveCBPFState, backward_sampling::Bool) = AdaptiveCBPF._run_csmc!(state, backward_sampling)

AdaptiveParticleMCMC._log_likelihood(state::AdaptiveCBPFState) = AdaptiveCBPF._log_likelihood(state)

AdaptiveParticleMCMC._pick_particle!(state::AdaptiveCBPFState) = AdaptiveCBPF._pick_particle!(state)

AdaptiveParticleMCMC._init_path_storage(state::AdaptiveCBPFState, nsim) = AdaptiveCBPF._init_path_storage(state, nsim)

AdaptiveParticleMCMC._save_reference!(::AdaptiveCBPFState) = nothing

AdaptiveParticleMCMC._copy_reference!(out, state::AdaptiveCBPFState) = AdaptiveCBPF._copy_reference!(out, state)

AdaptiveParticleMCMC._reference_log_likelihood(gstate::AdaptiveCBPFState) = AdaptiveCBPF._reference_log_likelihood(gstate)

# Implement adaptation into _post_iteration_hook!
AdaptiveParticleMCMC._post_iteration_hook!(state::AdaptiveCBPFState, i) = AdaptiveCBPF._adapt_number_of_particles!(state, i)

# Trigger for setting parameters:
AdaptiveParticleMCMC._set_model_param!(gstate::AdaptiveCBPFState, θ) = AdaptiveCBPF._set_model_param!(gstate, θ)

end