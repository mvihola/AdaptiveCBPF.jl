using ResamplingsVaryingNs

default_resampling(N_max) = UnbiasedResamplingScheme(
        Resampling{:systematic}(N_max; 
            randomisation=:circular, 
            order=:partition,
            intent=:conditional); 
        threshold=0.75)

state_defaults = (resampling = default_resampling(N_max),)