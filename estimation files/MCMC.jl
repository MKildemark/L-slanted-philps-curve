module MCMC

export MCMC_estimation, MCMC_estimation_parallel

include("import_packages.jl")


using Main.state_space_model
using Main.kalman
using Main.ms_kalman




#########################
# Helpers to Transform Parameters from Unbounded to Bounded
#########################
function θ_bounded_above_and_below(Γ, a, b)
    θ = (a + b*exp(Γ)) / (1 + exp(Γ))
    log_jac = log(b - a) + Γ - 2*log(1 + exp(Γ))
    return θ, log_jac
end

function θ_bounded_below(Γ, a)
    θ = exp(Γ) + a
    log_jac = Γ
    return θ, log_jac
end

function θ_unbounded(Γ)
    θ = Γ
    log_jac = 0
    return θ, log_jac
end

#########################
# Helpers to Transform Parameters from Bounded to Unbounded (for initial guess)
#########################
function Γ_bounded_above_and_below(θ, a, b)
    return log((θ - a) / (b - θ))
end

function Γ_bounded_below(θ, a)
    return log(θ - a)
end

function Γ_unbounded(θ)
    return θ
end

#########################
# Helpers for Prior Densities
#########################
function normal(θ, a, b)
    -log(sqrt(2*π*b)) - ((θ - a)^2) / (2*b)
end

function inverse_gamma(θ, a, b)
    if θ < 0
        return -Inf
    end
    a*log(b) - lgamma(a) - (a+1)*log(θ) - b/θ
end

function beta(θ, a, b)
    if θ < 0 || θ > 1
        return -Inf
    end
    (a-1)*log(θ) + (b-1)*log(1-θ) - lgamma(a) - lgamma(b) + lgamma(a+b)
end

function uniform(θ, a, b)
    if θ < a || θ > b
        return -Inf
    end
    -log(b - a)
end

#########################
# Transformations Between Bounded and Unbounded
#########################
function transform_to_bounded(Γ, support)
    θ = zeros(length(Γ))
    log_jac = zeros(length(Γ))
    for i in eachindex(Γ)
        if support[i,1] == -Inf && support[i,2] == Inf
            θ[i], log_jac[i] = θ_unbounded(Γ[i])
        elseif isfinite(support[i,1]) && support[i,2] == Inf
            θ[i], log_jac[i] = θ_bounded_below(Γ[i], support[i,1])
        else
            θ[i], log_jac[i] = θ_bounded_above_and_below(Γ[i], support[i,1], support[i,2])
        end
    end
    return θ, log_jac
end

function transform_to_unbounded(θ, support)
    Γ = zeros(length(θ))
    for i in eachindex(θ)
        if support[i,1] == -Inf && support[i,2] == Inf
            Γ[i] = Γ_unbounded(θ[i])
        elseif support[i,1] == 0 && support[i,2] == Inf
            Γ[i] = Γ_bounded_below(θ[i], support[i,1])
        else
            Γ[i] = Γ_bounded_above_and_below(θ[i], support[i,1], support[i,2])
        end
    end
    return Γ
end


#########################
# Priors and Sampling
#########################
function priors(θ, prior_distributions, prior_parameters)
    logp = 0
    for i in eachindex(θ)
        if prior_distributions[i] == "normal"
            p = normal(θ[i], prior_parameters[i, 1], prior_parameters[i, 2])
        elseif prior_distributions[i] == "inverse_gamma"
            p = inverse_gamma(θ[i], prior_parameters[i, 1], prior_parameters[i, 2])
        elseif prior_distributions[i] == "beta"
            p = beta(θ[i], prior_parameters[i, 1], prior_parameters[i, 2])
        elseif prior_distributions[i] == "uniform"
            p = uniform(θ[i], prior_parameters[i, 1], prior_parameters[i, 2])
        end
        logp += p
    end
    return logp
end

function sample_from_prior(prior_info; rng=Random.GLOBAL_RNG)
    n_params = length(prior_info.distributions)
    θ = zeros(n_params)
    for i in 1:n_params
        dist_type = prior_info.distributions[i]
        a = prior_info.parameters[i, 1]
        b = prior_info.parameters[i, 2]
        lb = prior_info.support[i, 1]+1e-4
        ub = prior_info.support[i, 2]-1e-4
        if dist_type == "normal"
            θ[i] = rand(rng, Normal(a, b))
        elseif dist_type == "inverse_gamma"
            # θ[i] = rand(rng, InverseGamma(a, b))
            θ[i] = rand(rng, Uniform(0.1, 2.0)) # sample from inverse gamma will give inf due to infinite right tail and create problems   
        elseif dist_type == "beta"
            θ[i] = rand(rng, Beta(a, b))
        elseif dist_type == "uniform"
            θ[i] = rand(rng, Uniform(a, b))
        else
            error("Unknown prior distribution: $dist_type")
        end
        # ensure that θ is within the support
        θ[i] = clamp(θ[i], lb, ub)
    end
    return θ
end





#########################
# MCMC Estimation
#########################

function run_chain(chain_id, model, y, X, prior_info,
                            a1, P1;
                            iter_init     = 20_000,
                            iter_rec      = 20_000,
                            ω             = 0.10,
                            accept_target = 0.23,
                            rng           = Random.GLOBAL_RNG,
                            do_print      = true,
                            filter = "kalman")

    # --------- dimensions and helpers --------------------------------
    dimθ     = size(prior_info.support,1)          # #parameters
    k        = size(P1,1)                          # state dimension
    Tobs     = size(y,2)                           # sample length


    # --------- initial values ----------------------------------------
    θ        = sample_from_prior(prior_info; rng)
    Γ        = transform_to_unbounded(θ, prior_info.support)
    θ, logjac= transform_to_bounded(Γ, prior_info.support)

    if filter == "kalman"
        logL, _, _ =
        diffuse_kalman_filter(model, y, X, θ, a1, P1;
                                     rng       = rng)
    elseif filter == "switching kalman"
        logL, _, _, _,_ = ms_kalman_filter(model, y, θ, a1, P1; X=X)
    else
        error("Unknown filter type: $filter")
    end
    
  

    logpθ    = priors(θ, prior_info.distributions, prior_info.parameters)
    logpost  = logL + logpθ + sum(logjac)


    # --------- RAM proposal matrices ---------------------------------
    Sθ       = sqrt(ω) * Matrix{Float64}(I, dimθ, dimθ)          # full lower‑tri

    # --------- STORAGE ------------------------------------------------
    θ_chain_init = zeros(iter_init, dimθ)  # for burn‑in
    θ_chain  = zeros(iter_rec, dimθ)     # for sampling
    α_draws  = zeros(iter_rec, k, Tobs)
    π_draws = zeros(iter_rec, 2, Tobs)  # for switching kalman filter
  

    accθ_init     = zeros(iter_init)           
    accθ     = zeros(iter_rec)

    # progress bars
    pb1 = do_print ? Progress(iter_init, desc = "Burn‑in (chain $chain_id)") : nothing
    pb2 = do_print ? Progress(iter_rec,  desc = "Sampling (chain $chain_id)") : nothing

    # ================================================================
    for s in 1:(iter_init + iter_rec)
        burn  = (s ≤ iter_init)              # burn‑in indicator
        rec_i = s - iter_init                # index for storage



        # ================================================================
        #  1.  parameters  θ
        # ================================================================
        Uθ            = randn(rng, dimθ)
        Γ_cand        = Γ + Sθ * Uθ
        θ_cand, ljac_cand =
            transform_to_bounded(Γ_cand, prior_info.support)

        if filter == "kalman"
            # ---- Kalman filter for candidate parameters ----------------
            logL_cand, _, _ =
                diffuse_kalman_filter(model, y, X, θ_cand, a1, P1;
                                     rng       = rng)
        elseif filter == "switching kalman"
            # ---- Switching Kalman filter for candidate parameters ------
            logL_cand, _, _, _, _ =
                ms_kalman_filter(model, y, θ_cand, a1, P1; X=X)
        end
 
        logpθ_cand    = priors(θ_cand, prior_info.distributions,
                               prior_info.parameters)
        logpost_cand  = logL_cand + logpθ_cand + sum(ljac_cand)
        # ================================================================
        accepted_θ    = log(rand(rng)) < (logpost_cand - logpost)
        if accepted_θ
            Γ      = Γ_cand
            θ      = θ_cand
            logjac = ljac_cand
            logL   = logL_cand
            logpθ  = logpθ_cand
            logpost= logpost_cand
        end
        if !burn;  accθ[rec_i] = accepted_θ;  else; accθ_init[s] = accepted_θ; end

        # ---- RAM update of Σ_θ during burn‑in ------------------------
        if burn
            U²  = dot(Uθ, Uθ)
            η   = min(1, (s^(-2/3))*dimθ)
            update = I + η * (accepted_θ - accept_target) * (Uθ * Uθ') / U²
            Sθ  = cholesky(Symmetric(Sθ * update * Sθ')).L
        end

        # ================================================================
        #  3.  store draws *after* burn‑in
        # ================================================================
        if !burn
            θ_chain[rec_i, :] .= θ

            # one trajectory of α_t via simulation smoother
            if filter == "kalman"
                _, α_samp, _ =
                    diffuse_kalman_filter(model, y, X, θ, a1, P1;
                                         do_smooth = true,
                                         do_sim_smooth = true,
                                          rng       = rng)
            elseif filter == "switching kalman"
            _, _, _,π_samp, α_samp=
                _ = ms_kalman_filter(model, y, θ, a1, P1; X=X, do_smooth = false)
            π_draws[rec_i, :, :] .= π_samp
            end
     
            α_draws[rec_i, :, :] .= α_samp
        else 
            θ_chain_init[s, :] .= θ
        end


        # progress bar tick
        if do_print
            burn ? next!(pb1) : next!(pb2)
        end
    end
    # ================================================================

    # ----------------- pack up ---------------------------------------
    acc_rec = accθ
    acc_init = accθ_init

    # store π draws for switching kalman filter
    return (; θ_chain = θ_chain,
                θ_chain_init = θ_chain_init,
                α_draws  = α_draws,
                π_draws  = π_draws,
                acc_rec  = acc_rec,
                acc_init = acc_init)

end


#######################################################################
#  MCMC_estimation – sequential
#######################################################################

function MCMC_estimation(model, y, X,
                         prior_info_collection,
                         a1, P1;
                         iter_init      = 20_000,
                         iter_rec       = 20_000,
                         ω              = 0.10,
                         accept_target  = 0.25,
                         n_chains       = length(prior_info_collection),
                         rng_seed       = Random.GLOBAL_RNG,
                         filter         = "kalman",
                         do_print       = true)

    # ---------- problem dimensions -----------------------------------
    dimθ      = size(prior_info_collection[1].support, 1)
    state_dim = size(P1,1)
    Tobs      = size(y,2)

    # ---------- OUTPUT containers  -----------------------------------
    θ_chain  = zeros(iter_rec, dimθ,        n_chains)
    θ_chain_init = zeros(iter_init, dimθ,        n_chains)
    α_draws  = zeros(iter_rec, state_dim, Tobs, n_chains)
    π_draws  = zeros(iter_rec, 2, Tobs, n_chains) # for switching kalman filter

    # acc_rec may have one or two columns depending on nc_states
    acc_rec  = nothing                       # will allocate after first run
    acc_init = nothing                      # will allocate after first run
    # -----------------------------------------------------------------
    for chain in 1:n_chains
    local_rng = MersenneTwister(rng_seed + chain-1)

        res = run_chain(chain, model,
                                               y, X,
                                               prior_info_collection[chain],
                                               a1, P1;
                                               iter_init     = iter_init,
                                               iter_rec      = iter_rec,
                                               ω             = ω,
                                               accept_target = accept_target,
                                               rng           = local_rng,
                                               do_print      = do_print,
                                               filter = filter)

        # allocate acc_rec container once we know its column size
        if chain == 1
            acc_cols     = size(res.acc_rec, 2)
            acc_rec  = zeros(iter_rec, acc_cols, n_chains)
            acc_init = zeros(iter_init, acc_cols, n_chains)
        end

        # ---------------- store results ------------------------------
        θ_chain[:, :,        chain] = res.θ_chain
        θ_chain_init[:, :, chain] = res.θ_chain_init
        α_draws[:, :, :,     chain] = res.α_draws
        π_draws[:, :, :,     chain] = res.π_draws
        acc_rec[:, :,        chain] = res.acc_rec
        acc_init[:, :, chain] = res.acc_init
    end

    return θ_chain, θ_chain_init, α_draws, π_draws, acc_rec, acc_init
end




end # module MCMC