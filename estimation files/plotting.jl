module plotting


export plot_posteriors, plot_states, state_percentile, plot_acceptance_paths, plot_regime_probs

include("import_packages.jl")


function state_percentile(α_draws; lower_quantile=0.025, upper_quantile=0.975)
    # α_draws: (n_draws, state, time, n_chains)
    n_draws, state_dim, time_dim, n_chains = size(α_draws)
    
    # Move n_chains next to n_draws for reshaping
    α_perm = permutedims(α_draws, (1, 4, 2, 3))  # (n_draws, n_chains, state, time)
    
    # Combine n_draws and n_chains into one dimension
    α_flat = reshape(α_perm, n_draws * n_chains, state_dim, time_dim)  # (total_draws, state, time)
    
    # Compute mean across draws
    α_mean = dropdims(mean(α_flat, dims=1), dims=1)  # (state, time)
    
    # Compute quantiles across draws
    α_ci = mapslices(x -> quantile(x, [lower_quantile, upper_quantile]), α_flat; dims=1)  # (2, state, time)
    
    return α_mean, α_ci
end







#########################
#  Plot Posteriors
#########################

function plot_posteriors(θ_elements, θ_chain_all, prior_info_collection, n_chains;
                         ncols=3)

    # Vector to store individual parameter plots.
    plots_vec = []
    npars = length(θ_elements)

    for i in 1:npars
        p = plot(title = "$(θ_elements[i])", xlabel = "Value", ylabel = "Density")
        
        # Plot the posterior density and prior if MCMC is enabled.
        if θ_chain_all !== nothing
            for j in 1:n_chains
                samples = θ_chain_all[:, i, j]
                density!(p, samples, linewidth = 2)
                
                # Define a range for the prior density.
                xs = range(minimum(samples), maximum(samples), length = 200)
                # xs = range(0.0, 1.0, length = 200)
                dist_type = prior_info_collection[j].distributions[i]
                hp1 = prior_info_collection[j].parameters[i, 1]
                hp2 = prior_info_collection[j].parameters[i, 2]
                prior = if dist_type == "uniform"
                    Uniform(hp1, hp2)
                elseif dist_type == "beta"
                    Beta(hp1, hp2)
                elseif dist_type == "normal"
                    Normal(hp1, hp2)
                elseif dist_type == "inverse_gamma"
                    InverseGamma(hp1, hp2)
                else
                    error("Unknown prior distribution: $dist_type")
                end
                plot!(p, xs, pdf.(prior, xs), color = :black, linestyle = :dash)
            end
        end
        
        # Append the current plot to the vector.
        push!(plots_vec, p)
    end

    # Compute the number of rows needed based on the specified number of columns.
    nrows = ceil(Int, npars / ncols)
    
    # Combine the individual plots into a single layout.
    combined_plot = plot(plots_vec..., layout = (nrows, ncols), size = (1000, 300*nrows))    
    return combined_plot
end






#########################
#  Plot States Function 
#########################
function plot_states(α_elements, α_draws_all, y,
    overlay_series, states_to_plot, 
    noise_states; 
    ncols=1)

    plots_vec = []
    T_obs = size(y, 2)
    line_styles = [:dash, :dashdotdot, :dashdot]
    
    # Number of chains is now the 4th dimension of α_draws_all
    n_chains = size(α_draws_all, 4)

    for idx in states_to_plot
        if idx == 0
            # --- Noise Plot ---
            p = plot(title="Noise", xlabel="Time", ylabel="Value")
            if α_draws_all !== nothing
                for ch in 1:n_chains
                    # Extract the chain-specific draws: (n_draws, state, time)
                    chain_draws = α_draws_all[:, :, :, ch]
                    
                    # Sum over noise states (for each draw and time)
                    sum_states = sum(chain_draws[:, noise_states, :], dims=2)  # result is (n_draws, 1, time)
                    
                    # Compute noise as observed y[1, :] minus the summed states
                    noise_draws = reshape(y[1, :], 1, T_obs) .- dropdims(sum_states, dims=2)
                    
                    # Compute mean and credible intervals for the noise draws
                    noise_mean = dropdims(mean(noise_draws, dims=1), dims=1)
                    noise_ci = mapslices(x -> quantile(x, [0.025, 0.975]), noise_draws, dims=1)
                    
                    plot!(p, noise_mean,
                          ribbon=(noise_mean .- noise_ci[1, :], noise_ci[2, :] .- noise_mean),
                          fillalpha=0.3, label="Error (chain $ch)")
                end
            end
          
        else
            # --- Individual State Plot ---
            state_label = α_elements[idx]
            p = plot(title="$state_label", xlabel="Time", ylabel="Value")

            if α_draws_all !== nothing
                for ch in 1:n_chains
                    # Extract chain-specific draws: (n_draws, state, time)
                    chain_draws = α_draws_all[:, :, :, ch]
                    
                    # Compute mean and credible intervals for this chain's draws
                    chain_mean = dropdims(mean(chain_draws, dims=1), dims=1)    # dimensions: (state, time)
                    chain_ci = mapslices(x -> quantile(x, [0.025, 0.975]), chain_draws, dims=1)  # dimensions: (2, state, time)
                    
                    plot!(p, chain_mean[idx, :],
                          ribbon=(chain_mean[idx, :] - chain_ci[1, idx, :], chain_ci[2, idx, :] - chain_mean[idx, :]),
                          fillalpha=0.2, label="Estimated $state_label (chain $ch)")
                end
            end

            if !isempty(overlay_series) && haskey(overlay_series, idx)
                for (i, (series, lab)) in enumerate(overlay_series[idx])
                    plot!(p, series, label=lab, linestyle=line_styles[mod1(i, length(line_styles))])
                end
            end

        end

        push!(plots_vec, p)
    end

    # Determine layout based on the number of columns.
    nrows = ceil(Int, length(plots_vec) / ncols)
    combined_plot = plot(plots_vec..., layout=(nrows, ncols), size=(1000, 300 * nrows))
    
    return combined_plot
end


#################
## Plot acceptance rate
#################

function plot_acceptance_paths(acc_rec; phase = "reccursion")
    iter_rec, n_blocks, n_chains = size(acc_rec)
    iters = collect(1:iter_rec)

    p = plot(title = "Cumulative Acceptance – $(phase) phase",
             xlabel = "Iteration",
             ylabel = "Cumulative acceptance rate")

    # sensible labels when we have 1 or 2 blocks
    block_labels = n_blocks == 1 ? ["θ"] : ["z", "θ"]

    for chain in 1:n_chains
        for b in 1:n_blocks
            acc_path = cumsum(acc_rec[:, b, chain]) ./ iters
            lbl = "Chain $(chain), $(block_labels[b])"
            plot!(p, iters, acc_path, label = lbl)
        end
    end
    display(p)
end

#########################
## Plot regime probabilities
#########################
function plot_regime_probs(π_draws_all; regime::Int = 2, ncols::Int = 1)
    @assert regime == 1 || regime == 2 "regime must be 1 or 2"
    n_draws, _, T_obs, n_chains = size(π_draws_all)

    p = plot(title = "Pr(regime=$(regime))",
             xlabel = "Time", ylabel = "Probability", legend=false, size = (1000, 300))

    for ch in 1:n_chains
        chain_draws = π_draws_all[:, regime, :, ch]               # (n_draws, time)
        mean_path   = dropdims(mean(chain_draws, dims=1), dims=1) # (time)
        ci_path     = mapslices(x -> quantile(x, [0.025,0.975]), chain_draws; dims=1)


        plot!(p, mean_path,
              ribbon = (mean_path .- ci_path[1,:], ci_path[2,:] .- mean_path),
              color = :steelblue, alpha = 0.4, label = "Chain $ch")
    end
    return p
end


end  # module plotting
