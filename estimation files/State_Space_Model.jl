module state_space_model

export simulate_data, standardize_data, get_model_spec, get_state_space

include("import_packages.jl")


# Import the models
using Main.Slanted_L_Exo
using Main.Slanted_L_Endo
using Main.KimNelson





#########################
# Get Model Specification
#########################

function get_model_spec(model)
    if model == "Slanted L Exo"
        return Slanted_L_Exo.model_specs()
    elseif model == "Slanted L Endo"
        return Slanted_L_Endo.model_specs()
    elseif model == "Kim Nelson"
        return KimNelson.model_specs()
    else
        error("Unknown model specification: $model")
    end
end

#########################
# Get State-Space Matrices
#########################

function get_state_space(model, θ)
    if model == "Slanted L Exo"
        return Slanted_L_Exo.state_space(θ)
    elseif model == "Slanted L Endo"
        return Slanted_L_Endo.state_space(θ)    
    elseif model == "Kim Nelson"
        return KimNelson.get_state_space(θ)

    else
        error("Unknown model specification: $model")
    end
end

#########################
# Simulation Function
#########################

function rand_draw(dim, Σ; rng=Random.GLOBAL_RNG)
    draws = zeros(dim)
    nonzero_variances = findall(i -> abs(Σ[i,i]) > 0, 1:dim)
    if !isempty(nonzero_variances)
        Σ_sub = Σ[nonzero_variances, nonzero_variances]
        draws[nonzero_variances] = rand(rng, MvNormal(zeros(length(nonzero_variances)), Σ_sub))
    end
    return draws
end

function simulate_data(model, θ, n_obs; X)
    # Retrieve state-space matrices from the state-space function.
    Z, H, d, T, R, Q, c = get_state_space(model, θ)
    println("Z: ", Z)
    println("H: ", H)
    println("d: ", d)
    println("T: ", T)
    println("R: ", R)
    println("Q: ", Q)
    println("c: ", c)
    
    state_dim = size(T, 1)
    obs_dim = size(Z, 1)
    
    # Initialize arrays.
    α = zeros(state_dim, n_obs)
    y = zeros(obs_dim, n_obs)
    
    α_current = zeros(state_dim)
    for t in 1:n_obs
        # Update state using the exogenous regressors from rows 2:end.
        α_current = T * α_current + c * X[2:end, t] + R * rand(MvNormal(zeros(size(Q, 1)), Q))
        # α_current = T * α_current + R * rand(MvNormal(zeros(size(Q, 1)), Q))
        α[:, t] = α_current
        
        # Simulate measurement:
        ϵ = rand_draw(obs_dim, H)
        # Use the first row of X as a dummy to choose the correct Z slice.
        D_t = X[1, t]
        Z_current = Z[:, :, Int(D_t) + 1]
        # Z_current = Z[:, :, 1]
        y[:, t] = d * X[2:end, t] + Z_current * α_current + ϵ
        # y[:, t] = Z_current * α_current + ϵ
    end
    return y, α
end


#########################
# Standardise (First differences of) Data 
#########################

function standardize_data(y)
    n_vars, n_obs = size(y)
    y_std = similar(y)
    σy = zeros(n_vars)
    
    # Loop over each variable (row)
    for j in 1:n_vars
        s = std(diff(y[j, :]))
        σy[j] = s
        y_std[j, :] = y[j, :] ./ s
    end
    
    return y_std, σy
end

end  # module state_space_model
