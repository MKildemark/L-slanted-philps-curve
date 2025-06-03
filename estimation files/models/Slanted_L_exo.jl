

########################
# Wave Cycle Kinked Philips Curve
########################

module Slanted_L_Exo

export state_space, model_specs

using LinearAlgebra

function state_space(θ)
    # Unpack parameters:
    δ₁    = θ[1]
    δ₂    = θ[2]
    β     = θ[3]
    γ     = θ[4]
    β₋₁   = θ[5]
    ρ     = θ[6]     # damping factor for the cycle
    λ     = θ[7]     # frequency for the cycle
    σ_y   = θ[8]
    σ_π   = θ[9]
    σ_μ   = θ[10]    # variance for local trend shock
    σ_ψ   = θ[11]    # variance for cycle shocks

    # Measurement equations:
    # Equation for y_t: y_t = τ_t + ψ_t + ε_t^y, where α_t = [τ_t, μ_t, ψ_t, ψ_t*]
    row1 = [1.0, 0.0, 1.0, 0.0]
    # Equation for π_t: π_t = (δ₁ + δ₂ D_t) ψ_t + β π_t^E + γ v_t + β₋₁ π_{t-1} + ε_t^π.
    # (Only the first cycle component ψ_t enters here.)
    row2_0 = [0.0, 0.0, δ₁, 0.0]         # if D = 0
    row2_1 = [0.0, 0.0, δ₁ + δ₂, 0.0]     # if D = 1

    # Construct Z as a 3D array with two slices (to allow for time variation via a dummy)
    Z = Array{Float64,3}(undef, 2, 4, 2)
    Z[1, :, 1] = row1
    Z[2, :, 1] = row2_0
    Z[1, :, 2] = row1
    Z[2, :, 2] = row2_1

    # d matrix for additive exogenous terms in the π equation.
    # For the y equation, there is no exogenous effect.
    # (Measurement regressors for π are assumed to be in rows 2–4 of X.)
    d = [0.0    0.0    0.0;
         β      γ      β₋₁]
    
    # Measurement noise covariance:
    H = [σ_y^2   0.0;
         0.0    σ_π^2]

    # State transition matrix:
    # The local linear trend is for (τ, μ), and the cycle uses a cosine–sine representation for (ψ, ψ*).
    T_state = [1.0   1.0    0.0            0.0;
               0.0   1.0    0.0            0.0;
               0.0   0.0    ρ*cos(λ)       ρ*sin(λ);
               0.0   0.0   -ρ*sin(λ)       ρ*cos(λ)]
    
    # R maps the shocks to the state vector.
    # Here we assume three independent shocks:
    # • A shock for the trend (μ) with variance σ_μ²,
    # • Two shocks for the cycle (ψ and ψ*) with variance σ_ψ².
    R = [0.0   0.0   0.0;
         1.0   0.0   0.0;
         0.0   1.0   0.0;
         0.0   0.0   1.0]
    
    # State noise covariance:
    Q = [σ_μ^2    0.0      0.0;
         0.0     σ_ψ^2     0.0;
         0.0      0.0     σ_ψ^2]
    
    # No exogenous effect in the state equation.
    c = zeros(4, 3)  # dimensions set to match the expected interface
    
    # Diffuse initialization: assume τ and μ are nonstationary.
    P_diffuse = zeros(4, 4)

    
    return Z, H, d, T_state, R, Q, c, P_diffuse
end

function model_specs()
    θ_elements = ["δ₁", "δ₂", "β", "γ", "β₋₁", "ρ", "λ", "σ_y", "σ_π", "σ_μ", "σ_ψ"]
    α_elements = ["τₜ", "μₜ", "ψₜ", "ψₜ*"]

    # True parameter values (these can be adjusted to reflect your preferred calibration)
    θ_true = [0.5, 4.0, 0.3, 0.1, -0.1, 0.8, 0.1, 0.1, 0.1, 0.01, 0.1]

    support = [
     0.0   Inf;     # δ₁
     0.0   Inf;    # δ₂
     0.0   Inf;    # β
     0.0   Inf;    # γ
     0.0   Inf;    # β₋₁
         0.0    1.0;    # ρ (damping factor)
         0.0    π;      # λ (frequency)
         0.0    Inf;    # σ_y
         0.0    Inf;    # σ_π
         0.0    Inf;    # σ_μ
         0.0    Inf     # σ_ψ
    ]
    
    prior_distributions = (
            "inverse_gamma",       # δ₁
            "inverse_gamma",       # δ₂
            "inverse_gamma",       # β
            "inverse_gamma",      # γ
            "inverse_gamma",      # β₋₁
            "uniform",       # ρ
            "uniform",       # λ
            "inverse_gamma", # σ_y
            "inverse_gamma", # σ_π
            "inverse_gamma", # σ_μ
            "inverse_gamma"  # σ_ψ
    )

    prior_hyperparameters = [
      1e-6    1e-6;  # δ₁
       1e-6    1e-6;   # δ₂ 
       1e-6    1e-6; # β
       1e-6    1e-6;  # γ
       1e-6    1e-6;  # β₋₁
         0.0    1.0;  # ρ
         0.0    π;   # λ
         1e-6    1e-6;  # σ_y
         1e-6    1e-6;  # σ_π
         1e-6    1e-6;  # σ_μ
         1e-6    1e-6   # σ_ψ
    ]
    
    prior_info = (
        support = support,
        distributions = prior_distributions,
        parameters = prior_hyperparameters
    )
    
    return (θ_elements = θ_elements, α_elements = α_elements, θ_true = θ_true, prior_info = prior_info)
end

end  # module


