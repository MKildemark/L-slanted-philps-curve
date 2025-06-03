

module KimNelson

export get_state_space, model_specs

using LinearAlgebra

############################
# 1. State‑space generator #
############################


function get_state_space(θ::AbstractVector)
    φ1, φ2 = θ[1], θ[2]
    ξ      = θ[3]
    σu0, σu1 = θ[4], θ[5]
    σv0, σv1 = θ[6], θ[7]
    σw       = θ[8]
    p        = θ[9]
    q        = θ[10]
    σy0, σy1 = θ[11], θ[12]

    # -- Markov transition matrix and steady‑state probs --
    trans_mat = [ p       1-p ;
                  1-q     q  ]
    denom = 2 - p - q
    π0_ss = [ (1-q)/denom , (1-p)/denom ]

    # Dimensions
    k = 4   # [τ, g, c, c(-1)]
    n = 1   # observed y

    # -------------------------------
    # Measurement (same both regimes)
    # -------------------------------
    Z  = [1.0  0.0  1.0  0.0]
    Z0 = Z;   Z1 = Z

    
    H0 = [σy0^2]
    H1 = [σy1^2]
    d0 = d1 = zeros(n)

    # -------------------------------
    # Transition matrix (common)
    # -------------------------------
    T = [1.0  1.0   0.0  0.0;
         0.0  1.0   0.0  0.0;
         0.0  0.0   φ1   φ2 ;
         0.0  0.0   1.0  0.0]
    T0 = T1 = T

    # Shock selector R (common) for η_t = [v_t, w_t, u_t]
    R = [1.0  0.0  0.0;
         0.0  1.0  0.0;
         0.0  0.0  1.0;
         0.0  0.0  0.0]
    R0 = R1 = R

    # Regime‑specific Q
    Q0 = diagm([σv0^2, σw^2, σu0^2])
    Q1 = diagm([σv1^2, σw^2, σu1^2])

    # Deterministic pluck term ξ in regime 1 only
    c0 = zeros(k)
    c1 = [0.0, 0.0, ξ, 0.0]

    # Diffuse prior (here set to zeros so user can supply P1)
    P_diffuse = zeros(k, k)

    return Z0,Z1, H0,H1, d0,d1, T0,T1, R0,R1, Q0,Q1, c0,c1, P_diffuse,
           trans_mat, π0_ss
end

################################
# 2. Spec sheet & priors       #
################################

function model_specs()
    θ_elems = ["φ₁", "φ₂", "ξ", "σ_u0", "σ_u1", "σ_v0", "σ_v1", "σ_w", "p", "q", "σ_y0", "σ_y1"]
    α_elems = ["τ", "g", "c", "c(-1)"]

    θ_true  = [0.8, -0.1, -0.01,  0.005, 0.02,  0.001, 0.002, 0.0005,
               0.95, 0.90, 1e-6, 1e-6]  # φ₁, φ₂, ξ, σ_u0, σ_u1, σ_v0, σ_v1, σ_w, p, q, σ_y0, σ_y1

    support = [ -2.0  2.0;    # φ₁
                -1.5  1.5;    # φ₂
                -5.0  0.0;    # ξ
                 0.0 Inf;    # σ_u0
                 0.0 Inf;    # σ_u1
                 0.0 Inf;    # σ_v0
                 0.0 Inf;    # σ_v1
                 0.0 Inf;    # σ_w
                 0.0 1.0;  # p
                 0.0 1.0;  # q
                    0.0 Inf;    # σ_y0
                    0.0 Inf    # σ_y1
    ]

    prior_distributions = (
        "normal", "normal", "normal",
        "inverse_gamma","inverse_gamma","inverse_gamma","inverse_gamma","inverse_gamma",
        "beta", "beta", "inverse_gamma", "inverse_gamma")

    # For β(a,b) prior we store (a,b)
    prior_hyperparameters = [ 0.0 0.5;      # φ₁
                               0.0 0.5;      # φ₂
                              -0.02 0.5;    # ξ
                               2.0 0.01;     # σ_u0
                               2.0 0.01;     # σ_u1
                               2.0 0.0005;   # σ_v0
                               2.0 0.0005;   # σ_v1
                               2.0 0.0005;   # σ_w
                               20.0 1.5;     # p ~ Beta(20,1.5)  high persistence
                               15.0 3.0     # q ~ Beta(15,3)
                               1e-6 1e-6;   # σ_y0 ~ InverseGamma(1e-6, 1e-6)
                               1e-6 1e-6    # σ_y1 ~ InverseGamma(1e-6, 1e-6)
    ]


    prior_info = (support = support,
                  distributions = prior_distributions,
                  parameters = prior_hyperparameters)

    return (θ_elements = θ_elems,
            α_elements = α_elems,
            θ_true     = θ_true,
            prior_info = prior_info)
end

end # module
