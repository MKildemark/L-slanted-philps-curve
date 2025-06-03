



module kalman

export diffuse_kalman_filter, kalman_filter, kalman_smoother

include("import_packages.jl")


using Main.state_space_model


# Random.seed!(123)


# Helper function for random draws:
function rand_draw(dim, Σ; rng=Random.GLOBAL_RNG)
    draws = zeros(dim)
    nonzero_variances = findall(i -> abs(Σ[i,i]) > 0, 1:dim)
    if !isempty(nonzero_variances)
        Σ_sub = Σ[nonzero_variances, nonzero_variances]
        draws[nonzero_variances] = rand(rng, MvNormal(zeros(length(nonzero_variances)), Σ_sub))
    end
    return draws
end

#########################
# Diffuse Kalman Filter
#########################
function diffuse_kalman_filter(model, y, X, θ, α1, P1; do_smooth=false, do_sim_smooth=false, F_tol=1e-8, rng=Random.GLOBAL_RNG)
    # Get state-space matrices; note: X is used only for its dimensions here.
    Z, H, d, T, R, Q, c, P_diffuse = get_state_space(model, θ)
    P1 = copy(P1)

    # Dimensions:
    m = size(y, 2)       # number of time periods
    k = size(T, 1)       # state dimension
    n = size(y, 1)       # observation dimension

    # Preallocate arrays for filtered states:
    α_f = zeros(k, m)
    P_f = zeros(k, k, m)
    P_diff_f = zeros(k, k, m)

    if do_smooth
        α_s = zeros(k, m)
        P_s = zeros(k, k, m)
        v_f = zeros(m, n)
        F_f = zeros(m, n)
        K_f = zeros(k, n, m)
        F_diff_f = zeros(m, n)
        K_diff_f = zeros(k, n, m)
    end

    # --- (Optional) Transform if H is non-diagonal (not needed if H is diagonal) ---
    if size(H, 1) > 1 && !isdiag(H)
        Λ, M = schur(H)
        y = y * M
        Z = M' * Z
        d = M' * d
        H = Λ
    end

    # Initialize:
    P1 = copy(P1)
    P_diff = P_diffuse
    P1[P_diffuse .== 1] .= 0  # set diffuse parts to zero
    P = P1
    α = α1

    α_f[:, 1] = α
    P_f[:, :, 1] = P
    P_diff_f[:, :, 1] = P_diffuse
    LogL = 0.0

    # ---- Simulation Smoother (if enabled) ----
    if do_sim_smooth
        α_plus = zeros(k, m)
        y_plus = zeros(n, m)
        for t in 1:m
            if t == 1
                α_plus[:, t] = rand_draw(k, P1; rng=rng)
            else
                η = rand(rng, MvNormal(zeros(size(Q, 1)), Q))
                α_plus[:, t] = T * α_plus[:, t-1] + R * η
            end
            # Select appropriate Z slice based on dummy D in X (row 1)
            D_t = X[1, t]  # should be 0 or 1
            Z_current = Z[:, :, Int(D_t) + 1]
            ε = rand_draw(n, H; rng=rng)
            y_plus[:, t] = Z_current * α_plus[:, t] + ε
        end
        y = y - y_plus
    end

    # --- Kalman Filter Loop ---
    for t in 1:m
        # Select Z based on D:
        D_t = X[1, t]  # dummy value (0 or 1)
        Z_current = Z[:, :, Int(D_t) + 1]
        # Z_current = Z[:, :, 1]
        # Use rows 2:end of X for the exogenous measurement regressors
        X_exo = X[2:end, t]
        for i in 1:n
            F_val = Z_current[i, :]' * P * Z_current[i, :] + H[i, i]
            F_diff_val = Z_current[i, :]' * P_diff * Z_current[i, :]
            if F_val > F_tol || F_diff_val > F_tol
                K = P * Z_current[i, :]
                K_diff = P_diff * Z_current[i, :]
                v = (y[i, t] - d[i, :]'*X_exo - Z_current[i, :]' * α)[1]
                # v = (y[i, t] - Z_current[i, :]' * α)[1]
                if F_diff_val > F_tol
                    α = α + (K_diff / F_diff_val) * v
                    P = P + (K_diff * K_diff' * F_val) / (F_diff_val^2) - (K * K_diff' + K_diff * K') / F_diff_val
                    P_diff = P_diff - (K_diff * K_diff') / F_diff_val
                    LogL += -0.5 * (log(2π) + log(F_diff_val))
                else
                    α = α + K * (v / F_val)
                    P = P - K * (K' / F_val)
                    LogL += -0.5 * (log(2π) + log(F_val) + (v^2)/F_val)
                end
            else
                v = 0
                K = zeros(k)
                K_diff = zeros(k)
            end

            if do_smooth
                v_f[t, i] = v
                F_f[t, i] = F_val
                K_f[:, i, t] = K
                F_diff_f[t, i] = F_diff_val
                K_diff_f[:, i, t] = K_diff
            end
        end

        if t < m
            α = T * α + c * X[2:end, t] 
            # α = T * α
            P = T * P * T' + R * Q * R'
            P_diff = T * P_diff * T'
            α_f[:, t+1] = α
            P_f[:, :, t+1] = P
            P_diff_f[:, :, t+1] = P_diff
        end
    end

    # --- Diffuse Kalman Smoother (if enabled) ---
    if do_smooth
        r = zeros(2*k)
        N = zeros(2*k, 2*k)
        TT = kron(Matrix(I,2,2), T)
        for t in m:-1:1
            if t < m
                r = TT' * r
                N = TT' * N * TT
            end
            D_t = X[1, t]
            Z_current = Z[:, :, Int(D_t) + 1]
            # Z_current = Z[:, :, 1]
            for i in n:-1:1
                F_val = F_f[t, i]
                F_diff_val = F_diff_f[t, i]
                if F_val > F_tol || F_diff_val > F_tol
                    v_val = v_f[t, i]
                    K_val = K_f[:, i, t]
                    K_diff_val = K_diff_f[:, i, t]
                    if F_diff_val > F_tol
                        L = (K_diff_val * F_val / F_diff_val - K_val) * (Z_current[i, :]' / F_diff_val)
                        L_diff = Matrix(I, k, k) - K_diff_val * (Z_current[i, :]' / F_diff_val)
                        M_mat = [L_diff  L; zeros(size(L_diff))  L_diff]
                        r = [zeros(k); (Z_current[i, :]/F_diff_val)*v_val] + M_mat' * r
                        x = (Z_current[i, :]/F_diff_val) * Z_current[i, :]'
                        y_block = (Z_current[i, :]/(F_diff_val^2)) * Z_current[i, :]' * F_val
                        N = [zeros(k, k)  x; x  y_block] + M_mat' * N * M_mat
                    else
                        L = Matrix(I, k, k) - K_val * (Z_current[i, :]' / F_val)
                        M_mat = [L  zeros(k, k); zeros(k, k)  L]
                        r = [(Z_current[i, :]/F_val)*v_val; zeros(k)] + M_mat' * r
                        N = [(Z_current[i, :]/F_val)*Z_current[i, :]'  zeros(k, k);
                             zeros(k, 2*k)] + M_mat' * N * M_mat
                    end
                end
            end
            P_dagger = [P_f[:, :, t]  P_diff_f[:, :, t]]
            α_s[:, t] = α_f[:, t] + P_dagger * r
            P_s[:, :, t] = P_f[:, :, t] - P_dagger * N * P_dagger'
        end
    end

    if do_sim_smooth
        α = α_s + α_plus
        P = P_s
    elseif do_smooth
        α = α_s
        P = P_s
    else
        α = α_f
        P = P_f
    end

    return LogL, α, P
end


end  # module kalman

