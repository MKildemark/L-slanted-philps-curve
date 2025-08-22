



module ms_kalman

export ms_kalman_filter

include("import_packages.jl")

using Main.state_space_model



function ms_kalman_filter(model, y, θ, a1, P1; X = nothing, do_smooth = false)
    # Get state-space matrices
    Z0,Z1,H0,H1,d0,d1,T0,T1,R0,R1,Q0,Q1,c0,c1,P_diff,P_trans,π0 = get_state_space(model, θ)
    Z  = (Z0, Z1);    H = (H0, H1);       d = (d0, d1)
    Tm = (T0, T1);    R = (R0, R1);       Q = (Q0, Q1);    c = (c0, c1)


    Y = y
    n, m = size(Y)                 # n = #observables,   m = time periods
    k    = size(T0, 1)             # state dimension
    S    = 2                       # number of regimes 

    #  storage
    α_f   = zeros(k, m, S)         # filtered state means
    P_f   = zeros(k, k, m, S)      # filtered state covariances
    π_f   = zeros(S, m)            # filtered regime probabilities
    α_mix = zeros(k, m)            # filtered regime‑averaged state mean


    a_pred_mix  = zeros(k, m, S)   
    P_pred_mix  = zeros(k, k, m, S)
    w_ij_all    = zeros(S, S, m)   

  
    a_pred = [zeros(k)    for _ in 1:S^2]
    P_pred = [zeros(k,k)  for _ in 1:S^2]
    a_upd  = [zeros(k)    for _ in 1:S^2]
    P_upd  = [zeros(k,k)  for _ in 1:S^2]
    f_ij   = zeros(S, S)
    w_ij   = zeros(S, S)

    # initalize
    α_prev = [copy(a1) for _ in 1:S]
    P_prev = [copy(P1) for _ in 1:S]
    π_prev = copy(π0)

    logL = 0.0

    # filtering
    for t in 1:m
        for i in 1:S, j in 1:S
            idx = (i-1)*S + j                         
            Ti, Ri, Qi = Tm[i], R[i], Q[i]             
            Zj, Hj, dj = Z[j],  H[j], d[j]           
            if X === nothing
                a_pred[idx] .= Ti*α_prev[i] + c[i]
            else
                X_t = X[:, t]  # X is a vector of exogenous variables at time t
                a_pred[idx] .= Ti*α_prev[i] + c[i]*X_t
            end
            
            P_pred[idx] .= Ti*P_prev[i]*Ti' + Ri*Qi*Ri'
            if X === nothing
            v = Y[:, t] .- (Zj*a_pred[idx] + dj)       # innovation
            else
                v = Y[:, t] .- (Zj*a_pred[idx] + dj*X_t) # innovation with exogenous variables
            end
            F = Zj*P_pred[idx]*Zj' + Hj
   
            K = P_pred[idx]*Zj' / F                    # Kalman gain
            a_upd[idx] .= a_pred[idx] + K*v
            P_upd[idx] .= P_pred[idx] - K*Zj*P_pred[idx]

            f_ij[i, j] = exp(-0.5*(logdet(F) + v'*(F\v) + n*log(2π)))
        end

        # regime probabilities
        for i in 1:S, j in 1:S
            w_ij[i, j] = f_ij[i, j] * π_prev[i] * P_trans[i, j]  
        end
        f_t   = sum(w_ij)             
        logL += log(f_t)
        w_ij ./= f_t                    
        w_ij_all[:, :, t] .= w_ij       # store for smoother
        π_curr = vec(sum(w_ij; dims = 1))
        π_f[:, t] .= π_curr

        # state prediction
        a_curr = deepcopy(α_prev)
        P_curr = deepcopy(P_prev)
        for j in 1:S
            denom = sum(w_ij[:, j])           # = π_curr[j]
            if denom < eps()
                a_curr[j] .= 0.0
                P_curr[j] .= 0.0
                continue
            end
            a_curr[j] .= sum(w_ij[i, j] .* a_upd[(i-1)*S + j] for i in 1:S) / denom
            P_curr[j] .= sum(w_ij[i, j] .* (P_upd[(i-1)*S + j] +
                (a_upd[(i-1)*S + j] - a_curr[j]) * (a_upd[(i-1)*S + j] - a_curr[j])')
                for i in 1:S) / denom
            α_f[:, t, j]     .= a_curr[j]
            P_f[:, :, t, j] .= P_curr[j]
        end
        α_mix[:, t] .= π_curr[1]*a_curr[1] + π_curr[2]*a_curr[2]

       # regime-specific one-step-ahead prediction for smoother
        for j in 1:S
            π_pred_j = sum(π_prev[i] * P_trans[i, j] for i in 1:S)
            if π_pred_j < eps()
                a_pred_mix[:, t, j]   .= 0.0
                P_pred_mix[:, :, t, j] .= 0.0
                continue
            end
            w_prior = [π_prev[i] * P_trans[i, j] / π_pred_j for i in 1:S]
            a_pred_mix[:, t, j]   .= sum(w_prior[i] .* a_pred[(i-1)*S + j] for i in 1:S)
            P_pred_mix[:, :, t, j] .= sum(w_prior[i] .* (P_pred[(i-1)*S + j] +
                (a_pred[(i-1)*S + j] - a_pred_mix[:, t, j]) *
                (a_pred[(i-1)*S + j] - a_pred_mix[:, t, j])') for i in 1:S)
        end

        α_prev, P_prev, π_prev = a_curr, P_curr, π_curr
    end  # filtering loop

    # return filtered states
    if !do_smooth
        return logL, α_f, P_f, π_f, α_mix
    end


    #   BACKWARD (Kim 1994) SMOOTHER  (not used)
    
    α_s    = similar(α_f)
    P_s    = similar(P_f)
    π_s    = similar(π_f)
    α_smix = similar(α_mix)

    # ---- initialisation at T -----------------------------------------------
    α_s[:, m, :]   .= α_f[:, m, :]
    P_s[:, :, m, :] .= P_f[:, :, m, :]
    π_s[:, m]      .= π_f[:, m]
    α_smix[:, m]   .= α_mix[:, m]

    tmp_ξ = zeros(S, S)                       
    A_ij  = [zeros(k)   for _ in 1:S^2]       # smoothed means conditional on (i,j)
    P_ij  = [zeros(k,k) for _ in 1:S^2]       # smoothed covariances conditional on (i,j)

    for t in (m-1):-1:1
        tmp_ξ .= w_ij_all[:, :, t+1]
        for i in 1:S, j in 1:S
            if π_f[j, t+1] > eps()
                tmp_ξ[i, j] *= π_s[j, t+1] / π_f[j, t+1]
            else
                tmp_ξ[i, j] = 0.0
            end
        end
        total_ξ = sum(tmp_ξ)
        if total_ξ < eps()
            tmp_ξ .= 1.0 / S^2
            total_ξ = 1.0
        end
        tmp_ξ ./= total_ξ
        for i in 1:S
            π_s[i, t] = sum(tmp_ξ[i, :])
        end
        π_s[:, t] ./= sum(π_s[:, t])


        for i in 1:S, j in 1:S
            idx  = (i-1)*S + j
            Pf_i = P_f[:, :, t, i]
            Ti   = Tm[i]
            Ppred = P_pred_mix[:, :, t+1, j]
            J_ij = Pf_i * Ti' * inv(Ppred)                  # smoother gain
            A_ij[idx] .= α_f[:, t, i] + J_ij * (α_s[:, t+1, j] - a_pred_mix[:, t+1, j])
            P_ij[idx] .= Pf_i + J_ij * (P_s[:, :, t+1, j] - Ppred) * J_ij'
        end


        for i in 1:S
            if π_s[i, t] < eps()
                α_s[:, t, i]   .= 0.0
                P_s[:, :, t, i] .= 0.0
                continue
            end
            α_s[:, t, i] .= sum(tmp_ξ[i, j] .* A_ij[(i-1)*S + j] for j in 1:S) / π_s[i, t]
            P_s[:, :, t, i] .= sum(tmp_ξ[i, j] .* (P_ij[(i-1)*S + j] +
                (A_ij[(i-1)*S + j] - α_s[:, t, i]) * (A_ij[(i-1)*S + j] - α_s[:, t, i])')
                for j in 1:S) / π_s[i, t]
        end
        α_smix[:, t] .= π_s[1, t]*α_s[:, t, 1] + π_s[2, t]*α_s[:, t, 2]
    end

    return logL, α_s, P_s, π_s, α_smix
end

end # module
