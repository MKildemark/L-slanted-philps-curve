# module GapStats

# using Plots
# using Statistics
# using Printf
# using StatsBase

# using Main.plotting

# export gap_summary_to_latex, create_figs, create_scatter_figs


# function gap_summary_to_latex(gap_true::AbstractMatrix,
#                               gap_butterworth::AbstractMatrix,
#                               gap_poly::AbstractMatrix,
#                               gap_HP::AbstractMatrix,
#                               gap_UC1::AbstractMatrix,
#                               gap_UC2::AbstractMatrix;
#                               filename::AbstractString = "gap_summary.tex",
#                               digits::Integer = 3)

#     # --------------------------------------------------------------------
#     # 1. Prepare names and collect matrices
#     # --------------------------------------------------------------------
#     names = ["Butterworth", "Polynomial", "HP", "UC1", "UC2"]
#     matrices = [gap_butterworth, gap_poly, gap_HP, gap_UC1, gap_UC2]

#     n_methods = length(names)
#     n_sim, _  = size(gap_true)

#     # --------------------------------------------------------------------
#     # 2. Allocate buffers and helper functions
#     # --------------------------------------------------------------------
#     stats  = ["Correlation", "Max Abs Err", "Mean Abs Err", "MSE"]
#     n_stat = length(stats)
#     table  = Matrix{String}(undef, n_stat, n_methods)

#     fmt  = s -> @sprintf("%.*f", digits, s)
#     cell = (μ, σ) -> "\\(\\underset{(" * fmt(σ) * ")}{\\text{" * fmt(μ) * "}}\\)"

#     corr_vec   = zeros(n_sim)
#     maxabs_vec = similar(corr_vec)
#     mae_vec    = similar(corr_vec)
#     mse_vec    = similar(corr_vec)

#     # --------------------------------------------------------------------
#     # 3. Compute statistics per method and fill table
#     # --------------------------------------------------------------------
#     for (j, arr) in enumerate(matrices)
#         for i in 1:n_sim
#             diff = gap_true[i, :] .- arr[i, :]
#             corr_vec[i]   = cor(gap_true[i, :], arr[i, :])
#             maxabs_vec[i] = maximum(abs.(diff))
#             mae_vec[i]    = mean(abs.(diff))
#             mse_vec[i]    = mean(diff .^ 2)
#         end

#         cols = (corr_vec, maxabs_vec, mae_vec, mse_vec)
#         for (r, v) in enumerate(cols)
#             table[r, j] = cell(mean(v), std(v))
#         end
#     end

#     # --------------------------------------------------------------------
#     # 4. Assemble LaTeX `tabular`
#     # --------------------------------------------------------------------
#     col_spec = "r" * repeat("c", n_methods)
#     lines = String[]

#     push!(lines, "\\begin{tabular}{" * col_spec * "}")
#     push!(lines, "  \\hline")

#     header_cells = ["\\textbf{" * n * "}" for n in names]
#     push!(lines, "   & " * join(header_cells, " & ") * " \\\\ \\hline")

#     for r in 1:n_stat
#         push!(lines, stats[r] * " & " * join(table[r, :], " & ") * " \\\\ ")
#     end

#     push!(lines, "  \\hline")
#     push!(lines, "\\end{tabular}")

#     latex_string = join(lines, "\n")


#     return latex_string
# end




# function create_figs(sigma_vals, gap_true, gap_HP, gap_poly, gap_butterworth, gap_UC1, gap_UC2, gap_UC3, α_UC2)

#     linewidth = 2

#     # make folder for plots
#     mkpath("results/figs")

#     # Color settings (shades of blue)
#     true_color = :black
#     hp_color = "#4169E1"
#     poly_color = "#DC143C"
#     butterworth_color = "#228B22"
#     uc1_color = "#663399"
#     uc2_color = "#D62728"
#     uc3_color = "#FF7F0E"

#     # Compute overall range
#     all_gaps = [gap_true; gap_HP; gap_poly; gap_butterworth; gap_UC1]
#     y_min, y_max = minimum(all_gaps), maximum(all_gaps)
#     y_range = (y_min - 0.1, y_max + 0.1)

#     # Plot 1: True gap vs HP filter
#     p1 = plot(gap_true, label="True", ylims=y_range, linewidth=linewidth,
#               legend=:bottomright, linecolor=true_color, linestyle=:solid,
#               xlabel="Periods", ylabel="Output gap (pct.)")
#     plot!(p1, gap_HP, label="HP Filter", linewidth=linewidth, linecolor=hp_color)
#     savefig(p1, "results/figs/hp_$(sigma_vals).png")

#     # Plot 2: True gap vs Polynomial filter
#     p2 = plot(gap_true, label="True", ylims=y_range, linewidth=linewidth,
#               legend=:bottomright, linecolor=true_color, linestyle=:solid,
#               xlabel="Periods", ylabel="Output gap (pct.)")
#     plot!(p2, gap_poly, label="Polynomial Filter", linewidth=linewidth, linecolor=poly_color)
#     savefig(p2, "results/figs/poly_$(sigma_vals).png")

#     # Plot 3: True gap vs Butterworth filter
#     p3 = plot(gap_true, label="True", ylims=y_range, linewidth=linewidth,
#               legend=:bottomright, linecolor=true_color, linestyle=:solid,
#               xlabel="Periods", ylabel="Output gap (pct.)")
#     plot!(p3, gap_butterworth, label="Butterworth Filter", linewidth=linewidth, linecolor=butterworth_color)
#     savefig(p3, "results/figs/butterworth_$(sigma_vals).png")

#     # Plot 4: True gap vs UC1 model
#     p4 = plot(gap_true, label="True", ylims=y_range, linewidth=linewidth,
#               legend=:bottomright, linecolor=true_color, linestyle=:solid,
#               xlabel="Periods", ylabel="Output gap (pct.)")
#     plot!(p4, gap_UC1, label="UUCM", linewidth=linewidth, linecolor=uc1_color)
#     savefig(p4, "results/figs/uucm_$(sigma_vals).png")

#     # Plot 5: True gap vs UCM model
#     p5 = plot(gap_true, label="True", ylims=y_range, linewidth=linewidth,
#               legend=:bottomright, linecolor=true_color, linestyle=:solid,
#               xlabel="Periods", ylabel="Output gap (pct.)")
#     plot!(p5, gap_UC2, label="MUCM", linewidth=linewidth, linecolor=uc2_color)
#     savefig(p5, "results/figs/mucm_$(sigma_vals).png")

#     # plot 6: True gap vs CUUCM
#     p6 = plot(gap_true, label="True", ylims=y_range, linewidth=linewidth,
#               legend=:bottomright, linecolor=true_color, linestyle=:solid,
#               xlabel="Periods", ylabel="Output gap (pct.)")
#     plot!(p6, gap_UC3, label="CUUCM", linewidth=linewidth, linecolor=uc3_color)
#     savefig(p6, "results/figs/cuucm_$(sigma_vals).png")

#     # Combined plot (2x2 layout)
#     combined_plot = plot(p1, p2, p3, p4, p5, p6, layout=(3,2), size=(1100, 900))
#     savefig(combined_plot, "results/figs/all_$(sigma_vals).png")

#     # Plot 7: True gap vs UCM model with uncertainty ribbon
#     α_mean, α_ci = state_percentile(α_UC2)
#     gap = α_mean[2, :]  # UCM gap (state 2)
#     lower = α_ci[1, 2, :]
#     upper = α_ci[2, 2, :]

#     p6 = plot(gap_true, label="True", linewidth=linewidth,
#               legend=:bottomright, linecolor=true_color, linestyle=:solid,
#               xlabel="Periods", ylabel="Output gap (pct.)")
#     plot!(p6, gap, label="MUCM", linewidth=linewidth, linecolor=uc2_color,
#           ribbon=(gap.-lower, upper.-gap), fillalpha=0.3, fillcolor=uc2_color)
#     savefig(p6, "results/figs/mucm_ribbon_$(sigma_vals).png")

#     return combined_plot, p6
# end




# ###############################################################################
# #  Scatter plots that combine *all* Monte-Carlo draws
# ###############################################################################
# function create_scatter_figs(sigma_vals,
#     gap_true::AbstractMatrix,
#     gap_HP::AbstractMatrix,
#     gap_poly::AbstractMatrix,
#     gap_butterworth::AbstractMatrix,
#     gap_UC1::AbstractMatrix,
#     gap_UC2::AbstractMatrix,
#     gap_UC3::AbstractMatrix)

#     n_sim, T = size(gap_true)             # MC draws × time points
#     Npoints  = n_sim * T                  # total points in each scatter


#     linewidth   = 2
#     markersize  = (Npoints > 5_000) ? 1.8 : 3   # shrink when cloud is large
#     markeralpha = (Npoints > 20_000) ? 0.25 : 0.5
#     @info "Scatter will plot $Npoints observations for each filter."

#     mkpath("results/figs")                        # make sure folder exists

#     # ─ colours (match create_figs) ──────────────────────────────────────────
#     hp_color          = "#4169E1"
#     poly_color        = "#DC143C"
#     butterworth_color = "#228B22"
#     uc1_color         = "#663399"
#     uc2_color         = "#D62728"
#     uc3_color         = "#FF7F0E"
#     ref_color         = :black                   # 45-degree line

#     # flatten everything to 1-D vectors
#     v_true  = vec(gap_true)
#     v_HP    = vec(gap_HP)
#     v_poly  = vec(gap_poly)
#     v_bw    = vec(gap_butterworth)
#     v_uc1   = vec(gap_UC1)
#     v_uc2   = vec(gap_UC2)
#     v_uc3   = vec(gap_UC3)

#     # common axis limits
#     min_val = minimum([v_true; v_HP; v_poly; v_bw; v_uc1; v_uc2; v_uc3])
#     max_val = maximum([v_true; v_HP; v_poly; v_bw; v_uc1; v_uc2; v_uc3])
#     marg    = 0.05 * (max_val - min_val)
#     axis_lims = (min_val - marg, max_val + marg)
#     ref_x = [axis_lims[1], axis_lims[2]]

#     # helper for a single scatter plot --------------------------------------
#     function one_scatter(est, label, color)
#         p = scatter(v_true, est;
#         label          = label,
#         xlabel         = "True gap (%)",
#         ylabel         = "Estimated gap (%)",
#         markersize     = markersize,
#         markerstrokewidth = 0,
#         markercolor    = color,
#         markeralpha    = markeralpha,
#         xlims = axis_lims, ylims = axis_lims,
#         legend = :topleft, aspect_ratio = :equal)
#         plot!(p, ref_x, ref_x;           # 45° reference
#         linecolor = ref_color, linestyle = :dash,
#         linewidth = 1, label = "45° line")
#         return p
#     end

#     # build panels ----------------------------------------------------------
#     p_HP   = one_scatter(v_HP,   "HP filter",          hp_color)
#     p_poly = one_scatter(v_poly, "Polynomial filter",  poly_color)
#     p_bw   = one_scatter(v_bw,   "Butterworth filter", butterworth_color)
#     p_uc1  = one_scatter(v_uc1,  "UUCM",               uc1_color)
#     p_uc2  = one_scatter(v_uc2,  "MUCM",               uc2_color)
#     p_uc3  = one_scatter(v_uc3,  "CUUCM",              uc3_color)

#     # save individual PNGs --------------------------------------------------
#     savefig(p_HP,   "results/figs/hp_scatter_$(sigma_vals).png")
#     savefig(p_poly, "results/figs/poly_scatter_$(sigma_vals).png")
#     savefig(p_bw,   "results/figs/bw_scatter_$(sigma_vals).png")
#     savefig(p_uc1,  "results/figs/uucm_scatter_$(sigma_vals).png")
#     savefig(p_uc2,  "results/figs/mucm_scatter_$(sigma_vals).png")
#     savefig(p_uc3,  "results/figs/cuucm_scatter_$(sigma_vals).png")

#     # combined 3×2 grid -----------------------------------------------------
#     combined = plot(p_HP, p_poly, p_bw, p_uc1, p_uc2, p_uc3;
#     layout = (3,2), size = (1100, 900))
#     savefig(combined, "results/figs/all_scatter_$(sigma_vals).png")

#     return combined, p_uc2
# end



# end # module


module GapStats
###############################################################################
#  DEPENDENCIES
###############################################################################
using Plots
using Statistics
using Printf
using StatsBase      # for cor, mean, etc.
using Main.plotting

# (optional) give users easy access to these three functions
export gap_summary_to_latex, create_figs, create_scatter_figs

###############################################################################
#  SMALL UTILS – handle NaNs coming from Hamilton’s leading p+h observations
###############################################################################
"""
    safe_cor(x, y)

`cor` that automatically skips any pair containing a `NaN`.  
Returns `NaN` if the two series have no overlapping finite entries.
"""
function safe_cor(x::AbstractVector, y::AbstractVector)
    mask = .!isnan.(x) .& .!isnan.(y)
    return any(mask) ? cor(x[mask], y[mask]) : NaN
end

"""
    safe_stats(truth, est)

Returns `(max_abs, mean_abs, mse)` computed only where **both** vectors are
finite.  If no overlap exists, all statistics are `NaN`.
"""
function safe_stats(truth::AbstractVector, est::AbstractVector)
    mask = .!isnan.(truth) .& .!isnan.(est)
    if !any(mask)
        return (NaN, NaN, NaN)
    end
    d = truth[mask] .- est[mask]
    return (maximum(abs.(d)), mean(abs.(d)), mean(d .^ 2))
end

###############################################################################
#  1.  SUMMARY TABLE  →  LaTeX
###############################################################################
function gap_summary_to_latex(gap_true::AbstractMatrix,
                              gap_butter::AbstractMatrix,
                              gap_poly::AbstractMatrix,
                              gap_HP::AbstractMatrix,
                              gap_H::AbstractMatrix,       # NEW
                              gap_UC1::AbstractMatrix,
                              gap_UC2::AbstractMatrix;
                              digits::Integer = 3)

    names     = ["Butter", "Poly", "HP", "Hamilton", "UC1", "UC2"]
    matrices  = [gap_butter, gap_poly, gap_HP, gap_H, gap_UC1, gap_UC2]
    n_methods = length(names)
    n_sim, _  = size(gap_true)

    stats_labels = ["Corr", "Max Abs", "Mean Abs", "MSE"]
    table = Matrix{String}(undef, length(stats_labels), n_methods)

    fmt  = s -> @sprintf("%.*f", digits, s)
    cell = (μ, σ) -> "\\(\\underset{(" * fmt(σ) * ")}{\\text{" * fmt(μ) * "}}\\)"

    # buffers reused inside loop
    corr_v   = zeros(n_sim)
    maxabs_v = zeros(n_sim)
    mae_v    = zeros(n_sim)
    mse_v    = zeros(n_sim)

    for (j, est) in enumerate(matrices)
        for i in 1:n_sim
            corr_v[i]           = safe_cor(gap_true[i, :], est[i, :])
            maxabs_v[i],
            mae_v[i],
            mse_v[i]            = safe_stats(gap_true[i, :], est[i, :])
        end
        rows = (corr_v, maxabs_v, mae_v, mse_v)
        for (r, v) in enumerate(rows)
            table[r, j] = cell(mean(v), std(v))
        end
    end

    # build LaTeX tabular
    col_spec = "r" * repeat("c", n_methods)
    lines = String[]
    push!(lines, "\\begin{tabular}{" * col_spec * "}")
    push!(lines, "  \\hline")
    hdr = join(["\\textbf{$n}" for n in names], " & ")
    push!(lines, "   & $hdr \\\\ \\hline")
    for (r, label) in enumerate(stats_labels)
        push!(lines, label * " & " * join(table[r, :], " & ") * " \\\\ ")
    end
    push!(lines, "  \\hline")
    push!(lines, "\\end{tabular}")

    return join(lines, "\n")
end

###############################################################################
#  2.  TIME-SERIES FIGURES  (one line per method)
###############################################################################
function create_figs(sigma_vals,
                     gap_true,
                     gap_HP,
                     gap_poly,
                     gap_butter,
                     gap_H,           # NEW
                     gap_UC1,
                     gap_UC2,
                     gap_UC3,
                     α_UC2)           # for ribbon

    mkpath("results/figs")

    # colours
    true_c, hp_c  = :black, "#4169E1"
    poly_c        = "#DC143C"
    butter_c      = "#228B22"
    h_c           = "#17BECF"
    uc1_c, uc2_c  = "#663399", "#D62728"
    uc3_c         = "#FF7F0E"
    lw            = 2

    # y-range
    all_vals = [gap_true; gap_HP; gap_poly; gap_butter; gap_H; gap_UC1]
    y_min, y_max = minimum(all_vals), maximum(all_vals)
    y_range = (y_min - 0.1, y_max + 0.1)

    # helper
    function line_plot(est, lab, col)
        p = plot(gap_true; label="True", linewidth=lw, linecolor=true_c,
                 ylims=y_range, legend=:bottomright,
                 xlabel="Periods", ylabel="Output gap (%)")
        plot!(p, est; label=lab, linewidth=lw, linecolor=col)
        p
    end

    p_hp     = line_plot(gap_HP,        "HP",          hp_c)
    p_poly   = line_plot(gap_poly,      "Poly",        poly_c)
    p_butter = line_plot(gap_butter,    "Butter",      butter_c)
    p_ham    = line_plot(gap_H,         "Hamilton",    h_c)
    p_uc1    = line_plot(gap_UC1,       "UUCM",        uc1_c)
    p_uc2    = line_plot(gap_UC2,       "MUCM",        uc2_c)
    p_uc3    = line_plot(gap_UC3,       "CUUCM",       uc3_c)

    # combined grid  (4 × 2, last cell blank)
    combined = plot(p_hp, p_poly, p_butter, p_ham,
                    p_uc1, p_uc2, p_uc3;
                    layout=(4,2), size=(1100, 1200))
    savefig(combined, "results/figs/all_$(sigma_vals).png")

    # MUCM ribbon plot
    α_mean, α_ci = state_percentile(α_UC2)
    gap_est      = α_mean[2, :]
    lower        = α_ci[1, 2, :]
    upper        = α_ci[2, 2, :]
    p_ribbon = plot(gap_true; label="True", linewidth=lw, linecolor=true_c,
                    xlabel="Periods", ylabel="Output gap (%)")
    plot!(p_ribbon, gap_est; label="MUCM", linewidth=lw, linecolor=uc2_c,
          ribbon=(gap_est .- lower, upper .- gap_est),
          fillalpha=0.3, fillcolor=uc2_c)
    savefig(p_ribbon, "results/figs/mucm_ribbon_$(sigma_vals).png")

    return combined, p_ribbon
end

###############################################################################
#  3.  SCATTER PLOTS  (all MC draws in one cloud)
###############################################################################
function create_scatter_figs(sigma_vals,
                             gap_true::AbstractMatrix,
                             gap_HP::AbstractMatrix,
                             gap_poly::AbstractMatrix,
                             gap_butter::AbstractMatrix,
                             gap_H::AbstractMatrix,        # NEW
                             gap_UC1::AbstractMatrix,
                             gap_UC2::AbstractMatrix,
                             gap_UC3::AbstractMatrix)

    n_sim, T = size(gap_true)
    Npts     = n_sim * T
    markersize  = (Npts > 5_000)  ? 1.8 : 3
    alpha_val   = (Npts > 20_000) ? 0.25 : 0.5
    mkpath("results/figs")

    # flatten
    v_true  = vec(gap_true)
    v_HP    = vec(gap_HP)
    v_poly  = vec(gap_poly)
    v_but   = vec(gap_butter)
    v_H     = vec(gap_H)
    v_uc1   = vec(gap_UC1)
    v_uc2   = vec(gap_UC2)
    v_uc3   = vec(gap_UC3)

    # axis limits
    finite_extrema(v) = extrema(v[.!isnan.(v)])   # returns (min,max)
    minsmaxs = map(finite_extrema,
                (v_true, v_HP, v_poly, v_but, v_H, v_uc1, v_uc2, v_uc3))
    min_val = minimum(first.(minsmaxs))
    max_val = maximum(last.(minsmaxs))
    marg    = 0.05 * (max_val - min_val)
    lims    = (min_val - marg, max_val + marg)
    refline = [lims[1], lims[2]]        # 45-degree line end-points

    # colours
    hp_c, poly_c   = "#4169E1", "#DC143C"
    but_c, h_c     = "#228B22", "#17BECF"
    uc1_c, uc2_c   = "#663399", "#D62728"
    uc3_c, ref_c   = "#FF7F0E", :black

    function cloud(est, lab, col)
        p = scatter(v_true, est; label=lab, markersize=markersize,
                    markerstrokewidth=0, markercolor=col,
                    markeralpha=alpha_val, xlabel="True gap (%)",
                    ylabel="Estimated gap (%)", xlims=lims, ylims=lims,
                    legend=:topleft, aspect_ratio=:equal)
        plot!(p, refline, refline; linecolor=ref_c, linestyle=:dash,
              linewidth=1, label="45°")
        return p
    end

    p_hp   = cloud(v_HP,   "HP",        hp_c)
    p_poly = cloud(v_poly, "Poly",      poly_c)
    p_but  = cloud(v_but,  "Butter",    but_c)
    p_ham  = cloud(v_H,    "Hamilton",  h_c)
    p_uc1  = cloud(v_uc1,  "UUCM",      uc1_c)
    p_uc2  = cloud(v_uc2,  "MUCM",      uc2_c)
    p_uc3  = cloud(v_uc3,  "CUUCM",     uc3_c)

    savefig(p_hp,  "results/figs/hp_scatter_$(sigma_vals).png")
    savefig(p_poly,"results/figs/poly_scatter_$(sigma_vals).png")
    savefig(p_but, "results/figs/bw_scatter_$(sigma_vals).png")
    savefig(p_ham, "results/figs/ham_scatter_$(sigma_vals).png")
    savefig(p_uc1, "results/figs/uucm_scatter_$(sigma_vals).png")
    savefig(p_uc2, "results/figs/mucm_scatter_$(sigma_vals).png")
    savefig(p_uc3, "results/figs/cuucm_scatter_$(sigma_vals).png")

    combined = plot(p_hp, p_poly, p_but, p_ham, p_uc1, p_uc2, p_uc3;
                    layout=(4,2), size=(1100, 1200))
    savefig(combined, "results/figs/all_scatter_$(sigma_vals).png")

    return combined, p_uc2
end

end # module

