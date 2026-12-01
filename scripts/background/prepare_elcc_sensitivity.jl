#!/usr/bin/env julia
#=
3 sigma discovery potential of eITACA with ELCC readout as a function of the
exposure, from the background rates of prepare_elcc_background_rates.jl.

Two methods. The default, smooth one (`--asimov`, written to
sensitivity/discovery_potential_smooth_100t.h5): the working point of the network
with the lowest background, exposures 1 to 100 t yr, and the median discovery
significance of the Asimov data set (Cowan, Cranmer, Gross, Vitells, Eur. Phys.
J. C 71 (2011) 1554, Eq. 97), Z = sqrt(2((s + b) ln(1 + s/b) - s)), solved for
Z = 3: the continuous counterpart of the Poisson counting below. T1/2 as in
step 4. The Poisson counting (`--poisson`, written to sensitivity/sensitivity.h5)
is described next; its integer critical count makes the curve step.

`--fc` (written to sensitivity/sensitivity_fc90_100t.h5): the 90 % CL
sensitivity of the same working point and exposures, as NEXT-HD defines it
(arXiv:2005.06467, Eq. 6.1): T1/2 = ln2 N_A eps Mt / (W N_up), with N_up the
mean Feldman-Cousins 90 % CL upper limit on the signal over the experiments
without signal, sum_n P(n | b) UL(n; b) (Feldman and Cousins, Phys. Rev. D 57
(1998) 3873: Poisson with known background, ordering by the likelihood ratio
P(n | mu + b) / P(n | max(0, n - b) + b)). The belt is built on a grid of mu
in steps of FC_STEP.

  julia --project=. scripts/background/prepare_elcc_sensitivity.jl [--asimov | --poisson | --fc] [RATES.h5] [OUTPUT.h5]

RATES.h5 defaults to results/background/IE_SYM_ELCC/roi_2454_2471/rates.h5
(the whole symmetric detector, ROI of NEXT-HD). The background is that of the
simulated sources: radon is suppressed (cathode 214Bi rejected) and Xe-137 at
SNOLAB is negligible (user design inputs, 2026-12-01). For each exposure Mt
(tonne of Xe-136 x year, 1 to 30) and each working point of the network
(signal efficiency eps, background index B per tonne of Xe-136, year and ROI):

 1. Expected background b = B Mt.
 2. Critical count n_c: the smallest n with P(N >= n | b) <= 1.35e-3 (3 sigma,
    one-sided), Poisson with known b.
 3. Signal s3: the mean signal for which half of the experiments reach n_c,
    P(N >= n_c | b + s3) = 0.5 (bisection).
 4. T1/2 = ln2 N_A eps Mt / (W s3), with W the molar mass of Xe-136.

The best working point at each exposure is the one with the longest T1/2.

Writes OUTPUT.h5 (default sensitivity/sensitivity.h5 beside RATES.h5, schema
nausicaa.background_sensitivity.v1). An existing output is preserved.
=#
using HDF5, SHA, Distributions

const ROOT = normpath(joinpath(@__DIR__, "../.."))
const SCHEMA = "nausicaa.background_sensitivity.v1"
const P3SIGMA = ccdf(Normal(), 3.0)                    # 1.35e-3, one-sided
const AVOGADRO = 6.02214076e23
const W_XE136_KG_MOL = 0.135907214                     # molar mass of Xe-136
const EXPOSURES = exp10.(range(0, log10(30), length = 121))   # tonne Xe-136 x year, Poisson counting
const MAX_EXPOSURE_SMOOTH = 100                                     # tonne Xe-136 x year, Asimov
const EXPOSURES_SMOOTH = exp10.(range(0, log10(MAX_EXPOSURE_SMOOTH), length = 301))

"""Smallest count n with P(N >= n | b) <= p."""
function critical_count(b::Real; p = P3SIGMA)
    n = 0
    while ccdf(Poisson(b), n - 1) > p                  # P(N >= n) = P(N > n - 1)
        n += 1
    end
    n
end

"""Mean signal s with P(N >= n | b + s) = 0.5."""
function median_signal(n::Integer, b::Real)
    f(s) = ccdf(Poisson(b + s), n - 1) - 0.5
    lo, hi = 0.0, max(2.0 * n, 1.0)
    f(lo) >= 0 && return 0.0
    while f(hi) < 0; hi *= 2; end
    for _ in 1:100
        mid = (lo + hi) / 2; f(mid) < 0 ? (lo = mid) : (hi = mid)
    end
    (lo + hi) / 2
end

const FC_STEP = 0.002                                  # grid of the signal mean in the Feldman-Cousins belt
const FC_MU_MAX = 30.0

"""
    fc_upper_limits(b; cl = 0.9, nmax = 80)

Feldman-Cousins upper limits UL(n) on a Poisson signal mean with known
background b, for n = 0:nmax: for each mu of the grid, the counts are added
in decreasing order of P(n | mu + b) / P(n | max(0, n - b) + b) until their
probability reaches cl; UL(n) is the largest mu whose acceptance contains n.
"""
function fc_upper_limits(b::Real; cl = 0.9, nmax = 80)
    ns = 0:nmax; best = [pdf(Poisson(max(0.0, n - b) + b), n) for n in ns]
    UL = zeros(length(ns))
    for mu in 0:FC_STEP:FC_MU_MAX
        p = [pdf(Poisson(mu + b), n) for n in ns]
        order = sortperm(p ./ best; rev = true); acc = 0.0
        for j in order
            acc += p[j]; UL[j] = mu
            acc >= cl && break
        end
    end
    UL
end

"""Mean Feldman-Cousins upper limit over the experiments without signal: sum_n P(n | b) UL(n; b)."""
function fc_mean_upper_limit(b::Real; cl = 0.9)
    UL = fc_upper_limits(b; cl); sum(pdf(Poisson(b), n) * UL[n + 1] for n in 0:length(UL) - 1)
end

"""
    prepare_fc(rates, target)

90 % CL Feldman-Cousins sensitivity of the working point with the lowest
background, at the exposures EXPOSURES_SMOOTH.
"""
function prepare_fc(rates::AbstractString = joinpath(ROOT, "results/background/IE_SYM_ELCC/roi_2454_2471/rates.h5"), target::AbstractString = "")
    rates = abspath(rates)
    isempty(target) && (target = joinpath(dirname(rates), "sensitivity", "sensitivity_fc90_$(MAX_EXPOSURE_SMOOTH)t.h5")); target = abspath(target)
    isfile(target) && error("Preserve existing results: $target"); mkpath(dirname(target))
    # The construction reproduces Feldman and Cousins, Table IV (90 % CL upper limits). For n = 0 at
    # b = 2, 3 and 4 the plain ordering gives 1.08, 0.95 and 0.85 against 1.26, 1.08 and 1.01 in the
    # table (the n = 0 limit drops where its rank crosses that of a high n); weighted by P(0 | b) = e^-b
    # this changes the mean upper limit by less than 0.2 %.
    for (b, n, ul) in ((0.0, 0, 2.44), (0.0, 1, 4.36), (0.0, 3, 7.42), (0.5, 0, 1.94), (1.0, 0, 1.61), (2.5, 0, 1.18), (3.0, 3, 4.42))
        isapprox(fc_upper_limits(b)[n + 1], ul; atol = 0.01) || error("Feldman-Cousins upper limit for b = $b, n = $n differs from Table IV ($ul)")
    end
    r = h5open(rates, "r") do f
        (targets = read(f["working_points/target_signal_efficiency"]), eps = read(f["working_points/signal_efficiency"]),
         B = read(f["working_points/total_events_per_tonne_xe136_year"]), B_error = read(f["working_points/total_events_per_tonne_xe136_year_error"]),
         roi = read(f["roi"]), name = read(f["name"]), mass = read(f["xe136_mass_kg"]))
    end
    k = argmin(r.B); b = r.B[k] .* EXPOSURES_SMOOTH; Nup = fc_mean_upper_limit.(b); T = half_life.(r.eps[k], EXPOSURES_SMOOTH, Nup)
    tmp = target * ".tmp"
    try
        h5open(tmp, "w") do f
            f["schema"] = SCHEMA; f["name"] = r.name; f["roi"] = r.roi; f["xe136_mass_kg"] = r.mass
            f["rates_file"] = relpath(rates, ROOT); f["rates_sha256"] = bytes2hex(open(sha256, rates))
            f["method"] = "90 % CL sensitivity: mean Feldman-Cousins upper limit N_up = sum_n P(n | b) UL(n; b) (Phys. Rev. D 57 (1998) 3873), T1/2 = ln2 N_A eps Mt / (W N_up), as NEXT-HD (arXiv:2005.06467, Eq. 6.1); belt on a grid of $(FC_STEP) in mu"
            f["background_note"] = "simulated radiogenic sources; radon suppressed and Xe-137 at SNOLAB negligible (user design inputs)"
            f["molar_mass_kg_mol"] = W_XE136_KG_MOL; f["confidence_level"] = 0.9
            f["working_point/target_signal_efficiency"] = r.targets[k]; f["working_point/signal_efficiency"] = r.eps[k]
            f["working_point/background_per_tonne_year"] = r.B[k]; f["working_point/background_per_tonne_year_error"] = r.B_error[k]
            f["working_point/choice"] = "lowest background of the working points"
            f["exposure_tonne_year"] = collect(EXPOSURES_SMOOTH); f["expected_background"] = b; f["mean_upper_limit"] = Nup; f["half_life_yr"] = T
            f["code_sha256"] = bytes2hex(open(sha256, @__FILE__))
        end
        Base.rename(tmp, target)
    catch
        isfile(tmp) && rm(tmp); rethrow()
    end
    for Mt in (1.0, 3.0, 10.0, 30.0, 60.0, 100.0)
        i = argmin(abs.(EXPOSURES_SMOOTH .- Mt))
        println("Mt $(round(EXPOSURES_SMOOTH[i]; digits = 2)) t yr: b $(round(b[i]; sigdigits = 3)), mean FC upper limit $(round(Nup[i]; sigdigits = 3)), T1/2 $(round(T[i]; sigdigits = 3)) yr (90 % CL)")
    end
    println("SENSITIVITY $target"); target
end

"""Mean signal s whose Asimov median discovery significance over a background b is z (Cowan et al. 2011, Eq. 97)."""
function asimov_signal(b::Real; z = 3.0)
    Z(s) = sqrt(2 * ((s + b) * log1p(s / b) - s))
    lo, hi = 0.0, 1.0
    while Z(hi) < z; hi *= 2; end
    for _ in 1:200
        mid = (lo + hi) / 2; Z(mid) < z ? (lo = mid) : (hi = mid)
    end
    (lo + hi) / 2
end

half_life(eps, Mt, s) = log(2) * AVOGADRO * eps * Mt * 1000 / (W_XE136_KG_MOL * s)

"""
    prepare_smooth(rates, target)

Asimov 3 sigma discovery potential of the working point with the lowest
background, at the exposures EXPOSURES_SMOOTH.
"""
function prepare_smooth(rates::AbstractString = joinpath(ROOT, "results/background/IE_SYM_ELCC/roi_2454_2471/rates.h5"), target::AbstractString = "")
    rates = abspath(rates)
    isempty(target) && (target = joinpath(dirname(rates), "sensitivity", "discovery_potential_smooth_$(MAX_EXPOSURE_SMOOTH)t.h5")); target = abspath(target)
    isfile(target) && error("Preserve existing results: $target"); mkpath(dirname(target))
    r = h5open(rates, "r") do f
        (targets = read(f["working_points/target_signal_efficiency"]), eps = read(f["working_points/signal_efficiency"]),
         B = read(f["working_points/total_events_per_tonne_xe136_year"]), B_error = read(f["working_points/total_events_per_tonne_xe136_year_error"]),
         roi = read(f["roi"]), name = read(f["name"]), mass = read(f["xe136_mass_kg"]))
    end
    k = argmin(r.B); b = r.B[k] .* EXPOSURES_SMOOTH; s = asimov_signal.(b); T = half_life.(r.eps[k], EXPOSURES_SMOOTH, s)
    tmp = target * ".tmp"
    try
        h5open(tmp, "w") do f
            f["schema"] = SCHEMA; f["name"] = r.name; f["roi"] = r.roi; f["xe136_mass_kg"] = r.mass
            f["rates_file"] = relpath(rates, ROOT); f["rates_sha256"] = bytes2hex(open(sha256, rates))
            f["method"] = "3 sigma discovery potential, Asimov median significance Z = sqrt(2((s + b) ln(1 + s/b) - s)) = 3 (Cowan, Cranmer, Gross, Vitells, Eur. Phys. J. C 71 (2011) 1554, Eq. 97); T1/2 = ln2 N_A eps Mt / (W s)"
            f["background_note"] = "simulated radiogenic sources; radon suppressed and Xe-137 at SNOLAB negligible (user design inputs)"
            f["molar_mass_kg_mol"] = W_XE136_KG_MOL; f["significance"] = 3.0
            f["working_point/target_signal_efficiency"] = r.targets[k]; f["working_point/signal_efficiency"] = r.eps[k]
            f["working_point/background_per_tonne_year"] = r.B[k]; f["working_point/background_per_tonne_year_error"] = r.B_error[k]
            f["working_point/choice"] = "lowest background of the working points"
            f["exposure_tonne_year"] = collect(EXPOSURES_SMOOTH); f["expected_background"] = b; f["signal"] = s; f["half_life_yr"] = T
            f["code_sha256"] = bytes2hex(open(sha256, @__FILE__))
        end
        Base.rename(tmp, target)
    catch
        isfile(tmp) && rm(tmp); rethrow()
    end
    for Mt in (1.0, 3.0, 10.0, 30.0, 60.0, 100.0)
        i = argmin(abs.(EXPOSURES_SMOOTH .- Mt))
        println("Mt $(round(EXPOSURES_SMOOTH[i]; digits = 2)) t yr: network $(r.targets[k]) (eps $(round(r.eps[k]; digits = 3)), B $(round(r.B[k]; sigdigits = 3))), b $(round(b[i]; sigdigits = 3)), s $(round(s[i]; sigdigits = 3)), T1/2 $(round(T[i]; sigdigits = 3)) yr")
    end
    println("SENSITIVITY $target"); target
end

"""3 sigma discovery potential in years, for a signal efficiency, a background index (/ t yr) and an exposure (t yr of Xe-136)."""
function discovery_potential(eps::Real, B::Real, Mt::Real)
    b = B * Mt; n = critical_count(b); s = median_signal(n, b)
    (T = log(2) * AVOGADRO * eps * Mt * 1000 / (W_XE136_KG_MOL * s), b = b, n = n, s = s)
end

function prepare_sensitivity(rates::AbstractString = joinpath(ROOT, "results/background/IE_SYM_ELCC/roi_2454_2471/rates.h5"),
                             target::AbstractString = "")
    rates = abspath(rates)
    isempty(target) && (target = joinpath(dirname(rates), "sensitivity", "sensitivity.h5")); target = abspath(target)
    isfile(target) && error("Preserve existing results: $target"); mkpath(dirname(target))
    r = h5open(rates, "r") do f
        (targets = read(f["working_points/target_signal_efficiency"]), eps = read(f["working_points/signal_efficiency"]),
         B = read(f["working_points/total_events_per_tonne_xe136_year"]), B_error = read(f["working_points/total_events_per_tonne_xe136_year_error"]),
         roi = read(f["roi"]), name = read(f["name"]), mass = read(f["xe136_mass_kg"]))
    end
    np = length(r.targets); nx = length(EXPOSURES)
    T = zeros(nx, np); b = zeros(nx, np); n = zeros(Int, nx, np); s = zeros(nx, np)
    for k in 1:np, (i, Mt) in enumerate(EXPOSURES)
        d = discovery_potential(r.eps[k], r.B[k], Mt); T[i, k] = d.T; b[i, k] = d.b; n[i, k] = d.n; s[i, k] = d.s
    end
    best = [argmax(T[i, :]) for i in 1:nx]
    tmp = target * ".tmp"
    try
        h5open(tmp, "w") do f
            f["schema"] = SCHEMA; f["name"] = r.name; f["roi"] = r.roi; f["xe136_mass_kg"] = r.mass
            f["rates_file"] = relpath(rates, ROOT); f["rates_sha256"] = bytes2hex(open(sha256, rates))
            f["method"] = "3 sigma discovery potential: critical count n_c with P(N >= n_c | b) <= $(P3SIGMA) (one-sided, Poisson, known background); median signal s3 with P(N >= n_c | b + s3) = 0.5; T1/2 = ln2 N_A eps Mt / (W s3)"
            f["background_note"] = "simulated radiogenic sources; radon suppressed and Xe-137 at SNOLAB negligible (user design inputs)"
            f["p_value"] = P3SIGMA; f["molar_mass_kg_mol"] = W_XE136_KG_MOL
            f["exposure_tonne_year"] = collect(EXPOSURES)
            f["working_points/target_signal_efficiency"] = r.targets; f["working_points/signal_efficiency"] = r.eps
            f["working_points/background_per_tonne_year"] = r.B; f["working_points/background_per_tonne_year_error"] = r.B_error
            f["working_points/half_life_yr"] = T; f["working_points/expected_background"] = b
            f["working_points/critical_count"] = n; f["working_points/median_signal"] = s
            f["best/index"] = best; f["best/half_life_yr"] = [T[i, best[i]] for i in 1:nx]
            f["code_sha256"] = bytes2hex(open(sha256, @__FILE__))
        end
        Base.rename(tmp, target)
    catch
        isfile(tmp) && rm(tmp); rethrow()
    end
    for Mt in (1.0, 3.0, 10.0, 30.0)
        i = argmin(abs.(EXPOSURES .- Mt)); k = best[i]
        println("Mt $(round(EXPOSURES[i]; digits = 2)) t yr: best network $(r.targets[k]) (eps $(round(r.eps[k]; digits = 3)), B $(round(r.B[k]; sigdigits = 3)) / t yr, " *
                "b $(round(b[i, k]; sigdigits = 3)), n_c $(n[i, k])), T1/2 $(round(T[i, k]; sigdigits = 3)) yr")
    end
    println("SENSITIVITY $target"); target
end

if abspath(PROGRAM_FILE) == @__FILE__
    flags = filter(a -> startswith(a, "--"), ARGS); args = filter(a -> !startswith(a, "--"), ARGS)
    length(args) <= 2 && flags ⊆ ["--asimov", "--poisson", "--fc"] && length(flags) <= 1 || error("Usage: prepare_elcc_sensitivity.jl [--asimov | --poisson | --fc] [RATES.h5] [OUTPUT.h5]")
    "--poisson" in flags ? prepare_sensitivity(args...) : "--fc" in flags ? prepare_fc(args...) : prepare_smooth(args...)
end
