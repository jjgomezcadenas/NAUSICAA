#!/usr/bin/env julia
#=
Radiogenic background in the ROI of eITACA with ELCC readout: the copper
shield and the inner materials of a shielding card (copper, barrel fibres and
PTFE, ELCC PTFE and Kapton, cathode mesh), per year, per tonne of xenon and
per tonne of Xe-136, at each working point of the network.

  julia --project=. scripts/background/prepare_elcc_background_rates.jl [CARD] [EITACA_TL208_COUNT.toml] [OUTPUT.h5] [--roi=LO,HI]

--roi replaces the ROI of the eITACA analysis (one FWHM around Qbb) by
LO-HI keV on the smeared event energy: the track-selected events in the ROI
of bb0nu, 214Bi and 208Tl are counted again from the statistics tables
(results/eitaca/IE_L1500_D400_<sample>/statistics/events.h5), after checking
that the same count with the recorded ROI reproduces the saved cut flow. The
default output is then results/background/<name>/roi_LO_HI/rates.h5.

CARD defaults to config/background/ics_eitaca_elcc.toml. For each source of the
card (the copper, then Background.layer_sources) and each isotope:

 1. Source: mass, specific activity of the card, decays per year.
 2. Window: the fraction of decays with 2420-2490 keV in the fiducial gas and
    one entering gamma, from results/background/<name>/pilot/<isotope>/window.h5
    (copper) or results/background/<name>/pilot/<key>/<isotope>/window.h5
    (prepare_ics_window.jl). Events with a beta or several entering particles
    are not counted.
 3. After the window, from the eITACA gamma productions: the track selection in
    the ROI (eps_track) and the network acceptance at each target signal
    efficiency (eps_net; 214Bi and 208Tl window events pooled). The topology of
    a window event does not depend on the material the gamma came from. The
    total signal efficiency of a working point is the bb0nu track selection in
    the ROI per generated event times the target.
 4. Events per year = decays x window fraction x eps_track x eps_net; per
    tonne-year with the xenon and Xe-136 masses of the gas (derived conditions
    of the variant, scaled to the gas length: twice for a symmetric card).
    Errors: window fraction, eps_track and eps_net in quadrature per source;
    eps_track and eps_net are shared by the sources, so the total adds the
    window errors in quadrature and the efficiency errors linearly. The
    specific activities carry none.

Writes OUTPUT.h5 (default results/background/<name>/rates.h5, schema
nausicaa.background_component_rates.v2): arrays over the working points
(working_points/target_signal_efficiency), and the 80 % values as scalars, as
in v1. An existing output is preserved.
=#
include(joinpath(@__DIR__, "prepare_background_rates.jl"))       # eitaca_efficiencies, window reading, resolver

const COMPONENT_RATES_SCHEMA = "nausicaa.background_component_rates.v2"
"NEXT-HD (arXiv:2005.06467) Table 2 and Table 4, events per tonne of Xe-136, year and ROI (2454-2471 keV), for comparison."
const NEXT_HD = Dict("inner_shielding" => 37.23e-3, "field_cage" => 4.25e-3, "readout_planes" => 1.36e-3, "radon_cathode" => 2.72e-3,
                     "xe137_lngs" => 6.73e-3, "xe137_snolab" => 0.07e-3, "total" => 0.061, "signal_efficiency" => 0.246)

"""Window table of a source: one-gamma fraction and its error, with the mass and activity it was made with."""
function source_window(path)
    h5open(path, "r") do f
        read(f["schema"]) == "nausicaa.background_window.v1" || error("Unexpected schema in $path")
        (fraction = read(f["window_fraction"]), error = read(f["window_fraction_error"]), counts = read(f["counts"]), classes = read(f["classes"]),
         generated = read(f["generated_decays"]), saved = read(f["saved_events"]), window = (read(f["window/lower_keV"]), read(f["window/upper_keV"])),
         key = read(f["source/key"]), mass = read(f["source/mass_kg"]), Bq_kg = read(f["source/specific_activity_Bq_kg"]),
         card_sha = read(f["card_sha256"]), sha = bytes2hex(open(sha256, path)))
    end
end

"""
    roi_counts(lo, hi)

Track-selected events with the smeared energy in lo-hi keV for bb0nu, 214Bi and
208Tl, from the eITACA statistics tables; each table must reproduce its saved
`track` count with its recorded ROI.
"""
function roi_counts(lo::Real, hi::Real)
    Dict(map(("bb0nu", "bi214", "tl208")) do s
        path = joinpath(ROOT, "results/eitaca/IE_L1500_D400_$s/statistics/events.h5")
        h5open(path, "r") do f
            E = read(f["events/energy_keV"]); sel = read(f["events/selected"]) .== 1
            flow = Dict(zip(read(f["cut_flow/step"]), read(f["cut_flow/events"])))
            l0, h0 = read(f["roi_lower_keV"]), read(f["roi_upper_keV"])
            count(sel .& (l0 .<= E .<= h0)) == flow["track"] || error("The recorded ROI does not reproduce the track count of $path")
            s => (track = count(sel .& (lo .<= E .<= hi)), recorded = flow["track"], sha = bytes2hex(open(sha256, path)))
        end
    end)
end

"""Working points of the eITACA network: targets, pooled background acceptance of the window events and its error, total signal efficiency."""
function working_points(path)
    h5open(path, "r") do f
        t = read(f["target_signal_efficiency"])
        acc = sum(read(f["$iso/window/accepted"]) for iso in ISOTOPES); n = sum(read(f["$iso/window/events"]) for iso in ISOTOPES)
        net = acc ./ n
        (target = t, net = net, net_error = sqrt.(net .* (1 .- net) ./ n), accepted = acc, sample = n,
         signal = read(f["bb0nu/flow/track"]) / read(f["bb0nu/flow/generated"]) .* t)
    end
end

function prepare_elcc_background_rates(card_path::AbstractString = joinpath(ROOT, "config/background/ics_eitaca_elcc.toml"),
                                       count_toml::AbstractString = joinpath(ROOT, "results/background/eitaca_tl208_window_count.toml"),
                                       target::AbstractString = ""; roi = nothing)
    started = time(); r = resolved_shield(card_path); g = r.geometry; name = r.card.card["name"]
    r.family == "eitaca" || error("The ELCC rates use the eITACA efficiencies; $card_path is $(r.family)")
    tag(x) = replace(string(x), r"\.0$" => "")
    isempty(target) && (target = roi === nothing ? joinpath(ROOT, "results/background", name, "rates.h5") :
                                                  joinpath(ROOT, "results/background", name, "roi_$(tag(roi[1]))_$(tag(roi[2]))", "rates.h5"))
    target = abspath(target)
    isfile(target) && error("Preserve existing results: $target"); mkpath(dirname(target))
    eff_file = "results/eitaca/IE_L1500_D400_results/results.h5"
    eff = eitaca_efficiencies(joinpath(ROOT, eff_file), count_toml)          # eps_track per isotope (saved window events, ROI track-selected)
    wp = working_points(joinpath(ROOT, eff_file)); i80 = index80(wp.target)
    if roi !== nothing                                                       # count again in the new ROI
        rc = roi_counts(roi...)
        eff = Dict(iso => merge(eff[iso], (track = rc[iso].track,)) for iso in ISOTOPES)
        h5open(joinpath(ROOT, eff_file), "r") do f
            read(f["bb0nu/flow/track"]) == rc["bb0nu"].recorded || error("The bb0nu statistics differ from $eff_file")
            wp = merge(wp, (signal = rc["bb0nu"].track / read(f["bb0nu/flow/generated"]) .* wp.target,))
        end
    end
    d = EItaca.resolve_detector(joinpath(ROOT, "config/eitaca/eitaca.toml"); variant = joinpath(ROOT, r.card.card["variant"]), root = ROOT).detector
    rows = EItaca.derived_conditions(d; root = ROOT)
    scale = g.length_cm / r.sim["geometry.fiducial_length_cm"]                # 2 for a symmetric card
    mass_xe = scale * only(x[3] for x in rows if x[1] == "geometry" && x[2] == "xenon_mass_kg")
    mass_136 = scale * only(x[3] for x in rows if x[1] == "geometry" && x[2] == "xe136_mass_kg")
    sources = vcat([(key = "ics", material = r.card.card["ics"]["material"], mass = copper_mass_kg(g),
                     Bq = Dict("bi214" => r.card.card["ics"]["bi214_Bq_kg"], "tl208" => r.card.card["ics"]["tl208_Bq_kg"]),
                     window = iso -> joinpath(ROOT, "results/background", name, "pilot", iso, "window.h5"))],
                   [(key = s.key, material = s.material, mass = s.mass_kg, Bq = Dict("bi214" => s.bi214_Bq_kg, "tl208" => s.tl208_Bq_kg),
                     window = iso -> joinpath(ROOT, "results/background", name, "pilot", s.key, iso, "window.h5")) for s in layer_sources(r.card, g)])
    np = length(wp.target)
    tmp = target * ".tmp"
    try
        h5open(tmp, "w") do f
            f["schema"] = COMPONENT_RATES_SCHEMA; f["name"] = name; f["variant"] = r.variant; f["symmetric"] = is_symmetric(r.card)
            f["card_path"] = relpath(r.card.path, ROOT); f["card_text"] = r.card.text; f["card_sha256"] = r.card.sha256
            f["roi"] = roi === nothing ? "one FWHM around Qbb, 2452.0-2463.6 keV" : "$(roi[1])-$(roi[2]) keV (the ROI of NEXT-HD), smeared event energy"
            if roi !== nothing
                f["roi_keV"] = collect(Float64.(roi))
                for (k, v) in rc; f["roi_counts/$k/track"] = v.track; f["roi_counts/$k/recorded_roi_track"] = v.recorded; f["roi_counts/$k/statistics_sha256"] = v.sha; end
            end
            f["gas_length_cm"] = g.length_cm; f["xenon_mass_kg"] = mass_xe; f["xe136_mass_kg"] = mass_136
            f["efficiency_file"] = eff_file; f["efficiency_sha256"] = bytes2hex(open(sha256, joinpath(ROOT, eff_file)))
            f["source_keys"] = [s.key for s in sources]
            f["working_points/target_signal_efficiency"] = wp.target; f["working_points/signal_efficiency"] = wp.signal
            f["working_points/eps_net"] = wp.net; f["working_points/eps_net_error"] = wp.net_error
            f["working_points/net_accepted"] = wp.accepted; f["working_points/net_sample"] = wp.sample
            f["working_points/headline_index"] = i80
            for (k, v) in NEXT_HD; f["reference/next_hd/$k"] = v; end
            f["reference/next_hd/note"] = "arXiv:2005.06467, Tables 2-4: events per tonne of Xe-136, year and ROI (2454-2471 keV, 0.5 % FWHM); 12 cm copper, 1109 kg Xe-136; signal efficiency 24.6 %"
            for iso in ISOTOPES
                e = eff[iso]; p = "selection/$iso"
                eps_track = e.track / e.saved; eps_track_err = sqrt(eps_track * (1 - eps_track) / e.saved)
                f["$p/saved_window_events"] = e.saved; f["$p/track_selected_roi"] = e.track; f["$p/eps_track"] = eps_track; f["$p/eps_track_error"] = eps_track_err
                f["$p/eps_net"] = wp.net[i80]; f["$p/eps_net_error"] = wp.net_error[i80]; f["$p/note"] = e.note
            end
            total = zeros(np); window_var = zeros(np); eff_err = Dict(iso => zeros(np) for iso in ISOTOPES)
            for s in sources, iso in ISOTOPES
                w = source_window(s.window(iso)); q = "sources/$(s.key)/$iso"
                w.key == s.key || error("$(s.window(iso)) is the window of $(w.key), not $(s.key)")
                w.card_sha == r.card.sha256 || error("$(s.window(iso)) was made with another card")
                w.mass ≈ s.mass && w.Bq_kg == s.Bq[iso] || error("Mass or activity of $(s.window(iso)) differs from the card")
                e = eff[iso]; eps_track = e.track / e.saved; eps_track_err = sqrt(eps_track * (1 - eps_track) / e.saved)
                decays = s.mass * s.Bq[iso] * SECONDS_PER_YEAR; fw = w.fraction[1]; fw_err = w.error[1]
                rate = decays * fw * eps_track .* wp.net
                rel_eff = sqrt.((eps_track_err / eps_track)^2 .+ (wp.net_error ./ wp.net) .^ 2)
                rate_err = rate .* sqrt.((fw_err / fw)^2 .+ rel_eff .^ 2)
                total .+= rate; window_var .+= (rate .* (fw_err / fw)) .^ 2; eff_err[iso] .+= rate .* rel_eff
                f["$q/material"] = s.material; f["$q/mass_kg"] = s.mass; f["$q/specific_activity_Bq_kg"] = s.Bq[iso]; f["$q/decays_per_year"] = decays
                f["$q/window/fraction"] = w.fraction; f["$q/window/fraction_error"] = w.error; f["$q/window/classes"] = w.classes; f["$q/window/counts"] = w.counts
                f["$q/window/generated_decays"] = w.generated; f["$q/window/saved_events"] = w.saved; f["$q/window/keV"] = collect(w.window); f["$q/window/sha256"] = w.sha
                f["$q/window/events_per_year"] = decays * fw
                f["$q/working_points/events_per_year"] = rate; f["$q/working_points/events_per_year_error"] = rate_err
                f["$q/working_points/events_per_tonne_xe136_year"] = rate ./ (mass_136 / 1000)
                f["$q/eps_after_window"] = eps_track * wp.net[i80]
                f["$q/events_per_year"] = rate[i80]; f["$q/events_per_year_error"] = rate_err[i80]
                f["$q/events_per_tonne_xe_year"] = rate[i80] / (mass_xe / 1000); f["$q/events_per_tonne_xe136_year"] = rate[i80] / (mass_136 / 1000)
                f["$q/events_per_tonne_xe136_year_error"] = rate_err[i80] / (mass_136 / 1000)
                println("$(s.key) $iso: $(round(s.mass; sigdigits = 4)) kg, $(round(decays; sigdigits = 3)) decays/yr, window $(round(fw; sigdigits = 3)) ± $(round(fw_err; sigdigits = 2)), " *
                        "at 80 %: $(round(rate[i80]; sigdigits = 3)) ± $(round(rate_err[i80]; sigdigits = 2)) /yr, $(round(rate[i80] / (mass_136 / 1000); sigdigits = 3)) /(t Xe-136 yr)")
            end
            total_err = sqrt.(window_var .+ sum(v .^ 2 for v in values(eff_err)))
            f["working_points/total_events_per_year"] = total; f["working_points/total_events_per_year_error"] = total_err
            f["working_points/total_events_per_tonne_xe136_year"] = total ./ (mass_136 / 1000)
            f["working_points/total_events_per_tonne_xe136_year_error"] = total_err ./ (mass_136 / 1000)
            f["total/events_per_year"] = total[i80]; f["total/events_per_year_error"] = total_err[i80]
            f["total/events_per_tonne_xe_year"] = total[i80] / (mass_xe / 1000); f["total/events_per_tonne_xe_year_error"] = total_err[i80] / (mass_xe / 1000)
            f["total/events_per_tonne_xe136_year"] = total[i80] / (mass_136 / 1000); f["total/events_per_tonne_xe136_year_error"] = total_err[i80] / (mass_136 / 1000)
            f["tl208_count_toml"] = relpath(abspath(count_toml), ROOT); f["tl208_count_sha256"] = bytes2hex(open(sha256, count_toml))
            f["code_sha256"] = bytes2hex(open(sha256, @__FILE__)); f["time_s"] = time() - started
            for k in 1:np
                println("NET $(wp.target[k]): signal $(round(wp.signal[k]; digits = 3)), total $(round(total[k]; sigdigits = 3)) ± $(round(total_err[k]; sigdigits = 2)) /yr, " *
                        "$(round(1000 * total[k] / mass_136; sigdigits = 3)) ± $(round(1000 * total_err[k] / mass_136; sigdigits = 2)) /(t Xe-136 yr)")
            end
            println("Xe-136 $(round(mass_136; digits = 0)) kg, xenon $(round(mass_xe; digits = 0)) kg, gas length $(g.length_cm) cm")
        end
        Base.rename(tmp, target)
    catch
        isfile(tmp) && rm(tmp); rethrow()
    end
    println("RATES $target"); target
end

if abspath(PROGRAM_FILE) == @__FILE__
    flags = filter(a -> startswith(a, "--roi="), ARGS); args = filter(a -> !startswith(a, "--roi="), ARGS)
    length(args) <= 3 && length(flags) <= 1 || error("Usage: prepare_elcc_background_rates.jl [CARD] [EITACA_TL208_COUNT.toml] [OUTPUT.h5] [--roi=LO,HI]")
    roi = isempty(flags) ? nothing : Tuple(parse.(Float64, split(split(only(flags), "=")[2], ",")))
    prepare_elcc_background_rates(args...; roi)
end
