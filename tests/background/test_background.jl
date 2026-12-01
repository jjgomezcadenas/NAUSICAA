# Shielding cards, shield geometry, the ICS vertex sampler and its weights, and the NEXUS macros.
using Test, Random, Statistics
include(joinpath(@__DIR__, "../../scripts/background/write_background_macros.jl"))

@testset "Shielding cards and geometry" begin
    @test basename.(shield_cards()) == ["ics_eitaca.toml", "ics_eitaca_elcc.toml", "ics_eitaca_elcc_sym.toml", "ics_iitaca.toml"]
    ii = resolved_shield(joinpath(ROOT, "config/background/ics_iitaca.toml")); ie = resolved_shield(joinpath(ROOT, "config/background/ics_eitaca.toml"))
    @test (ii.family, ii.variant) == ("iitaca", "II_L1500_D350") && (ie.family, ie.variant) == ("eitaca", "IE_L1500_D400")
    for r in (ii, ie)
        g = r.geometry
        @test (g.radius_cm, g.length_cm, g.thickness_cm, g.sampling_length_cm) == (200.0, 150.0, 20.0, 2.9)
        @test g.inner_cm == 201.5 && outer_cm(g) == 221.5
    end
    @test (ii.geometry.zmin_cm, ii.geometry.zmax_cm) == (-21.5, 161.5)        # IFG and MARS region; transfer gap, boards and 10 cm of HDPE
    @test (ie.geometry.zmin_cm, ie.geometry.zmax_cm) == (-10.0, 151.0)        # HV buffer; EL gap and EL structure
    g = ii.geometry
    @test volume_barrel_cm3(g) ≈ π * (221.5^2 - 201.5^2) * 183.0 && volume_disk_cm3(g) ≈ π * 221.5^2 * 20.0
    @test copper_mass_kg(g) ≈ (volume_barrel_cm3(g) + 2 * volume_disk_cm3(g)) * 8.96 / 1000
    @test 95_000 < copper_mass_kg(g) < 105_000                                  # about 99 t: 4.9 m3 of barrel and 6.2 m3 of disks
    @test decays_per_year(g, 1.2e-6) ≈ copper_mass_kg(g) * 1.2e-6 * 365.25 * 86400
    @test_throws ArgumentError load_shielding(joinpath(ROOT, "config/iitaca/gas.toml"))
end

@testset "ICS sampler and weights" begin
    r = resolved_shield(joinpath(ROOT, "config/background/ics_iitaca.toml")); g = r.geometry
    rng = MersenneTwister(20261118); n = 400_000
    v = [sample_vertex(g, rng) for _ in 1:n]
    w = [weight(g, p...) for p in v]; d = [depth_cm(g, p...) for p in v]; k = [piece(g, p...) for p in v]
    @test all(0 .<= d .<= g.thickness_cm) && all(>(0), w)
    tol(x) = 4 * std(x) / sqrt(n)                                              # four standard errors of a weighted mean
    @test isapprox(mean(w), 1.0; atol = tol(w))                                 # the weights restore the uniform distribution
    frac(sel) = (x = w .* sel; (sum(x) / n, tol(x)))
    for (p, expected) in ((:barrel, volume_barrel_cm3(g)), (:cathode, volume_disk_cm3(g)), (:anode, volume_disk_cm3(g)))
        f, e = frac(k .== p); @test isapprox(f, expected / volume_cm3(g); atol = e)
    end
    # weighted depths follow the copper volume: in the barrel the volume grows with the depth as (inner + depth)
    inner = g.inner_cm; out = outer_cm(g); L = cavity_length_cm(g); t = g.thickness_cm
    volume_below(x) = (π * ((inner + x)^2 - inner^2) * L + 2π * out^2 * x) / volume_cm3(g)
    mean_depth = (2π * L * (inner * t^2 / 2 + t^3 / 3) + 2π * out^2 * t^2 / 2) / volume_cm3(g)
    @test isapprox(sum(w .* d) / n, mean_depth; atol = tol(w .* d)) && 10.0 < mean_depth < 10.3
    for x in (5.0, 10.0, 15.0)
        f, e = frac(d .< x); @test isapprox(f, volume_below(x); atol = e)
    end
    @test mean(d) < 3.0 && count(<(3.0), d) / n > 0.6                          # most decays sampled near the inner face
    # the depth density integrates to one and matches the sampled depths
    λ = g.sampling_length_cm; t = g.thickness_cm
    @test isapprox(sum(depth_density(g, x) for x in 0.005:0.01:t) * 0.01, 1.0; atol = 1e-3)
    @test isapprox(count(<(λ), d) / n, (1 - exp(-1)) / (1 - exp(-t / λ)); atol = 0.005)   # truncated exponential below one sampling length
    # uniform depth when the sampling length is zero: the disks have weight one; the barrel
    # keeps the radial factor 2 (inner + depth) / (inner + outer), which averages to one
    u = ShieldGeometry(g.radius_cm, g.length_cm, g.inner_cm, g.zmin_cm, g.zmax_cm, g.thickness_cm, 0.0, g.density_g_cm3)
    vu = [sample_vertex(u, rng) for _ in 1:20_000]
    for p in vu
        expected = piece(u, p...) == :barrel ? 2 * (u.inner_cm + depth_cm(u, p...)) / (u.inner_cm + outer_cm(u)) : 1.0
        @test isapprox(weight(u, p...), expected; rtol = 1e-9)
    end
    wu = [weight(u, p...) for p in vu]; @test isapprox(mean(wu), 1.0; atol = 4 * std(wu) / sqrt(length(wu))) && all(0.95 .< wu .< 1.05)
    @test_throws ArgumentError piece(g, 0.0, 0.0, 50.0)                        # inside the cavity
    @test_throws ArgumentError piece(g, 0.0, 0.0, g.zmax_cm + g.thickness_cm + 1.0)
end

@testset "ELCC card: layer sources" begin
    r = resolved_shield(joinpath(ROOT, "config/background/ics_eitaca_elcc.toml")); g = r.geometry; c = r.card.card
    s = sheet_thickness_cm(r.card)
    @test s ≈ 0.413 / 10 / 1.42 && 0.029 < s < 0.0292                          # 0.413 kg/m2 of Kapton at 1.42 g/cm3
    @test g.inner_cm == 201.5 && (g.zmin_cm, g.zmax_cm) == (-10.0, 150.0 + 0.5 + 2s)   # ELCC on the gas: sheet, PTFE, sheet
    src = Dict(x.key => x for x in layer_sources(r.card, g))
    @test sort(collect(keys(src))) == ["anode_layer", "anode_sheets", "barrel_layer"]
    @test src["barrel_layer"].mass_kg ≈ π * (201.5^2 - 201.0^2) * 150.0 * 2.2 / 1000          # about 209 kg of PTFE
    @test src["anode_layer"].mass_kg ≈ π * 201.5^2 * 0.5 * 2.2 / 1000                         # about 140 kg of PTFE
    @test src["anode_sheets"].mass_kg ≈ 2 * π * 2.015^2 * 0.413                               # 0.413 kg/m2 on each side
    @test src["anode_sheets"].volumes == ["ITACA_ANODE_SHEET_GAS_SIDE", "ITACA_ANODE_SHEET_COPPER_SIDE"]
    # NEXT-HD Table 1: 214Bi = 238U, 208Tl = 0.3594 x 232Th
    @test (c["ics"]["bi214_Bq_kg"], src["anode_sheets"].bi214_Bq_kg, src["barrel_layer"].bi214_Bq_kg) == (1.28e-6, 1.10e-4, 5.0e-6)
    for (Tl, Th) in ((c["ics"]["tl208_Bq_kg"], 1.22e-6), (src["barrel_layer"].tl208_Bq_kg, 0.103e-6), (src["anode_sheets"].tl208_Bq_kg, 81e-6))
        @test isapprox(Tl, 0.3594 * Th; rtol = 1e-3)
    end
    # the cylinders of the anode stack touch: gas, sheet, layer, sheet, copper
    a = src["anode_layer"].cylinders[1]; k = src["anode_sheets"].cylinders
    @test k[1][3] == 150.0 && k[1][4] ≈ a[3] && a[4] ≈ k[2][3] && k[2][4] ≈ g.zmax_cm
    @test in_source(src["anode_layer"], 100.0, 0.0, 150.0 + s + 0.25) && !in_source(src["anode_layer"], 100.0, 0.0, 150.0 + s / 2)
    @test in_source(src["barrel_layer"], 0.0, 201.2, 75.0) && !in_source(src["barrel_layer"], 0.0, 200.5, 75.0)
    # cards without layer activities have no layer sources
    @test isempty(layer_sources(load_shielding(joinpath(ROOT, "config/background/ics_eitaca.toml")), resolved_shield(joinpath(ROOT, "config/background/ics_eitaca.toml")).geometry))
end

@testset "Symmetric ELCC detector" begin
    r = resolved_shield(joinpath(ROOT, "config/background/ics_eitaca_elcc_sym.toml")); g = r.geometry; c = r.card.card
    s = sheet_thickness_cm(r.card); m = mesh_thickness_cm(r.card); stack = 0.5 + 2s
    @test is_symmetric(r.card) && g.length_cm == 300.0 && (g.zmin_cm, g.zmax_cm) == (-stack, 300.0 + stack)
    @test g.inner_cm == 200.0 + 1.0 + 0.1 + 0.5 && outer_cm(g) == 221.6
    @test m ≈ π * 0.01^2 / (2 * 0.5) && 3.1e-4 < m < 3.2e-4                    # 100 um wires at 5 mm in both directions: 3.14 um of steel
    src = Dict(x.key => x for x in layer_sources(r.card, g))
    @test sort(collect(keys(src))) == ["anode_layer", "anode_sheets", "barrel_fibres", "barrel_layer", "cathode_mesh"]
    @test src["barrel_fibres"].mass_kg ≈ π * (201.1^2 - 201.0^2) * 300.0 * 1.06 / 1000 && 39 < src["barrel_fibres"].mass_kg < 41
    @test src["barrel_layer"].mass_kg ≈ π * (201.6^2 - 201.1^2) * 300.0 * 2.2 / 1000
    @test src["anode_layer"].mass_kg ≈ 2 * π * 201.6^2 * 0.5 * 2.2 / 1000                    # both ends
    @test src["anode_sheets"].mass_kg ≈ 4 * π * 2.016^2 * 0.413                               # four sheets
    @test src["cathode_mesh"].mass_kg ≈ π * 2.0^2 * 0.02513 rtol = 1e-3                       # 25 g/m2 over the gas disk
    # both ends mirror each other about the centre; the mesh sits at z = 150 cm inside the gas
    k = src["anode_sheets"].cylinders; @test length(k) == 4 && k[3] == (k[1][1], k[1][2], 300.0 - k[1][4], 300.0 - k[1][3])
    @test in_source(src["anode_layer"], 50.0, 0.0, -s - 0.25) && in_source(src["anode_layer"], 50.0, 0.0, 300.0 + s + 0.25)
    @test in_source(src["cathode_mesh"], 10.0, 10.0, 150.0) && !in_source(src["cathode_mesh"], 10.0, 10.0, 150.01)
    @test in_source(src["barrel_fibres"], 0.0, 201.05, 10.0) && !in_source(src["barrel_fibres"], 0.0, 201.3, 10.0)
    @test isapprox(src["barrel_fibres"].tl208_Bq_kg, 0.3594 * 0.058e-3; rtol = 1e-3) && src["barrel_fibres"].bi214_Bq_kg == 0.042e-3
    @test (src["cathode_mesh"].bi214_Bq_kg, src["cathode_mesh"].tl208_Bq_kg) == (1.0e-3, 4.0e-4)
    @test copper_mass_kg(g) ≈ (π * (221.6^2 - 201.6^2) * (300.0 + 2stack) + 2π * 221.6^2 * 20.0) * 8.96 / 1000   # about 127 t
end

@testset "Macros of the shielding cards" begin
    for card in shield_cards(), (folder, files) in card_macros(card)
        dir = joinpath(ROOT, BACKGROUND_MACRO_ROOT, folder)
        @test sort(readdir(dir)) == sort(collect(keys(files)))
        for (file, text) in files
            @test read(joinpath(dir, file), String) == text
            @test !occursin("@", replace(text, r"@(SEED|START_ID|OUTPUT|CONFIG)@" => ""))
        end
    end
    for card in shield_cards()
        name, files = shield_macros(card)
        m = files["ItacaChamber.mac"]
        @test occursin("/Geometry/ItacaChamber/radius 200. cm", m) && occursin("/Geometry/ItacaChamber/length $(is_symmetric(load_shielding(card)) ? "300." : "150.") cm", m)
        @test occursin("/Geometry/ItacaChamber/shield_thickness 20. cm", m) && occursin("/Geometry/ItacaChamber/shield_sampling_length 2.9 cm", m)
        @test occursin("/Geometry/ItacaChamber/barrel_layer_material G4_TEFLON", m)
        for iso in ("bi214", "tl208")
            c = files["ItacaChamber.$iso.config.mac"]
            @test occursin("/Generator/IonGenerator/region ICS", c) && occursin("/control/execute macros/background/$name/ItacaChamber.mac", c)
            @test occursin("/Actions/DefaultEventAction/min_energy 2420. keV", c) && occursin("/Actions/DefaultEventAction/max_energy 2490. keV", c)
            @test occursin("RegisterGenerator IonGenerator", files["ItacaChamber.$iso.init.mac"])
            @test occursin("RegisterDelayedMacro macros/background/$name/ItacaChamber.$iso.decay.mac", files["ItacaChamber.$iso.init.mac"])
        end
        @test occursin("atomic_number 83\n/Generator/IonGenerator/mass_number 214", files["ItacaChamber.bi214.config.mac"])
        @test occursin("nucleusLimits 214 214 83 83", files["ItacaChamber.bi214.decay.mac"]) && occursin("nucleusLimits 208 208 81 81", files["ItacaChamber.tl208.decay.mac"])
    end
    ii = shield_macros(joinpath(ROOT, "config/background/ics_iitaca.toml"))[2]["ItacaChamber.mac"]; ie = shield_macros(joinpath(ROOT, "config/background/ics_eitaca.toml"))[2]["ItacaChamber.mac"]
    @test occursin("helium_mole_fraction 0.0", ii) && occursin("anode_layer_thickness 10. cm", ii) && occursin("cathode_gap 20.5 cm", ii)
    @test occursin("helium_mole_fraction 0.158", ie) && occursin("cathode_layer_thickness 0. cm", ie) && occursin("cathode_gap 10. cm", ie)
    @test !occursin("anode_sheet", ii) && !occursin("anode_sheet", ie)
    elcc = card_macros(joinpath(ROOT, "config/background/ics_eitaca_elcc.toml"))
    @test sort(collect(keys(elcc))) == ["IE_L1500_ELCC", "IE_L1500_ELCC_ANODE_LAYER", "IE_L1500_ELCC_ANODE_SHEETS", "IE_L1500_ELCC_BARREL_LAYER"]
    m = elcc["IE_L1500_ELCC"]["ItacaChamber.mac"]
    @test occursin("/Geometry/ItacaChamber/anode_sheet_thickness 0.0290845 cm", m) && occursin("/Geometry/ItacaChamber/anode_sheet_material G4_KAPTON", m)
    @test occursin("/Geometry/ItacaChamber/anode_gap 0. cm", m) && occursin("/Geometry/ItacaChamber/anode_layer_material G4_TEFLON", m)
    sym = card_macros(joinpath(ROOT, "config/background/ics_eitaca_elcc_sym.toml"))
    @test sort(collect(keys(sym))) == ["IE_SYM_ELCC", "IE_SYM_ELCC_ANODE_LAYER", "IE_SYM_ELCC_ANODE_SHEETS", "IE_SYM_ELCC_BARREL_FIBRES", "IE_SYM_ELCC_BARREL_LAYER", "IE_SYM_ELCC_CATHODE_MESH"]
    ms = sym["IE_SYM_ELCC"]["ItacaChamber.mac"]
    @test occursin("/Geometry/ItacaChamber/length 300. cm", ms) && occursin("/Geometry/ItacaChamber/symmetric true", ms)
    @test occursin("/Geometry/ItacaChamber/cathode_mesh_thickness 3.14159 um", ms) && occursin("/Geometry/ItacaChamber/barrel_fibre_thickness 0.1 cm", ms)
    @test !occursin("cathode_gap", ms) && occursin("/Generator/IonGenerator/region CATHODE_MESH\n", sym["IE_SYM_ELCC_CATHODE_MESH"]["ItacaChamber.tl208.config.mac"])
    @test !occursin("symmetric", m) && !occursin("fibre", m)
    for (folder, region) in (("IE_L1500_ELCC", "ICS"), ("IE_L1500_ELCC_BARREL_LAYER", "BARREL_LAYER"), ("IE_L1500_ELCC_ANODE_LAYER", "ANODE_LAYER"), ("IE_L1500_ELCC_ANODE_SHEETS", "ANODE_SHEETS"))
        f = elcc[folder]; @test f["ItacaChamber.mac"] == m
        for iso in ("bi214", "tl208")
            @test occursin("/Generator/IonGenerator/region $region\n", f["ItacaChamber.$iso.config.mac"])
            @test occursin("/control/execute macros/background/$folder/ItacaChamber.mac", f["ItacaChamber.$iso.config.mac"])
            @test occursin("RegisterDelayedMacro macros/background/$folder/ItacaChamber.$iso.decay.mac", f["ItacaChamber.$iso.init.mac"])
        end
    end
end
