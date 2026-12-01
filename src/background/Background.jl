"""
Radiogenic background of the ITACA detectors: the inner copper shield (ICS) in
which the 214Bi and 208Tl decays are generated.

A shielding card (`config/background/*.toml`, schema
`nausicaa.background_shielding.v1`) names the detector family and variant that
give the fiducial gas, and holds the copper (material, density, thickness,
specific activities, depth sampling length) and the xenon gap and passive
layer on each face. `ShieldGeometry` is the copper around that gas, in cm and
in the detector coordinates of the Geant4 geometry (z = 0 to the fiducial
length along the axis): the cavity of inner radius `inner_cm` between the
copper disks at `zmin_cm` and `zmax_cm`, with the copper `thickness_cm` on
every face.

The Geant4 region `ICS` (ItacaChamber.cc) draws the decay vertex in three
steps: the piece (barrel, cathode disk at z < zmin, anode disk at z > zmax)
with probability proportional to its volume, the depth from the inner face
with density exp(-depth/lambda) truncated at the thickness (uniform when
lambda = 0), and a uniform position on the surface at that depth.
`sample_vertex` reproduces those steps. The uniform distribution in the
copper is restored by `weight`, A(depth) / (V_piece p(depth)), where A is the
area of the surface at that depth and p the depth density: the mean of the
weights over the sampled vertices is one, and the weighted sum of the events
in the energy window over the number of decays generated estimates the
fraction of uniform decays that reach the window.

A card may also give the activities of the passive layers (`layer_*` keys of
a face) and a thin sheet on each side of the anode layer (`sheet_*` keys of
`[anode]`). `layer_sources` returns them as `LayerSource`s: the Geant4 region
that draws vertices uniform in their volume (ItacaChamber.cc), the volume
names, the mass and the specific activities. Thin layers do not shield
themselves, so their events have weight one.

A symmetric card (`symmetric = true`) describes the whole detector of a
variant built twice about the cathode: the gas is twice the fiducial length of
the variant, the anode stack closes both ends (mirrored about the centre), and
`[cathode]` gives the central mesh (`mesh_*` keys: wire diameter and pitch of a
woven mesh with wires in both directions, simulated as a disk of the same mass
per area). `[barrel]` may give a fibre layer (`fibre_*` keys) between the gap
and the barrel layer, facing the gas.
"""
module Background

using TOML
using SHA
using Random

export ShieldCard, load_shielding, ShieldGeometry, shield_geometry, cavity_length_cm, outer_cm,
       volume_barrel_cm3, volume_disk_cm3, volume_cm3, copper_mass_kg, activity_Bq, decays_per_year,
       depth_density, sample_vertex, piece, depth_cm, weight, SECONDS_PER_YEAR,
       sheet_thickness_cm, fibre_thickness_cm, mesh_thickness_cm, is_symmetric, LayerSource, layer_sources, in_source

const SCHEMA = "nausicaa.background_shielding.v1"
const FAMILIES = ("iitaca", "eitaca")
const FACES = ("barrel", "anode", "cathode")
const ICS_KEYS = ("material", "density_g_cm3", "thickness_cm", "bi214_Bq_kg", "tl208_Bq_kg", "sampling_length_cm")
"Julian year, as in the activity budget of ITACA revisited."
const SECONDS_PER_YEAR = 365.25 * 86400

"Keys of a face that make its passive layer a source; the anode sheets need all of SHEET_KEYS."
const LAYER_SOURCE_KEYS = ("layer_density_g_cm3", "layer_bi214_Bq_kg", "layer_tl208_Bq_kg")
const SHEET_KEYS = ("sheet_material", "sheet_areal_density_kg_m2", "sheet_density_g_cm3", "sheet_bi214_Bq_kg", "sheet_tl208_Bq_kg")
const FIBRE_KEYS = ("fibre_material", "fibre_thickness_cm", "fibre_density_g_cm3", "fibre_bi214_Bq_kg", "fibre_tl208_Bq_kg")
const MESH_KEYS = ("mesh_material", "mesh_wire_diameter_um", "mesh_pitch_mm", "mesh_density_g_cm3", "mesh_bi214_Bq_kg", "mesh_tl208_Bq_kg")

"""A shielding card: path, text, SHA-256 of the text, and the parsed values."""
struct ShieldCard
    path::String
    text::String
    sha256::String
    card::Dict{String,Any}
end

"""
    load_shielding(path)::ShieldCard

Read a shielding card and require its schema, the family, the variant path,
the saved window, the `[ics]` values and the gap, layer material and layer
thickness of the three faces.
"""
function load_shielding(path::AbstractString)::ShieldCard
    text = read(path, String); d = TOML.parse(text)
    get(d, "schema", "") == SCHEMA || throw(ArgumentError("Expected schema $SCHEMA in $path"))
    for k in ("name", "family", "variant", "saved_window", "ics", FACES...)
        haskey(d, k) || throw(ArgumentError("Missing $k in $path"))
    end
    d["family"] in FAMILIES || throw(ArgumentError("Unknown family $(d["family"]) in $path"))
    d["saved_window"] in ("gamma", "general") || throw(ArgumentError("saved_window must be gamma or general in $path"))
    for k in ICS_KEYS
        haskey(d["ics"], k) || throw(ArgumentError("Missing ics.$k in $path"))
    end
    d["ics"]["thickness_cm"] > 0 || throw(ArgumentError("ics.thickness_cm must be positive in $path"))
    d["ics"]["sampling_length_cm"] >= 0 || throw(ArgumentError("ics.sampling_length_cm must not be negative in $path"))
    symmetric = get(d, "symmetric", false)
    symmetric isa Bool || throw(ArgumentError("symmetric must be true or false in $path"))
    if symmetric
        for k in MESH_KEYS
            haskey(d["cathode"], k) || throw(ArgumentError("Missing cathode.$k of the symmetric detector in $path"))
        end
    end
    for k in FIBRE_KEYS[2:end]
        haskey(d["barrel"], k) && d["barrel"][k] < 0 && throw(ArgumentError("barrel.$k must not be negative in $path"))
    end
    given = [k for k in FIBRE_KEYS if haskey(d["barrel"], k)]
    isempty(given) || length(given) == length(FIBRE_KEYS) || throw(ArgumentError("barrel needs all of $(FIBRE_KEYS) or none in $path"))
    for f in (symmetric ? ("barrel", "anode") : FACES), k in ("gap_cm", "layer_material", "layer_thickness_cm")
        haskey(d[f], k) || throw(ArgumentError("Missing $f.$k in $path"))
        k == "layer_material" || d[f][k] >= 0 || throw(ArgumentError("$f.$k must not be negative in $path"))
    end
    for f in (symmetric ? ("barrel", "anode") : FACES)
        given = [k for k in LAYER_SOURCE_KEYS if haskey(d[f], k)]
        isempty(given) || length(given) == length(LAYER_SOURCE_KEYS) || throw(ArgumentError("$f needs all of $(LAYER_SOURCE_KEYS) or none in $path"))
        isempty(given) || d[f]["layer_thickness_cm"] > 0 || throw(ArgumentError("$f has layer activities but no layer in $path"))
    end
    given = [k for k in SHEET_KEYS if haskey(d["anode"], k)]
    isempty(given) || length(given) == length(SHEET_KEYS) || throw(ArgumentError("anode needs all of $(SHEET_KEYS) or none in $path"))
    isempty(given) || (d["anode"]["sheet_areal_density_kg_m2"] > 0 && d["anode"]["sheet_density_g_cm3"] > 0) ||
        throw(ArgumentError("anode sheet areal density and density must be positive in $path"))
    ShieldCard(String(path), text, bytes2hex(sha256(text)), d)
end

"""The copper around the fiducial gas, in cm (see the module documentation)."""
struct ShieldGeometry
    radius_cm::Float64            # fiducial gas radius
    length_cm::Float64            # fiducial gas length, z = 0 to length
    inner_cm::Float64             # inner radius of the copper barrel
    zmin_cm::Float64              # inner face of the cathode disk (z < 0 side)
    zmax_cm::Float64              # inner face of the anode disk
    thickness_cm::Float64         # copper on every face
    sampling_length_cm::Float64   # depth sampling length lambda; 0 = uniform
    density_g_cm3::Float64        # copper density
end

"""
    shield_geometry(card, radius_cm, length_cm)::ShieldGeometry

The geometry of a card around a fiducial gas of the given radius and length,
as ItacaChamber::ConstructShielding builds it.
"""
function shield_geometry(card::ShieldCard, radius_cm::Real, length_cm::Real)::ShieldGeometry
    c = card.card; b = c["barrel"]; a = c["anode"]; k = c["cathode"]; ics = c["ics"]
    L = is_symmetric(card) ? 2 * length_cm : length_cm                 # the variant gives one drift length
    stack = a["gap_cm"] + a["layer_thickness_cm"] + 2 * sheet_thickness_cm(card)
    ShieldGeometry(radius_cm, L, radius_cm + b["gap_cm"] + fibre_thickness_cm(card) + b["layer_thickness_cm"],
                   is_symmetric(card) ? -stack : -(k["gap_cm"] + k["layer_thickness_cm"]), L + stack,
                   ics["thickness_cm"], ics["sampling_length_cm"], ics["density_g_cm3"])
end

"""Whether the card describes the symmetric detector (anode stacks at both ends, cathode mesh at the centre)."""
is_symmetric(card::ShieldCard) = get(card.card, "symmetric", false)

"""Thickness of the barrel fibre layer in cm; 0 without fibres."""
fibre_thickness_cm(card::ShieldCard) = Float64(get(card.card["barrel"], "fibre_thickness_cm", 0.0))

"""
Thickness in cm of the disk with the mass per area of a woven mesh with wires of
diameter d in both directions at pitch p: 2 (pi d^2 / 4) / p = pi d^2 / (2 p).
0 without a mesh.
"""
function mesh_thickness_cm(card::ShieldCard)
    is_symmetric(card) || return 0.0
    k = card.card["cathode"]; d = k["mesh_wire_diameter_um"] * 1e-4; p = k["mesh_pitch_mm"] * 0.1
    π * d^2 / (2p)
end

"""Thickness of each anode sheet in cm: areal density (kg/m2) over density (g/cm3); 0 without sheets."""
sheet_thickness_cm(card::ShieldCard) = haskey(card.card["anode"], "sheet_areal_density_kg_m2") ?
    card.card["anode"]["sheet_areal_density_kg_m2"] / 10 / card.card["anode"]["sheet_density_g_cm3"] : 0.0

"""
A passive layer in which decays are generated: `key` (barrel_layer,
anode_layer, anode_sheets), the Geant4 region, the volume names, the material,
the mass, the specific activities, and the cylinders (rmin, rmax, zmin, zmax)
in cm, detector coordinates, that make up its volume.
"""
struct LayerSource
    key::String
    region::String
    volumes::Vector{String}
    material::String
    mass_kg::Float64
    bi214_Bq_kg::Float64
    tl208_Bq_kg::Float64
    cylinders::Vector{NTuple{4,Float64}}
end

"""
    layer_sources(card, g)::Vector{LayerSource}

The passive layers of a card that carry activities, as ItacaChamber::ConstructShielding
places them: the barrel layer from radius + gap to the copper over the gas
length; the anode layer and its two sheets, full disks of the copper inner
radius, from the gas outward: gap, sheet, layer, sheet.
"""
function layer_sources(card::ShieldCard, g::ShieldGeometry)::Vector{LayerSource}
    c = card.card; b = c["barrel"]; a = c["anode"]; out = LayerSource[]; L = g.length_cm; sym = is_symmetric(card)
    vol(cyl) = sum(π * (r2^2 - r1^2) * (z2 - z1) for (r1, r2, z1, z2) in cyl)
    ends(cyl) = sym ? vcat(cyl, [(r1, r2, L - z2, L - z1) for (r1, r2, z1, z2) in cyl]) : cyl    # mirrored about L/2
    f = fibre_thickness_cm(card); r0 = g.radius_cm + b["gap_cm"]
    if f > 0
        cyl = [(r0, r0 + f, 0.0, L)]
        push!(out, LayerSource("barrel_fibres", "BARREL_FIBRES", ["ITACA_BARREL_FIBRES"], b["fibre_material"],
                               vol(cyl) * b["fibre_density_g_cm3"] / 1000, b["fibre_bi214_Bq_kg"], b["fibre_tl208_Bq_kg"], cyl))
    end
    if haskey(b, "layer_bi214_Bq_kg")
        cyl = [(r0 + f, g.inner_cm, 0.0, L)]
        push!(out, LayerSource("barrel_layer", "BARREL_LAYER", ["ITACA_BARREL_LAYER"], b["layer_material"],
                               vol(cyl) * b["layer_density_g_cm3"] / 1000, b["layer_bi214_Bq_kg"], b["layer_tl208_Bq_kg"], cyl))
    end
    s = sheet_thickness_cm(card); z0 = L + a["gap_cm"]; t = a["layer_thickness_cm"]
    if haskey(a, "layer_bi214_Bq_kg")
        cyl = ends([(0.0, g.inner_cm, z0 + s, z0 + s + t)])
        push!(out, LayerSource("anode_layer", "ANODE_LAYER", ["ITACA_ANODE_LAYER"], a["layer_material"],
                               vol(cyl) * a["layer_density_g_cm3"] / 1000, a["layer_bi214_Bq_kg"], a["layer_tl208_Bq_kg"], cyl))
    end
    if s > 0
        cyl = ends([(0.0, g.inner_cm, z0, z0 + s), (0.0, g.inner_cm, z0 + s + t, z0 + 2s + t)])
        push!(out, LayerSource("anode_sheets", "ANODE_SHEETS", ["ITACA_ANODE_SHEET_GAS_SIDE", "ITACA_ANODE_SHEET_COPPER_SIDE"], a["sheet_material"],
                               vol(cyl) * a["sheet_density_g_cm3"] / 1000, a["sheet_bi214_Bq_kg"], a["sheet_tl208_Bq_kg"], cyl))
    end
    if sym
        k = c["cathode"]; m = mesh_thickness_cm(card); cyl = [(0.0, g.radius_cm, L / 2 - m / 2, L / 2 + m / 2)]
        push!(out, LayerSource("cathode_mesh", "CATHODE_MESH", ["ITACA_CATHODE_MESH"], k["mesh_material"],
                               vol(cyl) * k["mesh_density_g_cm3"] / 1000, k["mesh_bi214_Bq_kg"], k["mesh_tl208_Bq_kg"], cyl))
    end
    out
end

"""Whether a point (cm) lies in the volume of a layer source, within a tolerance."""
in_source(src::LayerSource, x::Real, y::Real, z::Real; tolerance_cm = 1e-4) =
    any(r1 - tolerance_cm <= hypot(x, y) <= r2 + tolerance_cm && z1 - tolerance_cm <= z <= z2 + tolerance_cm for (r1, r2, z1, z2) in src.cylinders)

cavity_length_cm(g::ShieldGeometry) = g.zmax_cm - g.zmin_cm
outer_cm(g::ShieldGeometry) = g.inner_cm + g.thickness_cm
volume_barrel_cm3(g::ShieldGeometry) = π * (outer_cm(g)^2 - g.inner_cm^2) * cavity_length_cm(g)
volume_disk_cm3(g::ShieldGeometry) = π * outer_cm(g)^2 * g.thickness_cm
volume_cm3(g::ShieldGeometry) = volume_barrel_cm3(g) + 2 * volume_disk_cm3(g)
copper_mass_kg(g::ShieldGeometry) = volume_cm3(g) * g.density_g_cm3 / 1000
"Activity of the copper in Bq from its specific activity in Bq/kg."
activity_Bq(g::ShieldGeometry, Bq_kg::Real) = copper_mass_kg(g) * Bq_kg
decays_per_year(g::ShieldGeometry, Bq_kg::Real) = activity_Bq(g, Bq_kg) * SECONDS_PER_YEAR

"""Density of the sampled depth at `depth_cm`: exponential truncated at the thickness, or uniform."""
function depth_density(g::ShieldGeometry, depth_cm::Real)
    0 <= depth_cm <= g.thickness_cm || return 0.0
    λ = g.sampling_length_cm; t = g.thickness_cm
    λ > 0 ? exp(-depth_cm / λ) / (λ * (1 - exp(-t / λ))) : 1 / t
end

"""
    sample_vertex(g, rng) -> (x_cm, y_cm, z_cm)

One decay vertex with the steps of region ICS of ItacaChamber::GenerateVertex,
in the same order of the random numbers: depth, piece, azimuth, then the
radius (disks) or the axial position (barrel).
"""
function sample_vertex(g::ShieldGeometry, rng::AbstractRNG)
    t = g.thickness_cm; λ = g.sampling_length_cm; inner = g.inner_cm; outer = outer_cm(g); L = cavity_length_cm(g)
    v_barrel = volume_barrel_cm3(g); v_disk = volume_disk_cm3(g)
    depth = λ > 0 ? -λ * log(1 - rand(rng) * (1 - exp(-t / λ))) : t * rand(rng)
    u = rand(rng) * (v_barrel + 2 * v_disk)
    φ = 2π * rand(rng)
    if u < v_barrel
        r = inner + depth; z = g.zmin_cm + L * rand(rng)
    else
        r = outer * sqrt(rand(rng)); z = u < v_barrel + v_disk ? g.zmin_cm - depth : g.zmax_cm + depth
    end
    (r * cos(φ), r * sin(φ), z)
end

"""
    piece(g, x_cm, y_cm, z_cm) -> :barrel | :cathode | :anode

The piece of the copper holding a point; an error for a point outside the copper.
"""
function piece(g::ShieldGeometry, x::Real, y::Real, z::Real; tolerance_cm = 1e-4)
    r = hypot(x, y); t = g.thickness_cm; out = outer_cm(g)
    r <= out + tolerance_cm || throw(ArgumentError("Point outside the copper: r = $r cm"))
    if z < g.zmin_cm
        z >= g.zmin_cm - t - tolerance_cm || throw(ArgumentError("Point beyond the cathode disk: z = $z cm"))
        return :cathode
    elseif z > g.zmax_cm
        z <= g.zmax_cm + t + tolerance_cm || throw(ArgumentError("Point beyond the anode disk: z = $z cm"))
        return :anode
    end
    r >= g.inner_cm - tolerance_cm || throw(ArgumentError("Point inside the cavity: r = $r cm, z = $z cm"))
    :barrel
end

"""Depth of a point from the inner face of its piece, clamped to [0, thickness]."""
function depth_cm(g::ShieldGeometry, x::Real, y::Real, z::Real)
    p = piece(g, x, y, z)
    d = p == :barrel ? hypot(x, y) - g.inner_cm : p == :cathode ? g.zmin_cm - z : z - g.zmax_cm
    clamp(d, 0.0, g.thickness_cm)
end

"""
    weight(g, x_cm, y_cm, z_cm)

Weight of a vertex drawn by `sample_vertex` (or region ICS) that restores the
uniform distribution in the copper: A(depth) / (V_piece p(depth)), with A the
area of the surface at that depth (2 pi (inner + depth) L_cavity for the
barrel, pi outer^2 for a disk) and V_piece the volume of the piece. Its mean
over the sampled vertices is one.
"""
function weight(g::ShieldGeometry, x::Real, y::Real, z::Real)
    p = piece(g, x, y, z); d = depth_cm(g, x, y, z)
    area = p == :barrel ? 2π * (g.inner_cm + d) * cavity_length_cm(g) : π * outer_cm(g)^2
    volume = p == :barrel ? volume_barrel_cm3(g) : volume_disk_cm3(g)
    area / (volume * depth_density(g, d))
end

end # module
