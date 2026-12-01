# NAUSICAA working conventions

This repository develops reproducible ion and electron readout models for the
ITACA TPC, including detector transport, optical collection and electronics.
Establish the physics before implementing electronics.

## Detector configuration

The detector is defined by the eight cards under `config/detector/` (gas,
geometry, drift, voltages, el, sipm, ions, energy; index `itaca.toml`), with
design values only. A run is a card under `config/runs/` that names the
detector set, changes values only through `[overrides]`, and holds the run
parameters, the response-model cards and the stage settings. The production
scripts take run cards; each stage saves `resolved.toml` with the hashes of its
inputs beside its results. The default detector and its derived quantities are
in `notes/html/itaca_detector.html`, the scheme in
`notes/html/detector_configuration.html` (`make itaca-detector`). Cards under
`config/readout/` and `config/specs/runs/` are records of earlier productions.

- Ion drift velocity: 15.0 cm/s (user design input, 2026-11-16), so that one
  20 ms frame spans 3.0 mm and the itrack lattice is cubic. Productions read
  out before that date used 16.5 cm/s; their run cards carry it as an override.
  The track selection on that lattice (components at 5.5 mm, detached deposits,
  segments rejoined at 8 mm) is in `notes/html/event_analysis/track_selection.html`.
  The iItaca variant II_L1000_D500 uses 20.0 cm/s and 15 ms frames (user design
  input, 2026-11-17), as run-card overrides with the VH1 card
  `vh1_device_changes_cf20f_15ms.toml`; the resolver requires the VH1 frame to
  equal the ion bucket. The 15 ms readout matches the 20 ms one on the pilot
  events (`make vh1-frame-comparison`).
- Xe2+ means the molecular ion Xe_2^+, with charge +e, not atomic Xe^{2+}.
- Extend event readout to both carrier populations: a single-electron or
  double-electron ionisation track produces a trail of electrons and positive
  ions. Work to 2026-10-28 simulated the positive ions; electron drift to the
  anode is now part of the simulation scope. Trace the implemented electron
  diffusion laws and pure-Xe/Xe–He coefficient choices before implementation; preserve
  carrier and gas-model identity in configurations, caches and outputs.
  Electron readout operates at 15 bar; the Xe–He prescription represents 15% He
  (user design inputs). The production cards under config/specs/ select the
  operating conditions; config/electron_transport.toml records the earlier
  transport study. Cite diffusion formulas to papers or local derivations.
- Sample one event location along the 1.5 m TPC: ion and electron drift
  lengths are complementary, L and L_max-L. Sample each diffused carrier
  directly into its physical grid cell and longitudinal bucket; save sparse
  readout histories, seeds and provenance. Geometry, chamber length, lifetime,
  fields and time buckets are configurable. The current matched ELM production
  is specified below; earlier 10 mm electron pitch and E/P = 3 cards remain
  historical configurations. Store entry/exit electrode potentials in TOML.
  Route electrons geometrically to holes. Compute direct VUV collection
  acceptance analytically for the assumed electron path and sample that
  fraction. Save photons reaching each SiPM per time bucket. Apply SiPM PDE and
  electronics in a separate response stage. At 1 microsecond per mm the current
  0.25 mm electron bucket is 250 ns. SiPM PDE is TOML-configurable.
  These are user design inputs;
  record the adopted gas-dependent EL yield and optical boundary conditions.
- For EL variance, use the user's corrected approximate readings of Oliveira
  et al., Figure 6 (2026-11-04): J ≈ 0.030 at E/P = 2.0,
  J ≈ 0.015 at 2.5, and J ≈ 0.025 at 3.0 kV/cm/bar. The minimum
  is near E/P = 2.8, J ≈ 0.01. Use the same J prescription for both gases.
  Preserve historical J = 0.01 at E/P = 3 productions with their original cards;
  new comparison cards explicitly specify the corrected values.
- Use SI internally for transport, fields and electronics. Preserve particle-
  physics units in NEXUS event tables and hit DataFrames: positions in mm and
  deposited energy in MeV, with the original Float32 precision. Do not convert
  these tables to m or J. Convert explicitly at the interface to a calculation
  that requires SI. Show units in configuration keys, columns and figure axes.
- Implement the event reader and analysis in Julia. Keep HDF5 as the event-data
  storage format, including reduced hit tables; retain particle_id and hit_id.
- Event-analysis hit types use separate x_mm, y_mm and z_mm vectors. Coordinates,
  energy_MeV and time_ns use Float32; the same concrete EventHits type represents
  source and vertex-centred coordinates, labelled by CoordinateFrame. Identify
  hits by (event_id, particle_id, hit_id) within a sample. Use Float32 as the
  proposed numerical baseline and validate reduction errors against Float64
  references before finalising accumulators; the energy-resolution scale is
  0.5% at 2.5 MeV (12.5 keV).
- The reviewed MC fast-trigger API uses `MCEventInfo`, `MCParticle` and
  `MCEventHits`, with `energy_keV::Vector{Float32}` and no MC-time field.
  `read_mc_event` converts MeV to keV at input. Original HDF5 hit tables retain
  their MeV energies and G4 times. The earlier EventHits/read_event API remains
  available to existing transport callers. See notes/html/event_analysis/mc_fast_trigger.html.
- Store MC time, actual primary IDs and the common primary generation vertex in
  reduced HDF5 files. Keep hits in source coordinates through ion diffusion.
  Distinguish reconstruction A on pure MC, B after diffusion before pad
  discretisation, and C after diffusion and pad discretisation. Preserve and
  compare their components, backbones and decisions; A/B selections do not gate
  propagation to later stages. Interactive pad collection uses the exact
  retained carriers' ion-weighted x/y centre and minimum z as its grid
  reference, with one random transverse phase per event realisation. Extend
  the grid to cover all retained diffusion charge, including ions below
  reconstruction thresholds.
  Existing selected-event batch studies retain their recorded reference convention.
- Electronics track observables are ions per pixel per frame;
  time-integrated pixel charge belongs to energy analysis. Say "pixels with
  charge". Inclusive, event-mean and event-maximum pulse distributions use all
  positive pixel-frame cells. The n_min cut applies only to the minimum histogram:
  compute the true event minimum over all positive cells, then include the event
  only if that minimum > n_min. This display selection causes no charge loss.
  Current pixel-charge cards set n_min = 0, so all four distributions have no
  charge cut and the minimum histogram includes every event with pulses.
- Response mean/max comparisons select positive input channel–bucket cells and
  use the same cells at every response stage. Keep signed reconstructed values
  and apply no amplitude or signal-to-noise cut. Each event contributes one
  mean and one maximum.
- Production provenance: shared v2 primary ledgers hash the dedicated sampling,
  seed and ordered-hit-reading code; both arms verify that identity. Preserve RNG
  streams and historical ledgers when migrating; replay-verify counts, checksums
  and drift placement. CSA production verifies the actual deck/model/kernel
  against acquired calibration hashes. Report regeneration uses saved cards.
  See docs/reviews/provenance_fixes_2026-11-06.md.
- The active readout replays source hits and deterministic diffusion seeds when
  pitch or bucket width changes; it does not save individual carrier coordinates.
  Histogram cell centres are valid for display and historical comparison, not
  physical pad/time assignment. Version new HDF5 readout schemas and retain compact
  binned regression fixtures and provenance for audit. Record source contents, cards, seeds and code hashes
  so the sampled realization is reproducible.
- General analysis workflow: Julia performs physical calculations, data analysis
  and reduction, and saves numerical results and provenance to HDF5. Python
  reads these results to produce final figures, tables and LaTeX macros without
  repeating the physical calculations. Presentation can be regenerated without
  rerunning the analysis; provide a command to run the complete pipeline too.
- Software documentation and computational reports use HTML with indexes. Keep
  design/interface pages in notes/html/ and new readout run reports beside
  their numerical outputs under results/readout/. LaTeX is for physics notes.
  Generate plotted summaries from saved numerical results. Include relevant
  numerics (entries, mean, standard deviation, median, bias or RMS residual)
  inside plots, with units and selections stated.
- Use plain terminology in readout documentation: event number, itrack, etrack,
  ion/photon vectors, ADC counts and reconstructed signal vectors. Avoid
  "charge draws", "shared realisation" and "detector branches" in explanations.
  Run labels include both ion and EL pitch. See notes/html/readout_plan.html.
- Change physical design parameters only with explicit user approval. Preserve
  established manuscript/card values when porting material; if discussion
  conflicts with them, ask before treating it as an approved revision.
- When requirements, physical assumptions or analysis choices are unclear,
  consult the user before proceeding with the uncertain part of the work.
- Ask, do not assume. When a new configuration needs a geometry, material,
  boundary or parameter the user has not given, ask before carrying one over
  from another detector or card. Writing the assumption in a card or summary
  does not replace asking.
- Evaluate user-proposed methods on their merits. Offer a better alternative
  when one comes to mind, with its rationale; otherwise explain why the
  proposal works. Do not agree by default or invent complexity merely to
  offer an alternative.
- For event-analysis development, trace the loaded Petit implementation and
  its callers before proposing types or algorithms. Present existing behaviour,
  types/interfaces and the justified adaptation in the HTML review guide first.
  Review those prerequisites together before implementing the next interfaces.
- The ion collection potentials remain 8/3/0 kV (TPC-facing IFG face,
  pad-facing IFG face, pads), as in the itaca3 manuscript: 5 kV across
  the 10 mm IFG and 3 kV across the 5 mm pad gap. The explicitly approved
  new operating-note default is 300 V/cm in the drift region at 15 bar
  (20 V/cm/bar); historical production cards retain their recorded fields.
- Physical electric fields and weighting fields are different boundary-value
  problems. Fixed geometry weighting potentials do not depend on applied bias.
- State boundary conditions and approximations alongside every numerical result.
  The central square pad in a grounded plane is a benchmark, not a solved IFG.
- Preserve total signal charge: integral I dt = q Delta(phi_w). Do not append a
  second collection impulse. Do not silently renormalize finite-path integrals.
- A 10 cm straight track along drift is an extreme test, not the event ensemble.
- Keep event-analysis calculations in src/event_analysis and signal formation
  and electronics in src/ion_signal; scripts reproduce HDF5 analysis results
  and the Python presentation step. Existing Python/JSON benchmarks
  remain available; the Julia-to-HDF5-to-Python workflow applies to new analyses.
  LaTeX includes generated values rather than copies.
- Use meaningful numerical/physical tests: independent quadrature, boundary
  conditions, charge conservation, scaling and convergence.
- Run `make test physics` with a Python >=3.11 environment containing the pinned
  scientific dependencies. Run `make note` to compile the PDF with latexmk.
- Correct clear typos automatically. Keep prose edits small and show wording
  changes for review; preserve the author's voice and avoid substantial
  reformulation unless explicitly requested.
- Documentation should follow the reviewed example in
  `notes/html/event_analysis/mc_fast_trigger.html`. Use clear, concise language,
  concrete names and short items. Group data types together in a logical order;
  define types before functions that use them. Show signatures and state briefly
  what each function does. Explain processing as numbered steps, including what
  is read, calculated and saved.
- Also follow `notes/html/event_analysis/sim_detector_response.html`: short
  numbered processing steps, explicit physical names and units, and brief
  comments for generic types. Do not repeat what a field name or earlier rule
  already explains. Document event selections and distance definitions directly
  in plot titles. Preserve reviewed wording when extending a page.
- The reviewed detector-response plan acquires whole channels overlapping the
  event frame. Record and discard diffusion signal reaching unacquired channels;
  retain signal throughout acquired channels within the acquisition interval.
  Itrack and etrack share event t0, with ion times in ms and electron times in us.
  New detector-response defaults use an electron lifetime of 30 ms, configurable
  by TOML; historical productions retain their recorded lifetime.
  Production passes event vectors in memory through detector response,
  electronics, reconstruction and zero suppression. Write RI/PE vectors after
  zero suppression; intermediate vectors are optional for validation events.
  The MC fast-trigger frame is built from primary-electron hits and all their
  electron descendants whose mother chain contains no gamma. Use
  `main_track_box`, then the configured margin (currently 20 mm per side).
  Gamma-produced tracks remain separate for the veto. Never frame only the
  direct primary hits: delta electrons are part of the main track.
  The framed bb0nu detector study uses 3 mm TopMetal pitch / 20 ms (3 mm Z),
  with 4 mm SiPM pitch / 250 ns. Electron displays sum 20 buckets into 3 mm Z.
  For production, rebin reconstructed PE by 20 before zero suppression and
  writing; keep the fine sampling through SiPM/ASIC simulation and correction.
- Avoid jargon, anecdotes, implementation history, defensive wording, unsolicited
  contrasts, tautologies and repeated definitions. Keep run-specific results in
  result reports and future tasks in the review index. Include details only when
  they help understand the types, functions or calculation. Preserve the user's
  edited wording and format when updating documentation.
- For LaTeX changes, compile and check the build log, but do not visually
  inspect the PDF unless the user explicitly requests it.
- Bound production file copies and temporary publication files. Use the shared
  `GuardedFiles` helper instead of `Base.cp` for production copies: bounded writes,
  exact size/SHA-256 verification, at most 10% growth for publication metadata,
  free-space checks with a 1 GiB reserve, atomic rename and cleanup on failure.
  For generated datasets, derive an explicit byte budget from the output schema;
  input-file size is not a valid universal bound. Investigate unexpected growth
  immediately. See docs/reviews/file_copy_failure_2026-11-08.md.
- Keep scratch files in work/.
- Archive of 2026-11-17 (`docs/reviews/storage_archive_2026-11-17.md`):
  `results/simulations/production_pilot` and `results/elm_matched_production`
  (including the training study of the nonlinear CSA calibration) moved from the
  Mac to `/data/jjgomez/NAUSICAA-mac-archive/` on Hyperion; hybrid and iItaca
  Geant4 files moved from `/scratch` to `/data`. `/data` is read-only on
  compute nodes.
- Storage cleanup records live in `docs/reviews/storage_cleanup_2026-11-08.md`
  and `results/storage_cleanup/2026-11-08/`. Retired corrected responses resolve
  through checksum-verified `.canonical.toml` receipts to published files;
  original and published hashes remain distinct. Keep these receipts with the
  retained outputs. Legacy binned replay fixtures are in
  `results/validation/direct_replay_fixture/`. Use `work/julia-depot` for the
  active local Julia depot.
- The subsequent historical retirement is recorded in
  `docs/reviews/historical_retirement_2026-11-08.md`. Earlier bb0nu realization
  `c25084b9…` retains detector inputs and summaries; its large electronics outputs
  were retired. Selected historical SPICE case folders remain alongside their
  cards and summaries. The active nonlinear calibration's training and validation
  directories remain intact. `response-overview.toml` describes retired inputs;
  use `make response-overview-present` for its saved plots and
  `make response-viewer` for the current matched production.
- Cite primary sources in notes/physics/references.bib. Record user-provided
  revisions as design inputs, not as published measurements.
- Cite physics formulas to primary papers or documented local derivations,
  and point to our implementation when describing the calculation used.
  Petit establishes implementation lineage, not physical provenance.
- When the user says "commit", include the completed work in the current flow.
  Inspect staged, unstaged and untracked files; commit relevant code, tests,
  TOML, TeX, notes, documentation, papers and generated report artifacts.
  Check sizes and file types before staging. Keep large datasets and binary
  simulation outputs outside Git, and leave unrelated work untouched. Ask the
  user if the boundary of the current work is unclear. Never configure or use
  Git LFS without the user's explicit approval.
- Track and commit changes under papers/, including PDFs, with the relevant
  work. Check each file's size; ask before committing a paper larger than 20 MB
  rather than silently omitting it.
- Do not change the existing remote or publish/push without a user request.

## Current production and active development (2026-11-08)

- Read docs/elm_matched_production.md and its linked cards/manifests for the
  completed 8,000-event bb0nu production: ions at 4 mm pitch / 40 ms, Xe–15% He
  photons at 4 mm pitch / 250 ns. One shared realization places ion drift
  uniformly in 5–145 cm of the 150 cm chamber, with complementary electron
  drift. Shared primary-pair counts and checksums are preserved across arms.
  Electron attachment uses the configured lifetime (currently 15 ms); ions
  receive no electron-attachment loss. These are configurable design inputs.
- Matched 8,000-event ion productions at 3 mm / 30 ms and 2 mm / 20 ms are also
  complete, preserving the same primary pairs and 5–145 cm drift placement.
  See docs/matched_ion_csa_pitch_scan.md. The 2 mm publication was recovered
  using guarded copies after a confirmed Julia 1.12.6 sendfile-counter overflow;
  its numerical results were preserved.
- The current ELM has 2.5 mm diameter holes/guides, 5 mm EL depth, E/P = 2
  kV/cm/bar at 15 bar, and 0.5 mm radial xenon gaps around the guides. The
  optical model includes analytical hole acceptance, TPB conversion 0.65,
  forward fraction 0.5 and the documented meridional guide capture. See
  docs/elm.tex and config/specs/detector/electrons/elm_4mm_250ns_ep2_shared.toml.
  Photons saved at the SiPM are blue after TPB in this configuration; preserve
  the photon-band metadata. The SiPM uses the statistical recovery model,
  with PDE 0.32 and provisional 12.5 ns recovery in the current setup.
- The current matched run is bb0nu / Xe–He only. Earlier pure-Xe, electron
  background, 2/3 mm and other optical configurations remain separate runs.
  Historical handoff instructions describe their original tasks; consult the
  current manifest before selecting a production input or claiming completion.
- The CSA nonlinear development keeps the existing 0.63 V guard and 0.5 ENC
  validation target. New production defaults to `hybrid_nonlinear`: use the
  calibrated stateful model when the predicted minimum output falls BELOW the
  guard. Run cards select `mode = "production"` (default for new runs) or
  `mode = "validation"`. Production reuses the validated calibration and runs
  SPICE only for histories outside its domain. Validation additionally runs
  SPICE controls and solver-refinement histories. Keep the inexpensive
  provenance, charge, storage and noise consistency checks in both modes.
  `response_model = "hybrid_spice"` with validation mode selects the reference.
  Saved-study registration preserves its recorded mode. The calibration uses
  disjoint events for fitting and validation; 20/30/40 ms histories and a
  100-event 4 mm production pilot passed. See docs/ion_csa_nonlinear_model.html
  and latex_generated/ion_readout/ion_csa_nonlinear/index.html. Changes to the
  circuit or calibrated input-current prescription require revalidation.
- Production-viewer geometry uses source x/y/z in mm, inverting the saved
  electron bucket direction. Both arms start with shared ranges 25% larger
  than their combined occupied extent; zoom and rotation remain independent.
- Canonical LTspice locations, local simulator configuration and historical
  path resolution are documented in docs/ltspice_setup.md. Generated HDF5,
  PWL and compressed waveform CSV files under results/ltspice/ remain local
  and untracked. Logs and build auxiliaries are excluded. Portable release
  inputs under LTSpice/releases/ remain tracked. Do not delete local numerical
  histories when applying Git exclusions; they are calibration evidence.
- The current publication manuscript is manuscripts/itaca3/itaca3.tex (EPJC).
  The user also maintains the earlier notes/physics/nausica.tex draft. Preserve
  author edits and distinguish paper text from generated numerical reports.

## Related ITACA sources

- Keep `/Users/jjgomezcadenas/Papers/itaca/` as the local source directory for
  future reuse of manuscript material, figures and available data.
- Main manuscript: `itacaRevisited.tex`; its active sections are in `srcx/`.
- Shared notation: `pool/NextDefs.tex`; packages: `pool/NextLatexPackagesBase.tex`;
  bibliography: `pool/NextRefs.bib`. A selected, self-contained notation subset
  is imported into `notes/physics/itaca_defs.tex` and loaded by `nausica.tex`.
- Figures: `img/`, `det/`, `gxe/`, `trks/`, and `fig2/`; editable detector and
  MARS diagrams: `tikz/` and `mars/`. Check the active manuscript's references
  to identify the intended version of an asset.
- Consult this directory when figures or data are needed; verify provenance and
  whether underlying numerical data exist before treating a plot as a dataset.
  Copy selected assets into this repository when used so builds stay portable.
- Older ITACA operating values do not supersede the revised NAUSICAA design
  inputs in `config/detector.toml`.

## Framed electronics production (2026-11-13)

- Use the existing linear and nonlinear CSA models for the framed ADC workflow.
  Do not launch SPICE automatically during production. Record pads whose peak
  current exceeds the calibration sample maximum; this flag alone does not
  reject an event or force SPICE. Stop and report if the nonlinear voltage
  leaves its tabulated range.
- Extending and validating the nonlinear model for extreme currents is pending
  work, documented in `notes/html/pending_work.html`. SPICE may be used in that
  separate calibration study. Historical response cards retain their original
  policies.

## Framed SiPM initial recovery (2026-11-14)

- New framed runs start SiPM microcells fully recovered: `R = S = M`, with no
  initial random draws. Dark avalanches and recovery continue from the first
  bucket. This is an explicitly approved approximation.
- The active card is `elm_pitch4mm_3015ps_tau12p5ns_recovered.toml`; it selects
  `initial_state = "fully_recovered"` and `statistical_substeps = 64`. The sparse
  trigger limit remains 16. Preserve historical cards and their
  `stationary_dark` setting. Card readers default missing historical settings
  to `stationary_dark`.

## iItaca detector (2026-11-17, branch `iItaca`)

- iItaca (ITACAi, II) is the ion-reading detector in pure xenon. It has its own
  cards, module, scripts and results, apart from the hybrid ITACA detector:
  `config/iitaca/`, `src/iitaca/`, `scripts/iitaca/`, `tests/iitaca/`,
  `results/iitaca/`. The track selection and track features are in
  `src/track_selection/TrackSelection.jl`, shared by both chains: change them
  there, and keep `tests/track_selection` reproducing the saved feature tables.
  The validated modules (ion transport, fast trigger, VH1,
  reconstruction, hits, tracks) are used as they are; do not add iItaca
  switches to the hybrid drivers or cards.
- The electron side is not simulated. The fast trigger and frame are emulated
  from the Monte Carlo; the event energy is the Geant4 energy deposited inside
  the frame, smeared with the resolution of `config/iitaca/energy.toml`.
- Every physical number is in a card. The set is `config/iitaca/iitaca.toml`
  (gas, geometry, drift, voltages, ions, energy, el, trigger, tracks, generation); a variant under
  `config/iitaca/variants/` and a run card change values only through
  overrides. Values under a `[documentation]` table (potentials, gaps, EL
  module, SiPMs, electron diffusion) are not read by the simulation, which
  receives `IItaca.simulation_inputs` only; they generate the detector page.
  `IItaca.resolve_detector` checks the result (velocity x frame =
  Z cell, VH1 frame = detector frame). Variants: II_L1000_D500 (default; 1.0 m,
  500 V/cm, 20.0 cm/s, 15 ms) and II_L1500_D350 (1.5 m, 350 V/cm, 15.0 cm/s,
  20 ms); the velocities are user design inputs.
- `scripts/iitaca/run_iitaca_batch.jl` reads one batch and writes
  `results/iitaca/<run_label>/batches/<tag>/hits.h5` (schema `iitaca.hits.v1`):
  trigger, emulated energy, ion transport, VH1, hits, in one pass. It uses the
  per-event random streams of the ITACA production, so with the ITACA ion
  settings as overrides it reproduces the ITACA itrack hits bit for bit
  (`tests/iitaca/test_iitaca_equivalence.jl`); keep that test passing when
  touching either chain. Chain and file format: `notes/html/iitaca/simulation.html`.
- Analysis of a run, from the hit files: `prepare_iitaca_features.jl` (ROI cut,
  track selection and track features per batch), `prepare_iitaca_statistics.jl`
  (cut flow and joined table), `prepare_iitaca_comparison.jl` (signal against
  backgrounds, cut on E2), each with its Python page; `make iitaca-statistics`
  and `make iitaca-comparison`. Described in `notes/html/iitaca/analysis.html`.
- `make iitaca-detector` regenerates `notes/html/iitaca_detector.html` from the
  cards; `make test-iitaca` runs the tests. All iItaca documentation and
  results are reached from `notes/html/iitaca/index.html`; results obtained
  with the hybrid detector stay in the main index.
