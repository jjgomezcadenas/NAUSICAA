#!/usr/bin/env python3
"""Page of the radiogenic background of eITACA with ELCC readout (prepare_elcc_background_rates.jl).

  python scripts/background/present_elcc_background_rates.py [results/background/IE_L1500_ELCC]

Reads rates.h5 and writes index.html in the same folder: activities and
masses of the copper and the plastics, window fractions, efficiencies after
the window, and the background per year and per tonne of Xe-136 and year, by
source, with the NEXT-HD components for comparison. For the symmetric
detector it also reads the rates of the other ROIs (roi_*/rates.h5 beside
it) and of the half detector (results/background/IE_L1500_ELCC/rates.h5), if
present. Nothing is recalculated.
"""
import sys
from pathlib import Path
import h5py
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'iitaca'))
from present_iitaca_detector import STYLE, table, text

ROOT = Path(__file__).resolve().parents[2]
ISO = (('bi214', '²¹⁴Bi'), ('tl208', '²⁰⁸Tl'))
LABEL = {'ics': 'Copper shield, 20 cm', 'barrel_fibres': 'Barrel, fibres 1 mm', 'barrel_layer': 'Barrel, PTFE 5 mm', 'anode_layer': 'ELCC, PTFE 5 mm',
         'anode_sheets': 'ELCC, Kapton sheets', 'cathode_mesh': 'Cathode mesh'}
PARENTS = {'ics': '238U 1.28 ± 0.09; 232Th 1.22 ± 0.04 (NEXT-HD)', 'barrel_fibres': '226Ra 42; 228Th 58 (GERDA Phase II, BCF-91A, ICPMS)',
           'barrel_layer': '238U &lt; 5 (limit as value); 232Th 0.103 ± 0.012 (NEXT-HD)', 'anode_layer': '238U &lt; 5 (limit as value); 232Th 0.103 ± 0.012 (NEXT-HD)',
           'anode_sheets': '238U 110 ± 50; 232Th 81 ± 15 (NEXT-HD)', 'cathode_mesh': '²¹⁴Bi 1000, ²⁰⁸Tl 400 (design input)'}


def pm(x, e, n=2):
    return f'{x:.{n}g} ± {e:.{max(n - 1, 1)}g}'


def pct(x, e):
    return f'{100 * x:.2f} ± {100 * e:.2f} %'


def read(g):
    return {n: (text(g[n][()]) if g[n].dtype.kind in 'SO' else g[n][()]) if isinstance(g[n], h5py.Dataset) else read(g[n]) for n in g}


def load(path):
    with h5py.File(path) as f:
        return read(f)


def per_t(d, keys, k=None):
    """Events per tonne of Xe-136 and year of some sources, at the headline point or at working point k."""
    S = d['sources']; m = d['xe136_mass_kg'] / 1000
    v = (lambda s, iso: S[s][iso]['events_per_year']) if k is None else (lambda s, iso: S[s][iso]['working_points']['events_per_year'][k])
    return sum(v(s, iso) for s in keys for iso, _ in ISO) / m


def roi_section(out, d):
    """The ROIs of the symmetric detector side by side, at each working point."""
    base = out if 'roi_keV' not in d else out.parent
    runs = [('One FWHM around Qββ, 2452.0–2463.6 keV', base / 'rates.h5')] + \
           [(f"{text(load(p)['roi'])}", p) for p in sorted(base.glob('roi_*/rates.h5'))]
    runs = [(lab, load(p)) for lab, p in runs if p.exists()]
    if len(runs) < 2:
        return ''
    rows = []
    for lab, r in runs:
        W = r['working_points']; src = [text(x) for x in r['source_keys']]
        for k, t in enumerate(W['target_signal_efficiency']):
            bi = sum(r['sources'][s]['bi214']['working_points']['events_per_year'][k] for s in src) / (r['xe136_mass_kg'] / 1000)
            tl = sum(r['sources'][s]['tl208']['working_points']['events_per_year'][k] for s in src) / (r['xe136_mass_kg'] / 1000)
            rows.append([lab if k == 0 else '', f'{100 * t:.0f} %', f"{100 * W['signal_efficiency'][k]:.1f} %", f'{bi:.3g}', f'{tl:.3g}',
                         pm(W['total_events_per_tonne_xe136_year'][k], W['total_events_per_tonne_xe136_year_error'][k]), f"{per_t(r, ['ics'], k):.3g}"])
    return ('<section class="panel"><h2>ROI</h2>' +
            table(['ROI', 'Network target', 'Signal efficiency (total)', '²¹⁴Bi (/ t ¹³⁶Xe yr)', '²⁰⁸Tl (/ t ¹³⁶Xe yr)', 'Total (/ t ¹³⁶Xe yr)', 'Copper (/ t ¹³⁶Xe yr)'], rows) +
            '<p>Both ROIs cut the smeared event energy (0.472 % FWHM at Qββ). The ROI of NEXT-HD lies above the 2447.7 keV line of ²¹⁴Bi and keeps the same signal: '
            'it removes about half of the ²¹⁴Bi and, being wider (17 keV against 11.6 keV), adds about a fifth to the ²⁰⁸Tl. The window fractions and the network acceptance do not '
            'depend on the ROI (the network is applied to the events with 2420–2470 keV of true energy); only the track-selected events in the ROI are counted again, from the eITACA statistics tables.</p></section>')


def copper_per_area(rates_path):
    """Copper window events per year (one entering gamma) per square metre of inner copper surface, by piece, and the surface per tonne of Xe-136."""
    import numpy as np
    r = load(rates_path); folder = Path(rates_path).parent / 'pilot'; out = {}
    for iso, _ in ISO:
        with h5py.File(folder / iso / 'window.h5') as f:
            g = {k: f['geometry'][k][()] for k in f['geometry']}; e = f['events']
            w, c, p = e['weight'][()], e['class'][()], e['piece'][()]
            n = f['generated_decays'][()]; dec = f['source/decays_per_year'][()]
        R = g['inner_cm'] / 100; L = (g['zmax_cm'] - g['zmin_cm']) / 100
        area = {1: 2 * np.pi * R * L, 2: np.pi * R ** 2, 3: np.pi * R ** 2}
        out[iso] = {k: dec * w[(c == 1) & (p == k)].sum() / n / area[k] for k in (1, 2, 3)}
        out['surface_per_t'] = sum(area.values()) / (r['xe136_mass_kg'] / 1000)
    return out


def half_section(d):
    """The half detector beside the whole one: copper per tonne and the containment of the gammas."""
    p = ROOT / 'results/background/IE_L1500_ELCC/rates.h5'
    if not d.get('symmetric', False) or 'roi_keV' in d or not p.exists():
        return ''
    h = load(p)
    a, b = copper_per_area(p), copper_per_area(ROOT / 'results/background/IE_SYM_ELCC/rates.h5')
    ratios = [b[iso][k] / a[iso][k] for iso, _ in ISO for k in (1, 2, 3)]
    prow = [[piece] + [f"{a[iso][k]:.2f} → {b[iso][k]:.2f}" for iso, _ in ISO]
            for k, piece in ((1, 'barrel'), (2, 'disk at z &lt; 0'), (3, 'disk at z &gt; L'))]
    rows = [['Half detector, anode to cathode (IE_L1500_ELCC)', f"{h['xe136_mass_kg'] / 1000:.2f}", f"{per_t(h, ['ics']):.3g}", f"{h['total']['events_per_tonne_xe136_year']:.3g}"],
            ['Whole symmetric detector (this page)', f"{d['xe136_mass_kg'] / 1000:.2f}", f"{per_t(d, ['ics']):.3g}", f"{d['total']['events_per_tonne_xe136_year']:.3g}"]]
    return ('<section class="panel"><h2>Half and whole detector</h2>' +
            table(['Geometry', '¹³⁶Xe (t)', 'Copper (/ t ¹³⁶Xe yr), network 80 %', 'Total (/ t ¹³⁶Xe yr), network 80 %'], rows) +
            table(['Copper piece', '²¹⁴Bi window events / yr / m², half → whole', '²⁰⁸Tl window events / yr / m², half → whole'], prow) +
            f'<p>The half detector closed the cathode end with a copper disk behind 10 cm of xenon, which the symmetric detector does not have. Removing it lowers the copper '
            f"surface per tonne of ¹³⁶Xe ({a['surface_per_t']:.1f} to {b['surface_per_t']:.1f} m²/t), but the copper background per tonne rises: each square metre of copper gives "
            f'{min(ratios):.1f} to {max(ratios):.1f} times more window events (one entering gamma) when the gas is 3 m long instead of 1.5 m, on the barrel and on both end disks. A 2.5 MeV gamma has an attenuation length of about 3 m in this gas, so the '
            'probability of depositing its full energy grows with the size of the detector. The copper background therefore does not scale with the copper surface per tonne.</p></section>')


def main(folder):
    out = Path(folder)
    d = load(out / 'rates.h5')
    src = [text(s) for s in d['source_keys']]; m136 = d['xe136_mass_kg']; mxe = d['xenon_mass_kg']; S = d['sources']; ref = d['reference']['next_hd']
    ref.setdefault('signal_efficiency', 0.246)                    # NEXT-HD Table 4; not stored in v1 files

    activities = table(['Source', 'Material', 'Mass (kg)', 'Parent activities (µBq/kg)', '²¹⁴Bi (µBq/kg)', '²⁰⁸Tl (µBq/kg)', '²¹⁴Bi decays/yr', '²⁰⁸Tl decays/yr'],
                       [[LABEL[s], S[s]['bi214']['material'], f"{S[s]['bi214']['mass_kg']:.4g}", PARENTS[s],
                         f"{1e6 * S[s]['bi214']['specific_activity_Bq_kg']:.3g}", f"{1e6 * S[s]['tl208']['specific_activity_Bq_kg']:.3g}",
                         f"{S[s]['bi214']['decays_per_year']:.3g}", f"{S[s]['tl208']['decays_per_year']:.3g}"] for s in src])
    wrows = []
    for s in src:
        for iso, name in ISO:
            w = S[s][iso]['window']; cl = [text(c) for c in w['classes']]; i1, im = cl.index('gamma'), cl.index('multiple')
            wrows.append([LABEL[s], name, f"{w['generated_decays']:.0e}", int(w['saved_events']), f"{w['fraction'][i1]:.3g} ± {w['fraction_error'][i1]:.2g} ({w['counts'][i1]})",
                          f"{w['fraction'][im]:.2g} ({w['counts'][im]})", f"{w['events_per_year']:.3g}"])
    window = table(['Source', 'Isotope', 'Decays', 'Saved in the window', 'One entering gamma, f_w (events)', 'Several entering particles, rejected (events)', 'Events/yr in the window, one gamma'], wrows)
    eff = table(['Isotope', 'Saved window events', 'Track-selected in the ROI', 'ε_track', 'ε_net at 80 % signal', 'Source'],
                [[name, int(d['selection'][iso]['saved_window_events']), int(d['selection'][iso]['track_selected_roi']),
                  pct(d['selection'][iso]['eps_track'], d['selection'][iso]['eps_track_error']), pct(d['selection'][iso]['eps_net'], d['selection'][iso]['eps_net_error']),
                  d['selection'][iso]['note']] for iso, name in ISO])
    brows = []
    for s in src:
        y = sum(S[s][iso]['events_per_year'] for iso, _ in ISO)
        brows.append([LABEL[s]] + [pm(S[s][iso]['events_per_year'], S[s][iso]['events_per_year_error']) for iso, _ in ISO] + [f'{y:.3g}', f'{1000 * y / m136:.3g}'])
    T = d['total']
    brows.append(['<b>Total</b>', '', '', f"<b>{pm(T['events_per_year'], T['events_per_year_error'])}</b>", f"<b>{pm(T['events_per_tonne_xe136_year'], T['events_per_tonne_xe136_year_error'])}</b>"])
    background = table(['Source', '²¹⁴Bi (events/yr)', '²⁰⁸Tl (events/yr)', 'Total (events/yr)', 'Total (events / t ¹³⁶Xe yr)'], brows)
    kc = None; at = 'network 80 %'
    if 'working_points' in d:                                    # the working point with the signal efficiency of NEXT-HD
        W = d['working_points']; kc = int(abs(W['signal_efficiency'] - ref['signal_efficiency']).argmin())
        at = f"network {100 * W['target_signal_efficiency'][kc]:.0f} %, signal {100 * W['signal_efficiency'][kc]:.1f} %"
    per_t = lambda keys: globals()['per_t'](d, keys, kc)
    tot_c = per_t(src)
    comparison = table(['Component', f'This detector, {at} (events / t ¹³⁶Xe yr)', f"NEXT-HD, signal {100 * ref['signal_efficiency']:.1f} % (events / t ¹³⁶Xe yr)"],
                       [['Copper shield', f"{per_t(['ics']):.3g}", f"{ref['inner_shielding']:.3g} (inner shielding, 12 cm)"],
                        ['Barrel (fibres and PTFE)', f"{per_t([k for k in ('barrel_fibres', 'barrel_layer') if k in src]):.3g}", f"{ref['field_cage']:.3g} (field cage)"],
                        ['ELCC (PTFE and Kapton)', f"{per_t(['anode_layer', 'anode_sheets']):.3g}", f"{ref['readout_planes']:.3g} (readout planes, Kapton)"]] +
                       ([['Cathode mesh', f"{per_t(['cathode_mesh']):.3g}", '—']] if 'cathode_mesh' in src else []) + [
                        ['<b>Simulated sources</b>', f"<b>{tot_c:.3g}</b>", f"<b>{ref['inner_shielding'] + ref['field_cage'] + ref['readout_planes']:.3g}</b>"],
                        ['Radon (cathode), ¹³⁷Xe (LNGS / SNOLAB)', 'not simulated', f"{ref['radon_cathode']:.3g}; {ref['xe137_lngs']:.3g} / {ref['xe137_snolab']:.2g}"],
                        ['Total of NEXT-HD (radiogenic +20 %, ¹³⁷Xe at LNGS)', '', f"{ref['total']:.3g}"]])
    points = ''
    if 'working_points' in d:
        W = d['working_points']; t = W['target_signal_efficiency']
        rows = [[f"{100 * t[k]:.0f} %", f"{100 * W['signal_efficiency'][k]:.1f} %", f"{100 * W['eps_net'][k]:.2f} ± {100 * W['eps_net_error'][k]:.2f} %",
                 pm(W['total_events_per_year'][k], W['total_events_per_year_error'][k]),
                 pm(W['total_events_per_tonne_xe136_year'][k], W['total_events_per_tonne_xe136_year_error'][k])] +
                [f"{1000 * sum(S[s][iso]['working_points']['events_per_year'][k] for iso, _ in ISO) / m136:.3g}" for s in src] for k in range(len(t))]
        rows.append(['NEXT-HD', f"{100 * ref['signal_efficiency']:.1f} %", '', '', f"{ref['inner_shielding'] + ref['field_cage'] + ref['readout_planes']:.3g} (same sources)"] + [''] * len(src))
        points = ('<section class="panel"><h2>Working points of the network</h2>' +
                  table(['Network target', 'Signal efficiency (total)', 'ε_net, window events', 'Total (events/yr)', 'Total (events / t ¹³⁶Xe yr)'] + [f'{LABEL[s]} (/ t ¹³⁶Xe yr)' for s in src], rows) +
                  '<p>Signal efficiency: bb0nu events track-selected in the ROI per generated event, times the network target. The background scales with ε_net, the network acceptance of the 214Bi and 208Tl window events (pooled). NEXT-HD reports one working point.</p></section>')
    if d.get('symmetric', False):
        what = (f"The whole symmetric detector, two drift regions of {d['variant']} about the cathode: gas of radius 2.0 m and length {d['gas_length_cm'] / 100:.1f} m, "
                f"Xe–15.8 % He at 16 bar, {mxe / 1000:.2f} t of xenon, {m136 / 1000:.2f} t of ¹³⁶Xe. On the barrel, from the gas outward: 1 cm of xenon, 1 mm of fibres, 5 mm of PTFE; "
                "at each end the ELCC: a Kapton sheet, 5 mm of PTFE and a Kapton sheet; the cathode mesh (stainless steel, 100 µm wires at 5 mm, as a 3.1 µm disk) at the centre; "
                "20 cm of copper on the barrel and both ends.")
    else:
        what = (f"Half of a symmetric detector, anode to cathode, at the size of {d['variant']}: fiducial gas of radius 2.0 m and length 1.5 m, Xe–15.8 % He at 16 bar, "
                f"{mxe / 1000:.2f} t of xenon, {m136 / 1000:.2f} t of ¹³⁶Xe. Around the gas: 5 mm of PTFE on the barrel; on the anode the ELCC, a Kapton sheet, 5 mm of PTFE and a Kapton sheet; "
                "20 cm of copper on every face, including a disk behind a 10 cm cathode buffer.")
    up = '../' * len(out.resolve().relative_to(ROOT).parts)
    page = f'''<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>Radiogenic background · eITACA ELCC</title><style>{STYLE}</style></head><body><header><a href="{up}notes/html/index.html">Documentation index</a> · <a href="{up}notes/html/background/index.html">Method</a> · <a href="{up}results/background/index.html">Copper shield, iItaca and eITACA</a> · <a href="{up}notes/html/eitaca/index.html">eITACA</a><h1>²¹⁴Bi and ²⁰⁸Tl in the ROI · eITACA with ELCC readout · {d['name']}</h1><p>{what} Decays generated in each source, followed through the materials and the gas; events in the 2420–2490 keV window, the track selection, the network (80 % signal unless stated) and the ROI ({d['roi']}). Events with a beta or several particles entering the gas are not counted.</p></header><main>
<section class="panel"><h2>Radioactivity budget</h2><p>Copper, PTFE and Kapton: NEXT-HD (arXiv:2005.06467, Table 1), which gives the parents; fibres: GERDA Phase II (arXiv:1711.01452, Table 10). ²¹⁴Bi = ²³⁸U (²²⁶Ra) and ²⁰⁸Tl = 0.3594 × ²³²Th (²²⁸Th), the branching fraction of ²¹²Bi to ²⁰⁸Tl. Kapton: 0.413 kg/m² per sheet (NEXT-HD, Figure 8).</p>{activities}</section>
<section class="panel"><h2>Window</h2><p>Fraction of the decays with 2420–2490 keV deposited in the fiducial gas, by the particles that entered the gas. Copper: depth sampled as e<sup>−z/2.9 cm</sup> and weighted to the uniform distribution; plastics: uniform in the volume, weight one. Events with several entering particles leave two separate deposits and are rejected.</p>{window}</section>
<section class="panel"><h2>After the window</h2><p>Per saved window event of the eITACA gamma productions: the track selection in the ROI, then the network at 80 % signal. The topology of a window event does not depend on the material the gamma came from, so the same efficiencies apply to every source.</p>{eff}</section>
<section class="panel"><h2>Background</h2>{background}<p>Errors: window fraction, track selection and network in quadrature per source; the total adds the window errors in quadrature and the shared efficiency errors linearly. The specific activities carry no error; the rates scale with them. Per tonne of xenon: {pm(T['events_per_tonne_xe_year'], T['events_per_tonne_xe_year_error'])} events / t yr.</p></section>
{points}{roi_section(out, d) if d.get('symmetric', False) else ''}{half_section(d)}<section class="panel"><h2>NEXT-HD</h2>{comparison}<p>NEXT-HD: Ø 2.6 m × 2.6 m, symmetric, pure xenon at 15 bar, 1109 kg of ¹³⁶Xe, 12 cm of copper (38.3 t); ROI 2454–2471 keV at 0.5 % FWHM, fiducial cut of 2 cm, one track and two blobs above 400 keV, signal efficiency 24.6 %. Here the ROI is {d['roi']}, with 0.472 % FWHM at Qββ.</p></section>
<section class="panel"><h2>Files</h2><p><code>results/background/{d['name']}/rates.h5</code> (prepare_elcc_background_rates.jl) from the window tables <code>results/background/{d['name']}/pilot/[&lt;source&gt;/]&lt;isotope&gt;/window.h5</code> (prepare_ics_window.jl), the card <code>{d['card_path']}</code> and the eITACA results <code>{d['efficiency_file']}</code>.</p></section>
</main></body></html>'''
    (out / 'index.html').write_text(page); print(out / 'index.html')


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else ROOT / 'results/background/IE_L1500_ELCC')
