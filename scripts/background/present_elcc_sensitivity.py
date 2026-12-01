#!/usr/bin/env python3
"""Plot and page of the 3 sigma discovery potential of eITACA with ELCC readout (prepare_elcc_sensitivity.jl).

  python scripts/background/present_elcc_sensitivity.py [results/background/IE_SYM_ELCC/roi_2454_2471/sensitivity/discovery_potential_smooth_100t.h5]

Reads the smooth discovery potential (Asimov median significance, working
point with the lowest background) and writes, beside it, <stem>_log.png and
<stem>_lin.png (exposure on a logarithmic and a linear axis) and index.html:
T1/2 at 3 sigma against the exposure, and the 90 % CL Feldman-Cousins
sensitivity of sensitivity_fc90_<N>t.h5 beside it, if present. Nothing is
recalculated.
"""
import sys
from pathlib import Path
import h5py
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'iitaca'))
from present_iitaca_detector import STYLE, table, text

ROOT = Path(__file__).resolve().parents[2]
MARKS = (1, 3, 10, 30, 60, 100)


def main(path):
    path = Path(path); out = path.parent
    with h5py.File(path) as f:
        x = f['exposure_tonne_year'][()]; T = f['half_life_yr'][()]; b = f['expected_background'][()]; s = f['signal'][()]
        wp = f['working_point']; tgt, eps, B, Be = (wp[k][()] for k in ('target_signal_efficiency', 'signal_efficiency', 'background_per_tonne_year', 'background_per_tonne_year_error'))
        roi = text(f['roi'][()]); name = text(f['name'][()]); m136 = f['xe136_mass_kg'][()]; rates = text(f['rates_file'][()]); method = text(f['method'][()])
    fc_path = path.with_name(path.name.replace('discovery_potential_smooth', 'sensitivity_fc90')); fc = None
    if fc_path.exists():
        with h5py.File(fc_path) as f:
            fc = dict(x=f['exposure_tonne_year'][()], T=f['half_life_yr'][()], N=f['mean_upper_limit'][()], method=text(f['method'][()]))
        assert np.allclose(fc['x'], x), 'The Feldman-Cousins exposures differ from the discovery potential'

    xmax = x[-1]; pngs = []
    for scale in ('log', 'lin'):
        fig, ax = plt.subplots(figsize=(8.2, 5.6))
        ax.plot(x, T, color='#c0392b', lw=2.4, label='3σ discovery potential (Asimov median)')
        if fc is not None:
            ax.plot(x, fc['T'], color='#185b83', lw=2.4, label='90 % CL sensitivity (mean Feldman-Cousins limit)')
        for Mt in (MARKS if scale == 'log' else [m for m in MARKS if m >= 10]):   # the linear axis crowds the small exposures
            i = int(np.argmin(abs(x - Mt)))
            first = Mt == MARKS[0] or scale == 'lin'
            ax.plot(x[i], T[i], 'o', color='#c0392b', ms=5)
            ax.annotate(f'{T[i]:.2g} yr', (x[i], T[i]), textcoords='offset points', xytext=(8, -14) if first else (-8, 8),
                        ha='left' if first else 'right', fontsize=9, color='#c0392b')
            if fc is not None:
                ax.plot(x[i], fc['T'][i], 'o', color='#185b83', ms=5)
                ax.annotate(f"{fc['T'][i]:.2g} yr", (x[i], fc['T'][i]), textcoords='offset points', xytext=(-8, 8) if first else (8, -14),
                            ha='right' if first else 'left', fontsize=9, color='#185b83')
        top = max(T.max(), fc['T'].max() if fc is not None else 0)
        if scale == 'log':
            ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlim(1, xmax)
            ticks = [t for t in (1, 2, 3, 5, 10, 20, 30, 50, 100) if t <= xmax]
            ax.set_xticks(ticks); ax.set_xticklabels([str(t) for t in ticks])
            ax.yaxis.set_major_locator(matplotlib.ticker.LogLocator(base=10, subs=(1, 2, 5)))
            ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f'{v / 10 ** np.floor(np.log10(v)):.0f}×10$^{{{int(np.floor(np.log10(v)))}}}$'))
        else:
            ax.set_xlim(0, xmax); ax.set_ylim(0, 1.05 * top)
            ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f'{v / 1e27:g}'))
        ax.set_xlabel('Exposure (tonne of ¹³⁶Xe × year)')
        ax.set_ylabel('T½ (yr)' if scale == 'log' else 'T½ (10²⁷ yr)')
        ax.set_title(f'eITACA with ELCC readout ({name}), {m136 / 1000:.2f} t of ¹³⁶Xe\nROI {roi.split(" (")[0]}, radiogenic background of the simulated sources', fontsize=11)
        ax.text(0.03, 0.97, f'network {100 * tgt:.0f} %: signal efficiency ε = {100 * eps:.1f} %\nbackground B = {B:.3g} ± {Be:.1g} / (t ¹³⁶Xe yr)',
                transform=ax.transAxes, va='top', fontsize=9, bbox=dict(boxstyle='round', fc='white', ec='#d8e3e8'))
        ax.grid(True, which='both', alpha=0.25); ax.legend(fontsize=9, loc='lower right')
        png = f'{path.stem}_{scale}.png'; pngs.append(png)
        fig.tight_layout(); fig.savefig(out / png, dpi=150); plt.close(fig)

    rows = []
    for Mt in MARKS:
        i = int(np.argmin(abs(x - Mt)))
        rows.append([f'{x[i]:.3g}', f'{b[i]:.3g}', f'{s[i]:.3g}', f'{T[i]:.3g}'] + ([f"{fc['N'][i]:.3g}", f"{fc['T'][i]:.3g}"] if fc is not None else []))
    tab = table(['Exposure (t ¹³⁶Xe yr)', 'Expected background b', 'Signal for 3σ, s', 'T½ at 3σ (yr)'] +
                (['Mean FC 90 % upper limit', 'T½ at 90 % CL (yr)'] if fc is not None else []), rows)
    up = '../' * len(out.resolve().relative_to(ROOT).parts)
    page = f'''<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1"><title>Discovery potential · eITACA ELCC</title><style>{STYLE}</style></head><body><header><a href="{up}notes/html/index.html">Documentation index</a> · <a href="{up}notes/html/background/index.html">Method</a> · <a href="../index.html">Background rates</a><h1>3σ discovery potential and 90 % CL sensitivity · eITACA with ELCC readout · {name}</h1><p>T½ for which the median experiment observes a 3σ excess, and the mean 90 % CL lower limit on T½ without signal (Feldman-Cousins), against the exposure in tonnes of ¹³⁶Xe × year, from the background of the simulated radiogenic sources in the ROI {roi}. Radon is suppressed and cosmogenic ¹³⁷Xe at SNOLAB is negligible.</p></header><main>
<section class="panel"><h2>Discovery potential</h2><img src="{pngs[0]}" alt="3 sigma discovery potential against exposure, logarithmic" style="max-width:100%"><img src="{pngs[1]}" alt="3 sigma discovery potential against exposure, linear" style="max-width:100%"><p>3σ: {method}.{(' 90 % CL: ' + fc['method'] + '.') if fc is not None else ''} N_A = 6.022 × 10²³ mol⁻¹, W = 135.907 g/mol. Working point: network at {100 * tgt:.0f} % signal, the lowest background, ε = {100 * eps:.1f} % (bb0nu events track-selected in the ROI per generated event × network target), B = {B:.3g} ± {Be:.1g} per tonne of ¹³⁶Xe and year (copper, barrel fibres and PTFE, ELCC PTFE and Kapton, cathode mesh; <code>{rates}</code>).</p>{tab}</section>
<section class="panel"><h2>Files</h2><p><code>{path.name}</code>{(', <code>' + fc_path.name + '</code> (<code>--fc</code>)') if fc is not None else ''} (scripts/background/prepare_elcc_sensitivity.jl), <code>{pngs[0]}</code> and <code>{pngs[1]}</code> (scripts/background/present_elcc_sensitivity.py), in this folder. The Poisson counting of every working point (<code>--poisson</code>) is in <code>sensitivity.h5</code>; its integer critical count makes that curve step.</p></section>
</main></body></html>'''
    (out / 'index.html').write_text(page); print('\n'.join(str(out / p) for p in pngs))


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else ROOT / 'results/background/IE_SYM_ELCC/roi_2454_2471/sensitivity/discovery_potential_smooth_100t.h5')
