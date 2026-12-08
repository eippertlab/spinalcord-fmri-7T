"""
FIR analysis, step 4: manuscript figure and statistics (pooled sample only).

Reads the time courses from fir_03 (left superficial and deep dorsal horn, C6) and makes one
four-panel figure for the pooled sample (Dataset 2 + 3; sub-01 and sub-12 excluded, as in
11_group_analysis.sh):

  A  window definition from the canonical model (FIR-bar style)
       top   : response to the first 3 s of the stimulus (3 s boxcar * canonical HRF);
               early window = bins where it is >= 50% of its peak
       bottom: response to the 30 s stimulus; late window = bins after the onset response has
               decayed below 5% of its peak, while the 30 s response is still >= 50% of its peak
  B  group FIR time courses (mean +- 95% CI): superficial and deep (top), superficial - deep
     (bottom), with the two windows shaded
  C  early and late window means per participant and layer, and the main test: paired t-test
     of (early - late) between superficial and deep
  D  robustness: the main test repeated with windows derived from 45 HRFs (time-to-peak 4-8 s,
     dispersion 0.75-1.25, undershoot 0-1/3) and 4 onset durations (1, 3, 6, 9 s)

Outputs (in derivatives/results/fir/manuscript/):
  fir_figure.png / .pdf, fir_early_late.csv (per participant), fir_hrf_sensitivity.csv
The statistics are also printed.
All t-tests come with a two-sided JZS Bayes factor (BF10, Cauchy prior r = 0.707, pingouin),
as in the Fig 6 scripts.
Run: edit the SETTINGS block below, then run the script (e.g. F5 in Spyder). Needs pingouin.
"""
import os
import itertools
import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats import gamma
from scipy.signal import fftconvolve
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

# ===================== SETTINGS: edit here, then run (e.g. F5 in Spyder) =====================
PROJECT_DIR = '/data/pt_02661_raw/Heatpain'
RESULTS_DIR = os.path.join(PROJECT_DIR, 'derivatives', 'results', 'fir')
in_csv = os.path.join(RESULTS_DIR, 'fir_timecourses.csv')      # from fir_03
out_dir = os.path.join(RESULTS_DIR, 'manuscript')              # outputs go here
EXCLUDE = [1, 12]                                              # as in the main analysis
# =============================================================================================
YLABEL = 'BOLD (VasA-scaled, a.u.)'
CANONICAL = (3, 5, 1.0, 1 / 6)      # onset duration (s), HRF time-to-peak (s), dispersion, undershoot
ONSETS = [1, 3, 6, 9]
PEAKS = [4, 5, 6, 7, 8]
DISPERSIONS = [0.75, 1.0, 1.25]
UNDERSHOOTS = [0.0, 1 / 6, 1 / 3]
#COLORS = {'superficial': '#2a78d6', 'deep': '#eb6834'}
COLORS = {'superficial': [252/255, 141/255, 89/255], 'deep': [179/255, 0/255, 0/255]}
NAMES = {'superficial': 'superficial DH (I-II)', 'deep': 'deep DH (V-VI)'}
GRAY, INK = 'black', 'black'
HEAT = '#b5321f'


# ------------------------------------------------------------------------------------------
# model: double-gamma HRF family (canonical: peak 5 s, dispersion 1, undershoot 1/6 = FSL/SPM)
# ------------------------------------------------------------------------------------------
def hrf(t, peak, disp, under):
    a1 = peak / disp + 1
    return gamma.pdf(t, a1, scale=disp) - under * gamma.pdf(t, a1 + 10 / disp, scale=disp)


def response(t_out, dur, peak=5, disp=1.0, under=1 / 6, dt=0.01):
    """predicted BOLD response to a boxcar from 0 to dur s, sampled at t_out"""
    t = np.arange(0, 100, dt)
    r = fftconvolve((t < dur).astype(float), hrf(t, peak, disp, under))[:len(t)] * dt
    return np.interp(t_out, t, r, left=0)


def windows(t_bins, dur, peak, disp, under):
    on = response(t_bins, dur, peak, disp, under)
    sus = response(t_bins, 30, peak, disp, under)
    early = on >= 0.5 * on.max()
    late = (on < 0.05 * on.max()) & (sus >= 0.5 * sus.max()) & (t_bins > t_bins[on.argmax()])
    return early, late


def ci(M):
    m = M.mean(0)
    h = stats.t.ppf(0.975, len(M) - 1) * M.std(0, ddof=1) / np.sqrt(len(M))
    return m, m - h, m + h


def bf10(t, n):
    """Two-sided JZS Bayes factor (Cauchy prior r = 0.707), as in Fig_6D / Fig_6_layer_interaction."""
    try:
        import pingouin as pg
        return float(pg.bayesfactor_ttest(t, nx=n, r=0.707))
    except ImportError:
        return np.nan


def bfstr(bf):
    if not np.isfinite(bf):
        return 'BF10 n/a (pingouin not installed)'
    return f'BF10 = {bf:.1f}' if bf < 1000 else 'BF10 > 1000'


def pstr(p):
    return 'p < .001' if p < .001 else f'p = {p:.3f}'.replace('0.', '.', 1)


# ------------------------------------------------------------------------------------------
# data: participants x bins per layer (pooled sample, participants with both layers)
# ------------------------------------------------------------------------------------------
df = pd.read_csv(in_csv).dropna(subset=['vasa'])
df = df[~df['sub'].isin(EXCLUDE)]
t_grid = df.groupby('bin')['time'].mean().sort_index().to_numpy()   # TR differs by 3 ms
mats = {layer: df[df.layer == layer].pivot(index='sub', columns='bin', values='vasa')
        .sort_index(axis=1).dropna() for layer in COLORS}
subs = mats['superficial'].index.intersection(mats['deep'].index)
S, D = mats['superficial'].loc[subs].to_numpy(), mats['deep'].loc[subs].to_numpy()
n = len(subs)
early_w, late_w = windows(t_grid, *CANONICAL)
ew = (t_grid[early_w].min(), t_grid[early_w].max())
lw_ = (t_grid[late_w].min(), t_grid[late_w].max())

# main test (C)
el = pd.DataFrame({'sub': subs,
                   'sup_early': S[:, early_w].mean(1), 'sup_late': S[:, late_w].mean(1),
                   'deep_early': D[:, early_w].mean(1), 'deep_late': D[:, late_w].mean(1)})
diff = (el.sup_early - el.sup_late) - (el.deep_early - el.deep_late)
t_main, p_main = stats.ttest_1samp(diff, 0)
dz = diff.mean() / diff.std(ddof=1)
bf_main = bf10(t_main, n)

# robustness grid (D)
rows = []
for dur, peak, disp, under in itertools.product(ONSETS, PEAKS, DISPERSIONS, UNDERSHOOTS):
    e, l = windows(t_grid, dur, peak, disp, under)
    if e.sum() == 0 or l.sum() == 0:
        continue
    d = (S[:, e].mean(1) - S[:, l].mean(1)) - (D[:, e].mean(1) - D[:, l].mean(1))
    t, p = stats.ttest_1samp(d, 0)
    rows.append(dict(onset=dur, peak=peak, dispersion=disp, undershoot=round(under, 3),
                     early_from=t_grid[e].min(), early_to=t_grid[e].max(),
                     late_from=t_grid[l].min(), late_to=t_grid[l].max(), n=n, t=t, p=p,
                     BF10=bf10(t, n),
                     dz=d.mean() / d.std(ddof=1),
                     canonical=(dur, peak, disp, under) == CANONICAL))
res = pd.DataFrame(rows)

os.makedirs(out_dir, exist_ok=True)
el.to_csv(os.path.join(out_dir, 'fir_early_late.csv'), index=False)
res.to_csv(os.path.join(out_dir, 'fir_hrf_sensitivity.csv'), index=False)

print(f'pooled sample: n = {n}')
print(f'early window {ew[0]:.1f}-{ew[1]:.1f} s, late window {lw_[0]:.1f}-{lw_[1]:.1f} s')
print(f'superficial vs deep (early - late): t({n - 1}) = {t_main:.2f}, {pstr(p_main)}, dz = {dz:.2f}, '
      f'{bfstr(bf_main)}')
for col in ['sup_early', 'sup_late', 'deep_early', 'deep_late']:
    tt, pp = stats.ttest_1samp(el[col], 0)
    print(f'  {col:10s}: mean {el[col].mean():+.3f} a.u., t({n - 1}) = {tt:.2f}, {pstr(pp)}, '
          f'{bfstr(bf10(tt, n))}')
print('robustness (45 HRFs per onset duration):')
for dur in ONSETS:
    r = res[res.onset == dur]
    print(f'  onset {dur} s: t from {r.t.min():.2f} to {r.t.max():.2f}, '
          f'p < .05 in {(r.p < .05).sum()}/{len(r)}, BF10 > 3 in {(r.BF10 > 3).sum()}/{len(r)}')

# ------------------------------------------------------------------------------------------
# figure
# ------------------------------------------------------------------------------------------
plt.style.use('default')
plt.rcParams.update({'font.size': 8, 'axes.titlesize': 10, 'axes.labelsize': 8,
                     'xtick.labelsize': 7, 'ytick.labelsize': 7, 'legend.fontsize': 7,
                     'axes.linewidth': 0.75, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.edgecolor': GRAY, 'xtick.color': GRAY, 'ytick.color': GRAY,
                     'axes.labelcolor': INK, 'svg.fonttype': 'none', 'pdf.fonttype': 42,
                     'font.family': 'Arial'})

tr_g = np.median(np.diff(t_grid))
XMAX = t_grid.max() + tr_g / 2 + 0.3
WIN_COLOR = {'early': '#d9d8d3', 'late': '#ecebe7'}


def panel_letter(ax, s):
    ax.text(-0.02, 1.02, s, transform=ax.transAxes, ha='right', va='bottom', fontsize=12,
            fontweight='bold')


def shade_windows(ax, labels):
    for name, (a, b) in [('early', ew), ('late', lw_)]:
        ax.axvspan(a, b, color=WIN_COLOR[name], lw=0, zorder=0)
        if labels:
            ax.text((a + b) / 2, 1.0, f'{name}\n{a:.1f}–{b:.1f} s', transform=ax.get_xaxis_transform(),
                    ha='center', va='bottom', fontsize=7.5, color=INK)


fig = plt.figure(figsize=(7.5, 5.8))
gs = GridSpec(2, 2, figure=fig, height_ratios=[1, 1], hspace=0.42, wspace=0.28,
              left=0.08, right=0.98, top=0.9, bottom=0.1)

# --- A: window definition, FIR-bar style -------------------------------------------------------
on_g, bl_g = response(t_grid, 3), response(t_grid, 30)
tf = np.arange(0, t_grid.max() + tr_g / 2, 0.05)
on_f, bl_f = response(tf, 3) / on_g.max(), response(tf, 30) / bl_g.max()
on_g, bl_g = on_g / on_g.max(), bl_g / bl_g.max()          # same scaling as the window rule
sub = gs[0, 0].subgridspec(2, 1, hspace=0.12)
axA = [fig.add_subplot(sub[0])]
axA.append(fig.add_subplot(sub[1], sharex=axA[0]))
for ax, yg, yf, inw, name, lab, xl, (a, b) in [
        (axA[0], on_g, on_f, early_w, 'early', 'response to\nfirst 3 s (onset)', 12, ew),
        (axA[1], bl_g, bl_f, late_w, 'late', 'response to\n30 s stimulus', 36.5, lw_)]:
    ax.bar(t_grid, yg, width=0.8 * tr_g, color=np.where(inw, '#9a9893', '#dedcd7'), lw=0, zorder=2)
    ax.plot(tf, yf, color='#2b2a27', lw=1.4, zorder=4)
    ax.axhline(0.5, color=GRAY, lw=0.8, ls='--', zorder=3)
    ax.axhline(0, color=GRAY, lw=0.6, zorder=1)
    ax.text(XMAX - 0.3, 0.5, '50%', ha='right', va='bottom', fontsize=7, color=GRAY)
    ax.text(xl, 1.08, lab, ha='left', va='top', fontsize=7.5)
    ax.text((a + b) / 2, 1.06, f'{name}: {a:.1f}–{b:.1f} s', ha='center', va='bottom',
            fontsize=7.5, fontweight='bold')
    ax.add_patch(plt.Rectangle((0, -0.28), 30, 0.12, color=HEAT, alpha=0.35, lw=0))
    ax.set_ylim(-0.32, 1.3)
    ax.set_yticks([0, 0.5, 1], ['0', '', '1'])
axA[0].text(31, -0.22, 'heat (30 s)', ha='left', va='center', fontsize=7, color=GRAY)
plt.setp(axA[0].get_xticklabels(), visible=False)
axA[1].set_xlim(-0.5, XMAX)
axA[1].set_xlabel('time from stimulus onset (s)')
axA[0].set_ylabel('predicted BOLD\n(normalised)')
axA[0].yaxis.set_label_coords(-0.09, 0.0)
axA[0].set_title('Window definition (canonical model)', pad=24)
panel_letter(axA[0], 'A')

# --- B: group FIR, layers (top) and difference (bottom) ---------------------------------------
sub = gs[0, 1].subgridspec(2, 1, hspace=0.12)
axB = [fig.add_subplot(sub[0])]
axB.append(fig.add_subplot(sub[1], sharex=axB[0]))
for layer, M in [('superficial', S), ('deep', D)]:
    m, lo, hi = ci(M)
    axB[0].fill_between(t_grid, lo, hi, color=COLORS[layer], alpha=0.18, lw=0)
    axB[0].plot(t_grid, m, color=COLORS[layer], lw=1.6, label=NAMES[layer])
m, lo, hi = ci(S - D)
axB[1].fill_between(t_grid, lo, hi, color=GRAY, alpha=0.25, lw=0)
axB[1].plot(t_grid, m, color=INK, lw=1.6, label='superficial − deep')
for i, ax in enumerate(axB):
    shade_windows(ax, labels=(i == 0))
    ax.axhline(0, color=GRAY, lw=0.6, ls=':')
    ax.axvspan(0, 30, ymin=0, ymax=0.05, color=HEAT, alpha=0.35, lw=0)
    ax.legend(loc='upper right', frameon=True, facecolor='white', edgecolor='none', framealpha=0.85)
plt.setp(axB[0].get_xticklabels(), visible=False)
axB[1].set_xlim(-0.5, XMAX)
axB[1].set_xlabel('Time from stimulus onset (s)')
axB[0].set_ylabel(YLABEL)
axB[0].yaxis.set_label_coords(-0.1, 0.0)
axB[0].set_title(f'Group FIR (n = {n}), mean ± 95% CI', pad=24)
panel_letter(axB[0], 'B')

# --- C: window means per participant ----------------------------------------------------------
ax = fig.add_subplot(gs[1, 0])
XPOS = {('superficial', 'early'): 0, ('superficial', 'late'): 1, ('deep', 'early'): 2.6, ('deep', 'late'): 3.6}
for layer, pre in [('superficial', 'sup'), ('deep', 'deep')]:
    x0, x1 = XPOS[(layer, 'early')], XPOS[(layer, 'late')]
    e, l = el[f'{pre}_early'].to_numpy(), el[f'{pre}_late'].to_numpy()
    for a, b in zip(e, l):
        ax.plot([x0, x1], [a, b], color=GRAY, lw=0.5, alpha=0.35, zorder=1)
    ax.scatter(np.full(n, x0), e, s=8, color=GRAY, alpha=0.5, lw=0, zorder=2)
    ax.scatter(np.full(n, x1), l, s=8, color=GRAY, alpha=0.5, lw=0, zorder=2)
    means = [e.mean(), l.mean()]
    cis = [stats.t.ppf(0.975, n - 1) * v.std(ddof=1) / np.sqrt(n) for v in (e, l)]
    ax.plot([x0, x1], means, color=COLORS[layer], lw=2, zorder=3)
    eb = ax.errorbar([x0, x1], means, yerr=cis, fmt='o', color=COLORS[layer], ms=7, lw=2,
                     capsize=0, mec='white', mew=1.5, zorder=4)
    for bar in eb.lines[2]:
        bar.set_zorder(4)
ax.axhline(0, color=GRAY, lw=0.6, ls=':')
ax.set_xticks(list(XPOS.values()), ['early', 'late'] * 2)
ax.set_xlim(-0.5, 4.1)
for layer, xc in [('superficial', 0.5), ('deep', 3.1)]:
    ax.annotate(NAMES[layer].replace(' DH', '\nDH'), xy=(xc, 0), xycoords=ax.get_xaxis_transform(),
                xytext=(0, -20), textcoords='offset points', ha='center', va='top', fontsize=8)
bf_lab = '' if not np.isfinite(bf_main) else (f', BF10 = {bf_main:.1f}' if bf_main < 1000
                                               else ', BF10 > 1000')
ax.text(0.5, 0.98, f'superficial vs deep (early − late):\nt({n - 1}) = {t_main:.2f}, {pstr(p_main)}{bf_lab}',
        transform=ax.transAxes, ha='center', va='top', fontsize=7.5)
ax.set_ylabel('Mean in window\n(VasA-scaled, a.u.)')
ax.set_title('Early and late window, per participant')
panel_letter(ax, 'C')

# --- D: robustness to HRF and onset duration ----------------------------------------------------
ax = fig.add_subplot(gs[1, 1])
rng = np.random.default_rng(0)
for k, dur in enumerate(ONSETS):
    r = res[res.onset == dur]
    sig = (r.p < .05).to_numpy()
    x = k + rng.uniform(-0.15, 0.15, len(r))
    ax.scatter(x[sig], r.t[sig], s=10, color=INK, alpha=0.6, lw=0)
    ax.scatter(x[~sig], r.t[~sig], s=10, facecolor='white', edgecolor=GRAY, lw=0.6)
    ax.plot([k - 0.25, k + 0.25], [r.t.median()] * 2, color=INK, lw=2)
    ax.text(k, 1.0, f'{sig.sum()}/{len(r)}', transform=ax.get_xaxis_transform(), ha='center',
            va='bottom', fontsize=7.5)
    c = r[r.canonical]
    if len(c):
        ax.scatter([k], c.t, s=90, marker='*', color='#f2c230', edgecolor=INK, lw=0.8, zorder=5)
crit = stats.t.ppf(0.975, n - 1)
ax.axhline(0, color=GRAY, lw=0.6)
ax.axhline(crit, color=GRAY, lw=0.8, ls='--')
ax.text(-0.45, crit, 'p = .05', ha='left', va='bottom', fontsize=7, color=GRAY)
ax.set_xticks(range(len(ONSETS)), [f'{d} s' for d in ONSETS])
ax.set_xlim(-0.5, len(ONSETS) - 0.5)
lo_, hi_ = min(0, res.t.min()), res.t.max()
ax.set_ylim(lo_ - 0.08 * (hi_ - lo_) - 0.3, hi_ + 0.25 * (hi_ - lo_) + 0.3)   # room for the key
ax.set_xlabel('Onset duration used to define the windows')
ax.set_ylabel('T (superficial vs deep,\nearly − late)')
ax.set_title(f'Robustness: {len(PEAKS) * len(DISPERSIONS) * len(UNDERSHOOTS)} HRFs per onset duration',
             pad=16)
#ax.text(0.01, 0.99, '★ main analysis (3 s onset, canonical HRF)   ● p < .05   ○ n.s.   — median\n'
#        'numbers above: HRFs with p < .05', transform=ax.transAxes, ha='left', va='top', fontsize=6.5,
#        color=GRAY)
panel_letter(ax, 'D')

fig.savefig(os.path.join(out_dir, 'fir_figure.png'), dpi=300)
fig.savefig(os.path.join(out_dir, 'fir_figure.pdf'))
plt.close(fig)
print(f'\nwrote figure and tables to {out_dir}')
