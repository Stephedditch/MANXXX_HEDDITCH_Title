"""Figure 4: HERV-K proteins switch on a TDP-43 splicing-dysfunction reporter.

Layout matches figure 3: an 18 x 12 cm double-column page on a 3 cm grid.

    row 1   A schematic  3 x 6      B ICC montage  15 x 6
    row 2   C distribution 6 x 6    D intensity 6 x 6   E % positive 6 x 6

The assay co-transfects each construct with TDP-REGv2(mScarlet-FLAG), a
reporter that is spliced into frame, and so fluoresces, only when TDP-43
splicing activity is lost. Reporter signal is therefore a gain-of-signal
readout of TDP-43 dysfunction.

Unlike figure 3, this experiment has genuine well-level replication: three
independently transfected wells per condition. Panels D and E are therefore
tested on the three well means rather than on pooled cells, which is why
they show wells as points.

There is deliberately no expression-correlation panel here, the counterpart
of figure 3's panel E. The reporter is a switch rather than a titration:
splicing either fails in a cell or it does not, so reporter signal is not
expected to scale with how much construct that cell happens to be making,
and a correlation against expression would be testing a prediction the
assay does not make.
"""

import os
import sys

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde, kstest, ttest_ind

# Allow the script to be run directly (python src/figures/figure_4.py) as well
# as as a module (python -m src.figures.figure_4).
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
if REPO_ROOT not in sys.path:
    sys.path.insert(0, REPO_ROOT)

from src.utilities.panel_images import add_image_panel, add_panel_labels

from loguru import logger

logger.info('Import OK')

# Emit SVG labels as <text> rather than outlines, so they stay selectable and
# editable in Inkscape. The named font must be installed wherever the file is
# opened, hence Arial by name rather than a generic fallback.
matplotlib.rcParams['svg.fonttype'] = 'none'
# Make the SVG byte-reproducible. matplotlib otherwise stamps each file with
# the time of writing and gives every clip path and marker a randomly salted
# id, so re-running a script rewrites thousands of lines without changing the
# artwork and every rebuild shows up as a spurious diff. A fixed salt pins the
# ids; the date is dropped at savefig.
matplotlib.rcParams['svg.hashsalt'] = 'figure_4'
matplotlib.rcParams['font.family'] = 'sans-serif'
matplotlib.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans']

output_folder = 'figures/'
figure_name = 'figure_4'

if not os.path.exists(output_folder):
    os.makedirs(output_folder)

# =================Panel sources=================
# Panel A has no artwork yet and renders as a sized placeholder.
#
# Panel B is the assembled reporter montage. It is drawn 76.9 x 51.6 mm, an
# aspect of 1.49 against the 2.5 of its 15 x 6 cm slot, so it fills the
# height and leaves the right of the cell empty. Re-exporting it wider, or
# narrowing panel B's span, would close that gap.
#
# NOTE: the montage lives under figures/ because that is where it was drawn.
# figures/ otherwise holds only generated output, so this belongs beside the
# other source artwork in data_and_resources once the folder naming below is
# settled.
panel_a_path = 'data_and_resources/Figure 4/schematic_A-dysfunction-reporter.svg'
panel_b_path = 'figures/roHERV-reporter-ICC/fig2-roHERV-reporter.svg'

# ==========Panels C, D and E: per-cell reporter intensity==========
# One row per segmented cell; 'mean_intensity_red' is the mScarlet reporter.
#
# NOTE: the folder is still named 'Figure 3' from an earlier numbering, in
# which the dysfunction assay was the third figure. Git records the gitlink
# for this experiment at 'Figure 2', older still. The rename is outstanding
# rather than decided; it is pending only because OneDrive reverts directory
# moves made while it is syncing. Update this path along with the folder.
intensity_path = ('data_and_resources/Figure 3/'
                  'EXP-JLH140-roHERV-TDP43-dysfunction-assay/results/'
                  'intensities_cleaned.csv')
REPORTER = 'mean_intensity_red'

# ================Compile figure================
font = {'family': 'Arial', 'weight': 'normal', 'size': 8}
matplotlib.rc('font', **font)
plt.rcParams['svg.fonttype'] = 'none'
plt.rcParams['figure.dpi'] = 500
cm = 1/2.54  # centimeters in inches

# Same palette, order and labels as figure 3, so a protein keeps one colour
# across the paper and the mislocalisation and dysfunction figures can be
# read against each other.
palette = {
    'Gag': '#80A4DA',
    'Pro': '#0BBDA3',
    'Pol': '#520B57',
    'Env': '#FF960A',
    'EGFP': '#B4B4B4',
}
order = ['Gag', 'Pro', 'Pol', 'Env', 'EGFP']
CONTROL = 'EGFP'
LABELS = {name: name for name in order}
LABEL_SIZE = 7
TICK_SIZE = 6.5
AXIS_SIZE = 7

# The well map also carries a condition labelled '2', on plate 2. Nothing in
# the experiment records what it was, and it behaves between the control and
# the constructs (8.2 % reporter-positive against 2.0 % and 22-24 %), so it
# is left out rather than captioned with a guess. The '+mS' wells are also
# excluded: those are a constitutive mScarlet control, two to three orders of
# magnitude brighter, and are not a dysfunction readout.

FIG_WIDTH, FIG_HEIGHT = 18, 12
fig = plt.figure(figsize=(FIG_WIDTH*cm, FIG_HEIGHT*cm))
gs = fig.add_gridspec(nrows=2, ncols=6, wspace=1.05, hspace=0.42,
                      height_ratios=[1, 1],
                      left=0.075, right=0.985, bottom=0.085, top=0.94)

axA = fig.add_subplot(gs[0, 0:1])    # reporter schematic,  3 cm
axB = fig.add_subplot(gs[0, 1:6])    # ICC montage,        15 cm
axC = fig.add_subplot(gs[1, 0:2])    # signal distribution, 6 cm
axD = fig.add_subplot(gs[1, 2:4])    # mean intensity,      6 cm
axE = fig.add_subplot(gs[1, 4:6])    # % reporter-positive, 6 cm

# Name each panel's group in the SVG (id="panel_D" rather than id="axes_4"),
# so Inkscape edits can be attributed back to a panel.
for _ax, _gid in ((axA, 'panel_A'), (axB, 'panel_B'), (axC, 'panel_C'),
                  (axD, 'panel_D'), (axE, 'panel_E')):
    _ax.set_gid(_gid)

# -------Panels A and B: pre-drawn artwork-------
add_image_panel(axA, panel_a_path, dpi=600, anchor='NW',
                placeholder='A: dysfunction\nreporter schematic\n(3 x 6 cm)')
add_image_panel(axB, panel_b_path, dpi=400, anchor='NW',
                placeholder='B: reporter ICC montage (15 x 6 cm)')

# -------Load the per-cell measurements-------
intensities = pd.read_csv(intensity_path)
intensities = intensities.drop(
    [col for col in intensities.columns if 'Unnamed: ' in col], axis=1)
intensities = intensities[intensities['variables'].isin(order)]

values = {name: group[REPORTER].dropna()
          for name, group in intensities.groupby('variables')}
# Three independently transfected wells per condition. Panels D and E test
# these three numbers rather than the ~600-2400 cells behind them: cells
# within a well are not independent, and treating them as though they were
# is what inflates significance in this kind of assay.
well_means = {name: group.groupby('well')[REPORTER].mean()
              for name, group in intensities.groupby('variables')}

reference = values[CONTROL]
CONTROL_MEAN = float(reference.mean())

# -------Reporter-positive threshold-------
# Set from the control population, as in figure 3: a cell counts as positive
# relative to how EGFP cells behave rather than against an absolute
# intensity. Median + 2 x MAD rather than mean + SD because the reporter is a
# switch -- most cells sit at background and a minority are brightly on -- so
# the distribution has a long right tail that inflates an SD badly. The
# 1.4826 factor rescales MAD to be comparable with an SD.
mad = float(np.median(np.abs(reference - reference.median())))
THRESHOLD = float(reference.median() + 2 * 1.4826 * mad)
logger.info(f'{CONTROL} mean={CONTROL_MEAN:.1f} median={reference.median():.1f} '
            f'MAD={mad:.1f} -> reporter-positive threshold={THRESHOLD:.1f}')

well_positive = {
    name: group.groupby('well').apply(
        lambda frame: 100 * (frame[REPORTER] > THRESHOLD).mean(),
        include_groups=False)
    for name, group in intensities.groupby('variables')
}

# -------Statistics-------
# Two levels, matched to what each panel draws:
#   panel C   two-sample Kolmogorov-Smirnov against the control, which asks
#             whether the whole distribution differs and so is the test that
#             matches a density plot.
#   panels D, E   Welch's t-test on the three well means. Welch rather than
#             Student because the constructs vary more between wells than
#             the control does.
# The KS test runs on pooled cells, so it carries the usual caveat that
# cells within a well are not independent; D and E are the replicated tests.
stats_rows = []
for name in order:
    row = {
        'construct': name,
        'n_cells': len(values[name]),
        'n_wells': len(well_means[name]),
        'mean_intensity': round(float(well_means[name].mean()), 1),
        'pct_positive': round(float(well_positive[name].mean()), 2),
    }
    if name != CONTROL:
        row['ks_p'] = kstest(values[name], reference).pvalue
        row['intensity_p'] = ttest_ind(
            well_means[name], well_means[CONTROL], equal_var=False).pvalue
        row['pct_positive_p'] = ttest_ind(
            well_positive[name], well_positive[CONTROL],
            equal_var=False).pvalue
    stats_rows.append(row)

stats_table = pd.DataFrame(stats_rows)
logger.info(f'Reporter activation vs {CONTROL} '
            f'(threshold {THRESHOLD:.1f}):\n{stats_table.to_string(index=False)}')
stats_table.to_csv(f'{output_folder}{figure_name}_statistics.csv', index=False)

ks_p = dict(zip(stats_table['construct'], stats_table.get('ks_p', [])))
intensity_p = dict(zip(stats_table['construct'],
                       stats_table.get('intensity_p', [])))
positive_p = dict(zip(stats_table['construct'],
                      stats_table.get('pct_positive_p', [])))


def significance_stars(p_value):
    """Conventional asterisk coding, 'ns' where the test does not reject."""
    if p_value is None or not np.isfinite(p_value):
        return ''
    for threshold, stars in ((1e-4, '****'), (1e-3, '***'),
                             (1e-2, '**'), (5e-2, '*')):
        if p_value < threshold:
            return stars
    return 'ns'


positions = np.arange(len(order))
rng = np.random.default_rng(0)

# -------Panel C: distribution of per-cell reporter signal-------
# Drawn on a log axis, and the density estimated on log10 of the signal,
# because the reporter spans 7.7 to 3283 AU: on a linear axis every
# condition collapses against the left edge and the switched-on cells that
# the panel is about are invisible.
#
# The axis stops at 450 rather than at the 3283 maximum. Under 0.4 % of
# cells lie beyond it, so carrying the axis out to the last point would
# spend a third of the panel on a few dozen cells and squeeze the part
# where the conditions actually separate.
RIDGE_STEP = 0.78
BANDWIDTH_SCALE = 0.6
X_MIN, X_MAX = 45, 450

log_grid = np.linspace(np.log10(X_MIN), np.log10(X_MAX), 400)
for position, name in enumerate(order):
    baseline = (len(order) - 1 - position) * RIDGE_STEP

    kde = gaussian_kde(np.log10(values[name]))
    kde.set_bandwidth(kde.factor * BANDWIDTH_SCALE)
    density = kde(log_grid)
    density = density / density.max()

    axC.fill_between(10**log_grid, baseline, baseline + density,
                     color=palette[name], linewidth=0, zorder=position*2)
    axC.plot(10**log_grid, baseline + density, color='white', linewidth=0.8,
             zorder=position*2 + 1)
    axC.text(X_MIN * 0.92, baseline + 0.05, LABELS[name], ha='right',
             va='bottom', fontsize=LABEL_SIZE)
    if name != CONTROL:
        axC.text(X_MAX * 0.97, baseline + 0.05,
                 significance_stars(ks_p.get(name)), ha='right', va='bottom',
                 fontsize=LABEL_SIZE)

# Two reference lines, carrying different information: the control's mean is
# what each distribution is compared against, and the threshold is the cut
# panel E counts above.
axC.axvline(CONTROL_MEAN, color='black', linewidth=0.9, linestyle=(0, (4, 2)),
            zorder=len(order)*2 + 2)
axC.axvline(THRESHOLD, color='#B4232A', linewidth=0.8, linestyle=(0, (3, 2)),
            zorder=len(order)*2 + 1)

axC.set_xscale('log')
axC.set_xlim(X_MIN, X_MAX)
axC.set_ylim(-0.05, len(order) * RIDGE_STEP + 0.28)
axC.set_xticks([50, 100, 200, 400])
axC.set_xticklabels(['50', '100', '200', '400'])
axC.minorticks_off()
axC.set_yticks([])
axC.set_xlabel('Reporter intensity (AU)', fontsize=AXIS_SIZE)
axC.tick_params(axis='x', labelsize=TICK_SIZE)
axC.spines[['left', 'right', 'top']].set_visible(False)

# -------Panel D: mean reporter intensity, by well-------
bar_means = [float(well_means[name].mean()) for name in order]
axD.bar(positions, bar_means, width=0.66,
        color=[palette[name] for name in order],
        edgecolor='#333333', linewidth=0.5, zorder=2)
for position, name in enumerate(order):
    points = well_means[name].to_numpy()
    axD.scatter(position + rng.uniform(-0.13, 0.13, len(points)), points,
                s=7, facecolor='white', edgecolor='#333333',
                linewidth=0.5, zorder=4)
    if name != CONTROL:
        axD.text(position, 132, significance_stars(intensity_p.get(name)),
                 ha='center', va='bottom', fontsize=LABEL_SIZE)

axD.axhline(CONTROL_MEAN, color='black', linewidth=0.8, linestyle=(0, (4, 2)),
            zorder=3)
axD.set_xticks(positions)
axD.set_xticklabels([LABELS[n] for n in order], fontsize=LABEL_SIZE,
                    rotation=45, ha='right')
axD.set_xlim(-0.65, len(order) - 0.35)
axD.set_ylim(0, 145)
axD.set_ylabel('Mean reporter intensity (AU)', fontsize=AXIS_SIZE)
axD.tick_params(axis='y', labelsize=TICK_SIZE)
axD.spines[['right', 'top']].set_visible(False)

# -------Panel E: proportion of reporter-positive cells-------
# The intensity means in panel D are dragged up by a minority of brightly
# switched-on cells; this panel counts them instead, which is the quantity
# the assay is really reporting and the one that separates the conditions
# most cleanly.
pct_means = [float(well_positive[name].mean()) for name in order]
axE.bar(positions, pct_means, width=0.66,
        color=[palette[name] for name in order],
        edgecolor='#333333', linewidth=0.5, zorder=2)
for position, name in enumerate(order):
    points = well_positive[name].to_numpy()
    axE.scatter(position + rng.uniform(-0.15, 0.15, len(points)), points,
                s=7, facecolor='white', edgecolor='#333333',
                linewidth=0.5, zorder=4)
    if name != CONTROL:
        axE.text(position, 35, significance_stars(positive_p.get(name)),
                 ha='center', va='bottom', fontsize=LABEL_SIZE)

axE.set_xticks(positions)
axE.set_xticklabels([LABELS[n] for n in order], fontsize=LABEL_SIZE,
                    rotation=45, ha='right')
axE.set_xlim(-0.65, len(order) - 0.35)
axE.set_ylim(0, 40)
axE.set_ylabel('Reporter-positive cells (%)', fontsize=AXIS_SIZE)
axE.tick_params(axis='y', labelsize=TICK_SIZE)
axE.spines[['right', 'top']].set_visible(False)

# ------------Figure admin------------
# Applied last, once each image panel's axes box has been shrunk to its
# artwork, so the letter sits against the artwork rather than in the margin
# the aspect correction left behind.
add_panel_labels([axA, axB, axC, axD, axE], ['A', 'B', 'C', 'D', 'E'],
                 fig, size=11, offset=(-9, -1))

# Saved without bbox_inches='tight', which would crop to whatever the artists
# span and so change the canvas size whenever a label moves. Writing the
# figsize verbatim gives a fixed double-column width that other figures match.
plt.savefig(f'{output_folder}{figure_name}.svg', transparent=True, dpi=1000,
            metadata={'Date': None})
plt.savefig(f'{output_folder}{figure_name}.png', transparent=True, dpi=1000)
plt.show()


# The figure legend is drafted in figures/legends.md.
