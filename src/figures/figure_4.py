"""Figure 4: HERV-K proteins switch on a TDP-43 splicing-dysfunction reporter.

Layout matches figure 3: an 18 x 12 cm double-column page on a 3 cm grid.

    row 1   A schematic  3 x 6      B ICC montage  15 x 6
    row 2   C reporter intensity 6 x 6   D % positive 6 x 6   E rho 6 x 6

Panel C is split in two within its cell, mirroring figure 3: the ridge plot
on top gives the shape of the per-cell distribution, the bar plot beneath
gives its size with the individual wells shown.

The assay co-transfects each construct with TDP-REGv2(mScarlet-FLAG), a
reporter that is spliced into frame, and so fluoresces, only when TDP-43
splicing activity is lost. Reporter signal is therefore a gain-of-signal
readout of TDP-43 dysfunction.

Unlike figure 3, this experiment has genuine well-level replication: three
independently transfected wells per condition. Every test here is run on
the three well means rather than on pooled cells, which is why the panels
show wells as points.
"""

import os
import sys

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde, spearmanr, ttest_ind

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
# One row per segmented cell. 'mean_intensity_red' is the mScarlet reporter
# signal and 'green_mean_intensity' is the co-transfected construct.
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
EXPRESSION = 'green_mean_intensity'

# ================Compile figure================
font = {'family': 'Arial', 'weight': 'normal', 'size': 8}
matplotlib.rc('font', **font)
plt.rcParams['svg.fonttype'] = 'none'
plt.rcParams['figure.dpi'] = 500
cm = 1/2.54  # centimeters in inches

# Same palette, order and labels as figure 3, so a protein keeps one colour
# across the paper and the two mislocalisation and dysfunction figures can be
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
                      left=0.085, right=0.985, bottom=0.085, top=0.94)

axA = fig.add_subplot(gs[0, 0:1])    # reporter schematic,  3 cm
axB = fig.add_subplot(gs[0, 1:6])    # ICC montage,        15 cm

# Panel C holds both views of the same measurement, so it is split inside its
# own cell rather than taking a slot from D or E.
gs_c = gs[1, 0:2].subgridspec(2, 1, height_ratios=[1.3, 1], hspace=0.62)
axC_ridge = fig.add_subplot(gs_c[0])
axC_bar = fig.add_subplot(gs_c[1])

axD = fig.add_subplot(gs[1, 2:4])    # % reporter-positive, 6 cm
axE = fig.add_subplot(gs[1, 4:6])    # expression rho,      6 cm

# Name each panel's group in the SVG (id="panel_D" rather than id="axes_4"),
# so Inkscape edits can be attributed back to a panel.
for _ax, _gid in ((axA, 'panel_A'), (axB, 'panel_B'),
                  (axC_ridge, 'panel_C_ridge'), (axC_bar, 'panel_C_bar'),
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
# Three independently transfected wells per condition. Every test below runs
# on these three numbers rather than on the ~600-2400 cells behind them:
# cells within a well are not independent, and treating them as though they
# were is what inflates significance in this kind of assay.
well_means = {name: group.groupby('well')[REPORTER].mean()
              for name, group in intensities.groupby('variables')}

reference = values[CONTROL]

# -------Reporter-positive threshold-------
# Set from the control population, as in figure 3: a cell counts as positive
# relative to how EGFP cells behave rather than against an absolute
# intensity. Median + 2 x MAD rather than mean + SD because the reporter is a
# switch -- most cells sit at background and a minority are brightly on -- so
# the distribution has a long right tail that inflates an SD badly. The
# 1.4826 factor rescales MAD to be comparable with an SD.
mad = float(np.median(np.abs(reference - reference.median())))
THRESHOLD = float(reference.median() + 2 * 1.4826 * mad)
logger.info(f'{CONTROL} median={reference.median():.1f} MAD={mad:.1f} '
            f'-> reporter-positive threshold={THRESHOLD:.1f}')

well_positive = {
    name: group.groupby('well').apply(
        lambda frame: 100 * (frame[REPORTER] > THRESHOLD).mean(),
        include_groups=False)
    for name, group in intensities.groupby('variables')
}

# -------Statistics-------
# Welch's t-test on the three well means, against the same three EGFP wells,
# for both panel C and panel D. Welch rather than Student because the
# constructs are more variable between wells than the control is.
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
        row['intensity_p'] = ttest_ind(
            well_means[name], well_means[CONTROL], equal_var=False).pvalue
        row['pct_positive_p'] = ttest_ind(
            well_positive[name], well_positive[CONTROL],
            equal_var=False).pvalue
    subset = intensities[intensities['variables'] == name]
    rho, rho_p = spearmanr(subset[EXPRESSION], subset[REPORTER])
    row['expression_rho'] = round(float(rho), 3)
    row['expression_rho_p'] = rho_p
    stats_rows.append(row)

stats_table = pd.DataFrame(stats_rows)
logger.info(f'Reporter activation vs {CONTROL} '
            f'(threshold {THRESHOLD:.1f}):\n{stats_table.to_string(index=False)}')
stats_table.to_csv(f'{output_folder}{figure_name}_statistics.csv', index=False)

intensity_p = dict(zip(stats_table['construct'],
                       stats_table.get('intensity_p', [])))
positive_p = dict(zip(stats_table['construct'],
                      stats_table.get('pct_positive_p', [])))
rho_lookup = dict(zip(stats_table['construct'], stats_table['expression_rho']))
rho_p_lookup = dict(zip(stats_table['construct'],
                        stats_table['expression_rho_p']))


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

# -------Panel C (upper): distribution of per-cell reporter signal-------
# Drawn on a log axis, and the density estimated on log10 of the signal,
# because the reporter spans 7.7 to 3283 intensity units: on a linear axis
# every condition collapses against the left edge and the switched-on cells
# that the panel is about are invisible.
RIDGE_STEP = 0.75
BANDWIDTH_SCALE = 0.6

log_grid = np.linspace(np.log10(30), np.log10(4000), 400)
for position, name in enumerate(order):
    baseline = (len(order) - 1 - position) * RIDGE_STEP

    kde = gaussian_kde(np.log10(values[name]))
    kde.set_bandwidth(kde.factor * BANDWIDTH_SCALE)
    density = kde(log_grid)
    density = density / density.max()

    axC_ridge.fill_between(10**log_grid, baseline, baseline + density,
                           color=palette[name], linewidth=0,
                           zorder=position*2)
    axC_ridge.plot(10**log_grid, baseline + density, color='white',
                   linewidth=0.8, zorder=position*2 + 1)
    axC_ridge.text(26, baseline + 0.05, LABELS[name], ha='right',
                   va='bottom', fontsize=6)

axC_ridge.axvline(THRESHOLD, color='#B4232A', linewidth=0.8,
                  linestyle=(0, (3, 2)), zorder=len(order)*2 + 1)
axC_ridge.set_xscale('log')
axC_ridge.set_xlim(30, 4000)
axC_ridge.set_ylim(-0.05, len(order) * RIDGE_STEP + 0.30)
axC_ridge.set_yticks([])
axC_ridge.set_xlabel('Reporter intensity (AU)', fontsize=AXIS_SIZE,
                     labelpad=1)
axC_ridge.tick_params(axis='x', labelsize=TICK_SIZE, pad=1)
axC_ridge.spines[['left', 'right', 'top']].set_visible(False)

# -------Panel C (lower): mean reporter intensity, by well-------
bar_means = [float(well_means[name].mean()) for name in order]
axC_bar.bar(positions, bar_means, width=0.66,
            color=[palette[name] for name in order],
            edgecolor='#333333', linewidth=0.5, zorder=2)
for position, name in enumerate(order):
    points = well_means[name].to_numpy()
    axC_bar.scatter(position + rng.uniform(-0.13, 0.13, len(points)), points,
                    s=7, facecolor='white', edgecolor='#333333',
                    linewidth=0.5, zorder=4)
    if name != CONTROL:
        axC_bar.text(position, 132, significance_stars(intensity_p.get(name)),
                     ha='center', va='bottom', fontsize=LABEL_SIZE)

axC_bar.set_xticks(positions)
axC_bar.set_xticklabels([LABELS[n] for n in order], fontsize=LABEL_SIZE,
                        rotation=45, ha='right')
axC_bar.set_xlim(-0.65, len(order) - 0.35)
axC_bar.set_ylim(0, 145)
axC_bar.set_ylabel('Reporter (AU)', fontsize=AXIS_SIZE)
axC_bar.tick_params(axis='y', labelsize=TICK_SIZE)
axC_bar.spines[['right', 'top']].set_visible(False)

# -------Panel D: proportion of reporter-positive cells-------
# The intensity means in panel C are dragged up by a minority of brightly
# switched-on cells; this panel counts them instead, which is the quantity
# the assay is really reporting.
pct_means = [float(well_positive[name].mean()) for name in order]
axD.bar(positions, pct_means, width=0.66,
        color=[palette[name] for name in order],
        edgecolor='#333333', linewidth=0.5, zorder=2)
for position, name in enumerate(order):
    points = well_positive[name].to_numpy()
    axD.scatter(position + rng.uniform(-0.15, 0.15, len(points)), points,
                s=7, facecolor='white', edgecolor='#333333',
                linewidth=0.5, zorder=4)
    if name != CONTROL:
        axD.text(position, 35, significance_stars(positive_p.get(name)),
                 ha='center', va='bottom', fontsize=LABEL_SIZE)

axD.set_xticks(positions)
axD.set_xticklabels([LABELS[n] for n in order], fontsize=LABEL_SIZE,
                    rotation=45, ha='right')
axD.set_xlim(-0.65, len(order) - 0.35)
axD.set_ylim(0, 40)
axD.set_ylabel('Reporter-positive cells (%)', fontsize=AXIS_SIZE)
axD.tick_params(axis='y', labelsize=TICK_SIZE)
axD.spines[['right', 'top']].set_visible(False)

# -------Panel E: expression dependence of reporter activation-------
# The counterpart of figure 3's panel E, and the same control: does the
# readout simply track how much construct a cell is making? EGFP is shown on
# the same footing, so bars near it are null results. Its own rho reaches
# significance on 2391 cells despite being small, which is a reminder that
# these asterisks test rho against zero and are sensitive to n.
rho_values = [rho_lookup[name] for name in order]
axE.bar(positions, rho_values, width=0.66,
        color=[palette[name] for name in order],
        edgecolor='#333333', linewidth=0.5, zorder=3)
axE.axhline(0, color='#333333', linewidth=0.7, zorder=2)
for position, name in enumerate(order):
    rho = rho_lookup[name]
    axE.text(position, rho + 0.012, significance_stars(rho_p_lookup[name]),
             ha='center', va='bottom', fontsize=LABEL_SIZE)

axE.set_xticks(positions)
axE.set_xticklabels([LABELS[n] for n in order], fontsize=LABEL_SIZE,
                    rotation=45, ha='right')
axE.set_xlim(-0.65, len(order) - 0.35)
axE.set_ylim(-0.05, 0.42)
axE.set_ylabel('Expression vs reporter\n(Spearman $\\rho$)',
               fontsize=AXIS_SIZE)
axE.tick_params(axis='y', labelsize=TICK_SIZE)
axE.spines[['right', 'top']].set_visible(False)

# ------------Figure admin------------
# Applied last, once each image panel's axes box has been shrunk to its
# artwork, so the letter sits against the artwork rather than in the margin
# the aspect correction left behind. Panel C is lettered on its upper half.
add_panel_labels([axA, axB, axC_ridge, axD, axE], ['A', 'B', 'C', 'D', 'E'],
                 fig, size=11, offset=(-9, -1))

# Saved without bbox_inches='tight', which would crop to whatever the artists
# span and so change the canvas size whenever a label moves. Writing the
# figsize verbatim gives a fixed double-column width that other figures match.
plt.savefig(f'{output_folder}{figure_name}.svg', transparent=True, dpi=1000,
            metadata={'Date': None})
plt.savefig(f'{output_folder}{figure_name}.png', transparent=True, dpi=1000)
plt.show()


# The figure legend is drafted in figures/legends.md.
