"""Figure 3: HERV-K protein expression shifts TDP-43 towards the cytoplasm.

Layout is an 18 x 12 cm double-column page on a 3 cm grid:

    row 1   A schematic  3 x 6      B ICC montage  15 x 6
    row 2   C ridge plot 6 x 6      D % mislocalised  6 x 6   E rho  6 x 6

A and B are Inkscape artwork; C, D and E are drawn here from the per-cell
measurements, so the numbers in the figure and the statistics in the legend
come from one pass over one file.

Panel E defaults to the expression-vs-mislocalisation correlation. Setting
THIRD_PANEL (or FIG3_PANEL_E in the environment) to 'ecdf' draws the
cumulative distributions instead, which was the other candidate considered;
it is kept because it makes the KS statistic behind panel C's asterisks
visible as the gap between each curve and the control's.
"""

import os
import sys

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from scipy.stats import fisher_exact, gaussian_kde, kstest, mannwhitneyu, spearmanr

# Allow the script to be run directly (python src/figures/figure_3.py) as well
# as as a module (python -m src.figures.figure_3).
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
matplotlib.rcParams['svg.hashsalt'] = 'figure_3'
matplotlib.rcParams['font.family'] = 'sans-serif'
matplotlib.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans']

output_folder = 'figures/'
figure_name = 'figure_3'

# Which candidate to draw in panel E: 'correlation' or 'ecdf'.
THIRD_PANEL = os.environ.get('FIG3_PANEL_E', 'expression-rho')

if not os.path.exists(output_folder):
    os.makedirs(output_folder)

# =================Panel sources=================
# Panels A and B are Inkscape artwork. Both currently exist only flattened
# into figures/Figure_TDP43-mislocal.svg, the draft of this figure, so these
# paths are missing and add_image_panel draws a labelled placeholder at the
# right size. That keeps the layout honest about what is outstanding instead
# of silently collapsing to three panels.
#
# Note that panel B needs a HORIZONTAL montage: constructs across, channels
# down, to fill 15 x 6 cm. The draft's montage is the transpose of that
# (3 channels across, 6 constructs down) and cannot simply be dropped in.
# Figure 2's schematic_A-horizontal-ICC-LUT-applied.svg is the arrangement
# to match.
schematic_folder = 'data_and_resources/Figure 3/'
panel_a_path = schematic_folder + 'schematic_A-mislocalisation-readout.svg'
panel_b_path = schematic_folder + 'schematic_B-TDP43-mislocalisation-ICC-horizontal.svg'

# ==========Panels C, D and E: per-cell TDP-43 localisation==========
# One row per segmented cell. 'cyto/whole_cell_sum' is integrated cytoplasmic
# TDP-43 signal over integrated whole-cell TDP-43 signal, so it runs 0-1 and
# rises as TDP-43 leaves the nucleus.
#
# This is the file the draft ridge plot was built from, and it is NOT the only
# candidate in that results folder. It descends from the green-channel
# segmentation run (results/egfp/), then drops cells with an implausible
# nucleus/cytoplasm area ratio and applies a per-construct Grubbs' outlier
# test; see the experiment's src/Clean-up-for-graphing.py. The sibling file
# intensities_graph-ready.csv comes from a different segmentation pass and
# does not reproduce the effect, so the two must not be mixed.
# NOTE: the folder is still named 'Figure 4' from an earlier numbering, in
# which this experiment was the fourth figure. Git records the gitlink for it
# at 'Figure 3', so the rename is outstanding rather than decided; it is
# pending only because OneDrive reverts directory moves made while it is
# syncing. Update this path at the same time as the folder.
localisation_path = ('data_and_resources/Figure 4/'
                     'EXP-JLH137-TDP-43-mis-localisation-roHERV/results/'
                     'intensities_graph-egfp.csv')
METRIC = 'cyto/whole_cell_sum'
EXPRESSION = 'whole_green_intensity'

# ================Compile figure================
font = {'family': 'Arial', 'weight': 'normal', 'size': 8}
matplotlib.rc('font', **font)
plt.rcParams['svg.fonttype'] = 'none'
plt.rcParams['figure.dpi'] = 500
cm = 1/2.54  # centimeters in inches

# Shared construct palette, ordering and labels. The four HERV-K colours are
# the ones figure_1 and figure_2 use, so a protein keeps one colour across the
# paper; the two controls are grey, lightest for the negative control and
# darkest for the positive one, which also reads correctly in greyscale.
palette = {
    'Gag': '#80A4DA',
    'Pro': '#0BBDA3',
    'Pol': '#520B57',
    'Env': '#FF960A',
    'EGFP': '#B4B4B4',
    'TDP': '#404040',
}
# Top to bottom in panel C and left to right in D and E: the four constructs,
# then the negative control they are each tested against, then the positive
# control.
order = ['Gag', 'Pro', 'Pol', 'Env', 'EGFP', 'TDP']
CONTROL = 'EGFP'
LABELS = {'Gag': 'Gag', 'Pro': 'Pro', 'Pol': 'Pol', 'Env': 'Env',
          'EGFP': 'EGFP', 'TDP': 'TDP$^{\\Delta170}$'}
LABEL_SIZE = 7
TICK_SIZE = 7
AXIS_SIZE = 7.5

# 6 columns of 3 cm by 2 rows of 6 cm. Every panel is a whole number of
# columns wide, so panel edges line up down the page.
FIG_WIDTH, FIG_HEIGHT = 18, 12
fig = plt.figure(figsize=(FIG_WIDTH*cm, FIG_HEIGHT*cm))
gs = fig.add_gridspec(nrows=2, ncols=6, wspace=1.05, hspace=0.42,
                      height_ratios=[1, 1],
                      left=0.055, right=0.985, bottom=0.085, top=0.94)

axA = fig.add_subplot(gs[0, 0:1])    # readout schematic,  3 cm
axB = fig.add_subplot(gs[0, 1:6])    # ICC montage,       15 cm
axC = fig.add_subplot(gs[1, 0:2])    # ridge plot,         6 cm
axD = fig.add_subplot(gs[1, 2:4])    # % mislocalised,     6 cm
axE = fig.add_subplot(gs[1, 4:6])    # third panel,        6 cm

# Name each panel's group in the SVG (id="panel_C" rather than id="axes_3"),
# so Inkscape edits can be attributed back to a panel.
for _ax, _gid in ((axA, 'panel_A'), (axB, 'panel_B'), (axC, 'panel_C'),
                  (axD, 'panel_D'), (axE, 'panel_E')):
    _ax.set_gid(_gid)

# -------Panels A and B: pre-drawn artwork-------
add_image_panel(axA, panel_a_path, dpi=600, anchor='NW',
                placeholder='A: readout\nschematic\n(3 x 6 cm)')
add_image_panel(axB, panel_b_path, dpi=400, anchor='NW',
                placeholder='B: TDP-43 ICC montage, constructs across '
                            'x channels down (15 x 6 cm)')

# -------Load the per-cell measurements-------
localisation = pd.read_csv(localisation_path)
localisation = localisation.drop(
    [col for col in localisation.columns if 'Unnamed: ' in col], axis=1)
# Untransfected wells are measured but are not one of the six conditions this
# figure compares, and rows with no well mapping carry no construct at all.
localisation = localisation[localisation['variables'].isin(order)]

values = {name: group[METRIC].dropna()
          for name, group in localisation.groupby('variables')}
# 'tdp_mask' names the source image, so one group per imaged field. Fields are
# the only replicate structure available here: each construct was a single
# transfected well, so these are technical and not biological replicates, and
# the legend has to say so.
by_field = {name: group.groupby('tdp_mask')
            for name, group in localisation.groupby('variables')}

reference = values[CONTROL]

# -------Mislocalisation threshold-------
# Set from the control population, as a cell is called mislocalised relative
# to how EGFP cells behave rather than against an absolute proportion.
#
# A mean + 3 SD rule cannot be used on this metric. The measure is a
# proportion and so is capped at 1.0, while the EGFP distribution is broad and
# right-skewed (mean 0.356, SD 0.234), putting mean + 3 SD at 1.059 -- above
# the maximum attainable value, so no cell in any condition clears it, the
# TDP-43 positive control included.
#
# Median + 2 x MAD is the robust equivalent: MAD is not inflated by the long
# right tail the way SD is, so the cut-off lands inside the data. The 1.4826
# factor rescales MAD to be comparable with an SD for normally distributed
# values, which is what keeps "2 MAD" interpretable as "2 SD".
mad = float(np.median(np.abs(reference - reference.median())))
THRESHOLD = float(reference.median() + 2 * 1.4826 * mad)
logger.info(f'{CONTROL} median={reference.median():.3f} MAD={mad:.3f} '
            f'-> mislocalisation threshold={THRESHOLD:.3f}')

# -------Statistics-------
# Two different questions, so two different tests, each matched to the panel
# it annotates:
#   panels C/E  KS, a difference anywhere in the distribution;
#   panel D     Fisher's exact on the counts either side of the threshold,
#               which is exactly what that panel plots.
# Mann-Whitney is computed but not drawn: it tests specifically for a shift in
# location, which is the claim being made, so its agreeing with KS is a check
# that the KS result is not being driven by a difference in spread alone.
stats_rows = []
for name in order:
    group = values[name]
    above = int((group > THRESHOLD).sum())
    row = {
        'construct': name, 'n_cells': len(group),
        'median': round(float(group.median()), 4),
        'n_above_threshold': above,
        'pct_above_threshold': round(100 * above / len(group), 2),
    }
    if name != CONTROL:
        row['ks_p'] = kstest(group, reference).pvalue
        row['mannwhitney_p'] = mannwhitneyu(
            group, reference, alternative='two-sided').pvalue
        row['fisher_p'] = fisher_exact([
            [above, len(group) - above],
            [int((reference > THRESHOLD).sum()),
             int((reference <= THRESHOLD).sum())]])[1]
        rho, rho_p = spearmanr(
            localisation.loc[localisation['variables'] == name, EXPRESSION],
            group)
        row['expression_rho'] = round(float(rho), 3)
        row['expression_rho_p'] = rho_p
    stats_rows.append(row)

stats_table = pd.DataFrame(stats_rows)
logger.info(f'Localisation vs {CONTROL} '
            f'(threshold {THRESHOLD:.3f}):\n{stats_table.to_string(index=False)}')
stats_table.to_csv(f'{output_folder}{figure_name}_statistics.csv', index=False)

ks_p = dict(zip(stats_table['construct'], stats_table.get('ks_p', [])))
fisher_p = dict(zip(stats_table['construct'], stats_table.get('fisher_p', [])))


def significance_stars(p_value):
    """Conventional asterisk coding, 'ns' where the test does not reject."""
    if p_value is None or not np.isfinite(p_value):
        return ''
    for threshold, stars in ((1e-4, '****'), (1e-3, '***'),
                             (1e-2, '**'), (5e-2, '*')):
        if p_value < threshold:
            return stars
    return 'ns'


# -------Panel C: ridge plot of the per-cell distributions-------
# Drawn directly rather than with seaborn's FacetGrid, which builds and owns
# its own figure and so cannot be placed into one cell of this gridspec.
#
# Each band is a kernel density estimate scaled to a common height, so the
# bands show the shape of each distribution and not its cell count; the counts
# differ several-fold between constructs and the legend gives them.
RIDGE_STEP = 0.80          # vertical spacing between band baselines
RIDGE_HEIGHT = 1.0         # height of the tallest point of every band
BANDWIDTH_SCALE = 0.5      # as the draft's bw_adjust: follows the fine structure

grid = np.linspace(0, 1.2, 512)
for position, name in enumerate(order):
    # Drawn bottom-up so that earlier constructs sit higher and overlap the
    # ones below them, matching reading order in the label column.
    baseline = (len(order) - 1 - position) * RIDGE_STEP

    kde = gaussian_kde(values[name])
    kde.set_bandwidth(kde.factor * BANDWIDTH_SCALE)
    density = kde(grid)
    density = density / density.max() * RIDGE_HEIGHT

    axC.fill_between(grid, baseline, baseline + density,
                     color=palette[name], linewidth=0, zorder=position*2)
    # White outline over the fill separates a band from whatever it overlaps.
    axC.plot(grid, baseline + density, color='white', linewidth=0.9,
             zorder=position*2 + 1)
    axC.plot([grid[0], grid[-1]], [baseline, baseline], color=palette[name],
             linewidth=0.9, zorder=position*2 + 1)

    axC.text(-0.02, baseline + 0.06, LABELS[name], ha='right', va='bottom',
             fontsize=LABEL_SIZE)
    if name != CONTROL:
        axC.text(1.19, baseline + 0.06, significance_stars(ks_p.get(name)),
                 ha='right', va='bottom', fontsize=LABEL_SIZE)

# The threshold panel D counts against, carried across every band so the two
# panels can be read together.
axC.axvline(THRESHOLD, color='#B4232A', linewidth=0.8, linestyle=(0, (3, 2)),
            zorder=len(order)*2 + 1)

axC.set_xlim(0, 1.2)
axC.set_ylim(-0.05, len(order) * RIDGE_STEP + 0.30)
axC.set_xticks([0, 0.3, 0.6, 0.9, 1.2])
axC.set_xlabel('Cytoplasmic TDP-43 proportion', fontsize=AXIS_SIZE)
axC.set_yticks([])
axC.tick_params(axis='x', labelsize=TICK_SIZE)
axC.spines[['left', 'right', 'top']].set_visible(False)

# -------Panel D: proportion of cells called mislocalised-------
# Bars are the pooled per-cell percentage, which is what the Fisher test is
# computed on; points are the per-field percentages, which show how much of
# that pooled value rests on one field.
positions = np.arange(len(order))
pooled_pct = [100 * float((values[name] > THRESHOLD).mean()) for name in order]

axD.bar(positions, pooled_pct, width=0.66,
        color=[palette[name] for name in order],
        edgecolor='#333333', linewidth=0.5, zorder=2)

rng = np.random.default_rng(0)
for position, name in enumerate(order):
    field_pct = by_field[name][METRIC].apply(
        lambda series: 100 * (series > THRESHOLD).mean()).to_numpy()
    jitter = rng.uniform(-0.15, 0.15, size=len(field_pct))
    axD.scatter(position + jitter, field_pct, s=5, facecolor='white',
                edgecolor='#333333', linewidth=0.4, zorder=4)

# Asterisks on one line rather than each following its own bar. Every one
# reports the same comparison against the same control, so a common baseline
# reads as one row of results; staggering them by bar height instead invites
# the heights themselves to be read as carrying information.
for position, name in enumerate(order):
    if name == CONTROL:
        continue
    axD.text(position, 92, significance_stars(fisher_p.get(name)),
             ha='center', va='bottom', fontsize=LABEL_SIZE)

axD.set_xticks(positions)
axD.set_xticklabels([LABELS[name] for name in order], fontsize=LABEL_SIZE,
                    rotation=45, ha='right')
axD.set_xlim(-0.65, len(order) - 0.35)
axD.set_ylim(0, 100)
axD.set_ylabel('Mislocalised cells (%)', fontsize=AXIS_SIZE)
axD.tick_params(axis='y', labelsize=TICK_SIZE)
axD.spines[['right', 'top']].set_visible(False)

# -------Panel E: expression dependence of the shift-------
if THIRD_PANEL == 'expression-rho':
    # Does mislocalisation track how much construct a cell is making? These
    # are the same two variables the experiment's own regression plots use
    # (src/Expression-level-vs-TDP43-misloc.py), summarised rather than shown
    # per cell: at 6 x 6 cm a scatter of ~1000 cells in six overlapping
    # colours is a solid block with no readable trend, so what the panel can
    # actually carry is the correlation coefficient itself, one bar per
    # construct.
    #
    # Spearman rather than the regression plots' OLS fit, because the
    # expression axis is heavily right-skewed and the relationship need not
    # be linear. Being rank-based it is also unaffected by the log10 those
    # plots take on the x-axis.
    #
    # Each asterisk tests that construct's own rho against zero. EGFP is
    # included as a bar on the same footing: it is not significant either
    # (rho = +0.09, p = 0.06), so it is a null result shown alongside the
    # others rather than a baseline the constructs are measured against.
    rho_lookup = dict(zip(stats_table['construct'],
                          stats_table.get('expression_rho', [])))
    rho_p_lookup = dict(zip(stats_table['construct'],
                            stats_table.get('expression_rho_p', [])))
    control_rho, control_rho_p = spearmanr(
        localisation.loc[localisation['variables'] == CONTROL, EXPRESSION],
        values[CONTROL])
    rho_lookup[CONTROL] = float(control_rho)
    rho_p_lookup[CONTROL] = float(control_rho_p)

    rho_values = [rho_lookup[name] for name in order]
    axE.bar(positions, rho_values, width=0.66,
            color=[palette[name] for name in order],
            edgecolor='#333333', linewidth=0.5, zorder=3)
    axE.axhline(0, color='#333333', linewidth=0.7, zorder=2)

    for position, name in enumerate(order):
        rho = rho_lookup[name]
        offset = 0.022 if rho >= 0 else -0.022
        axE.text(position, rho + offset,
                 significance_stars(rho_p_lookup[name]),
                 ha='center', va='bottom' if rho >= 0 else 'top',
                 fontsize=LABEL_SIZE)

    axE.set_xticks(positions)
    axE.set_xticklabels([LABELS[name] for name in order], fontsize=LABEL_SIZE,
                        rotation=45, ha='right')
    axE.set_xlim(-0.65, len(order) - 0.35)
    axE.set_ylim(-0.18, 0.42)
    axE.set_ylabel('Expression vs mislocalisation\n(Spearman $\\rho$)',
                   fontsize=AXIS_SIZE)
    axE.tick_params(axis='y', labelsize=TICK_SIZE)
    axE.spines[['right', 'top']].set_visible(False)

elif THIRD_PANEL == 'ecdf':
    # The cumulative view of the same distributions as panel C. It is drawn
    # because the KS statistic the asterisks come from is a property of these
    # curves: it is the largest vertical gap between a construct's curve and
    # the control's, so this panel shows the quantity being tested rather
    # than a second rendering of the density.
    for name in order:
        series = np.sort(values[name].to_numpy())
        cumulative = np.arange(1, len(series) + 1) / len(series)
        axE.step(series, cumulative, where='post', color=palette[name],
                 linewidth=1.3 if name == CONTROL else 1.0,
                 linestyle='--' if name == CONTROL else '-',
                 zorder=4 if name == CONTROL else 3)

    axE.axvline(THRESHOLD, color='#B4232A', linewidth=0.8,
                linestyle=(0, (3, 2)), zorder=2)
    axE.set_xlim(0, 1.05)
    axE.set_ylim(0, 1.02)
    axE.set_xlabel('Cytoplasmic TDP-43 proportion', fontsize=AXIS_SIZE)
    axE.set_ylabel('Cumulative fraction of cells', fontsize=AXIS_SIZE)
    axE.tick_params(axis='both', labelsize=TICK_SIZE)
    axE.spines[['right', 'top']].set_visible(False)
    axE.legend(
        [Line2D([], [], color=palette[name], linewidth=1.2,
                linestyle='--' if name == CONTROL else '-') for name in order],
        [LABELS[name] for name in order],
        frameon=False, fontsize=5.5, ncol=2, loc='lower right',
        handlelength=1.1, columnspacing=0.6, handletextpad=0.4,
        labelspacing=0.25, borderaxespad=0.2)

else:
    raise ValueError(f'Unknown THIRD_PANEL: {THIRD_PANEL!r}')

# ------------Figure admin------------
# Applied last, once each image panel's axes box has been shrunk to its
# artwork, so the letter sits against the artwork rather than in the margin
# the aspect correction left behind.
add_panel_labels([axA, axB, axC, axD, axE], ['A', 'B', 'C', 'D', 'E'], fig,
                 size=11, offset=(-9, -1))

# Saved without bbox_inches='tight', which would crop to whatever the artists
# span and so change the canvas size whenever a label moves. Writing the
# figsize verbatim gives a fixed double-column width that other figures match.
suffix = '' if THIRD_PANEL == 'expression-rho' else f'_{THIRD_PANEL}'
plt.savefig(f'{output_folder}{figure_name}{suffix}.svg', transparent=True, dpi=1000,
            metadata={'Date': None})
plt.savefig(f'{output_folder}{figure_name}{suffix}.png', transparent=True, dpi=1000)
plt.show()


# The figure legend is drafted in figures/legends.md.
