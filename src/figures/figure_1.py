import os
import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
import matplotlib.transforms as mtransforms
import seaborn as sns
import sys
from matplotlib.legend_handler import HandlerTuple
from matplotlib.lines import Line2D

# Allow the script to be run directly (python src/figures/figure_1.py) as well
# as as a module (python -m src.figures.figure_1).
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
if REPO_ROOT not in sys.path:
    sys.path.insert(0, REPO_ROOT)

from src.utilities.design_schematic import draw_design_schematic
from src.utilities.panel_images import add_panel_labels
from src.utilities.sequence_metrics import (
    identity_summary, load_sequences, motif_cascade)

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
matplotlib.rcParams['svg.hashsalt'] = 'figure_1'
matplotlib.rcParams['font.family'] = 'sans-serif'
matplotlib.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans']
 
output_folder = 'figures/'
figure_name = 'figure_1'
 
if not os.path.exists(output_folder):
    os.makedirs(output_folder)
 
 
def read_clean(input_path):
    df = pd.read_csv(input_path)
    return df.drop([col for col in df.columns if 'Unnamed: ' in col], axis=1)
 
 
# Figure 1 covers the in silico design of the synonymous sequences. The
# expression validation schematics (ICC montage, domain map, western blot)
# have moved to figure_2.py:
#   data_and_resources/Figure 1/schematic_D-vertical-ICC.svg
#   data_and_resources/Figure 1/schematic_E-roHERV-sequences.svg
#   data_and_resources/Figure 1/schematic_F-roHERV-WB.svg

# =================Panel A: randomisation strategy schematic=================
# Drawn in src/utilities/design_schematic.py. The original Inkscape artwork is
# kept for reference but is no longer read:
#   data_and_resources/Figure 1/schematic_A-roHERV-design.svg

# ==========Panels B, C and E: combined per-codon sequence table=============
# One row per codon per protein, carrying the codon and a TG-repeat flag at
# every pipeline stage. Drives the motif cascade (B), the identity summary
# (C) and the per-codon identity plot (E).
panel_b_data_path = 'data_and_resources/Figure 1/codon-randomiser/final_sequences/final_synonymous_sequences/all_sequences.csv'

# =================Panel D: cleaned codon-optimacy data=================
panel_c_base = 'data_and_resources/Figure 1/codon-randomiser/Results_cleaned/'
panel_c_misc = panel_c_base + 'Misc-sequence-codon-usages/'
panel_codon_table_path = 'data_and_resources/Figure 1/codon-randomiser/experimental_data/codon-table.csv'
# Reference only. Panel D rebuilds this table from the cleaned per-protein CSVs
# rather than reading it, so the figure tracks the current final sequences.
# Kept as a cross-check against the original analysis.
panel_c_comparison_path = 'data_and_resources/Figure 1/codon-randomiser/codon-optimacy-comparison.csv'


# ================Compile figure================
font = {'family': 'Arial', 'weight': 'normal', 'size': 8}
matplotlib.rc('font', **font)
plt.rcParams['svg.fonttype'] = 'none'
plt.rcParams['figure.dpi'] = 500
cm = 1/2.54  # centimeters in inches
 
palette = {
    'Control': '#04A777',
    'SOD1': '#820263',
    'TDP-43': '#FB8B24',
}
label_map = {'Control': 'CRL', 'SOD1': 'SOD', 'TDP-43': 'TDP'}
region_map = {'Cerebellum': 'Cerebellum', 'FCx': 'Frontal cortex'}
order = list(palette.keys())
 
# Regular 3 x 3 grid of 6 x 6 cm cells; every panel occupies a whole number
# of cells, so panel edges line up across the figure.
#   A 6 x 12    B 6 x 6    C 6 x 6    D 12 x 6    E 18 x 6
CELL = 6
fig = plt.figure(figsize=(3*CELL*cm, 3*CELL*cm))  # 18 cm, double column
# Spacing is tight on purpose: these values leave each nominal 6 cm cell about
# 45 mm of drawable width, which is what lets panel A set its sequence at 8 pt.
# Column 0 is widest because panel A's sequence line and key are set in type
# and so have a hard minimum width; column 2 is narrowest because panel C has
# only four bar groups to place.
gs = fig.add_gridspec(nrows=3, ncols=3, wspace=0.30, hspace=0.35,
                      width_ratios=[1.18, 1.0, 0.92],
                      left=0.08, right=0.98, bottom=0.07, top=0.96)

# A is the tall strategy schematic down the left, spanning the first two rows.
axA = fig.add_subplot(gs[0:2, 0])

# Row 1 right: the two summary panels, one cell each.
axB = fig.add_subplot(gs[0, 1])    # TG-repeat elimination cascade

# C is a broken axis inside its cell. Amino acid identity is pinned at 100% by
# design, so the break keeps that value visible as a reference while giving the
# 0-20% codon identity range, where the real variation sits, most of the panel.
gs_c = gs[0, 2].subgridspec(2, 1, height_ratios=[1, 2.6], hspace=0.12)
axC_top = fig.add_subplot(gs_c[0])
axC = fig.add_subplot(gs_c[1])

# Row 2 right: codon optimacy across two cells.
axD = fig.add_subplot(gs[1, 1:3])

# Row 3: per-codon identity, full width.
axE = fig.add_subplot(gs[2, 0:3])

# Name each panel's group in the SVG (id="panel_D" rather than id="axes_4"),
# so Inkscape edits can be attributed back to a panel.
for _ax, _gid in ((axA, 'panel_A'), (axB, 'panel_B'), (axC_top, 'panel_C_top'),
                  (axC, 'panel_C'), (axD, 'panel_D'), (axE, 'panel_E')):
    _ax.set_gid(_gid)


# -------Panel A: recoding strategy cascade-------
# Both dimensions are left to the schematic, which measures the axes box the
# gridspec produced. Naming a size here would put its millimetre grid and the
# figure's point sizes on different scales.
draw_design_schematic(axA)

# Shared protein palette, ordering and label style. The four protein names
# appear in panels B (legend), C (axis), D (group tier) and E (band labels);
# defining them once keeps spelling, case and size identical throughout.
protein_palette = {'GAG': '#80A4DA', 'PRO': '#0BBDA3',
                   'POL': '#520B57', 'ENV': '#FF960A'}
protein_order = ['GAG', 'PRO', 'POL', 'ENV']
PROTEIN_LABELS = {'GAG': 'Gag', 'PRO': 'Pro', 'POL': 'Pol', 'ENV': 'Env'}
PROTEIN_LABEL_SIZE = 8

# -------Panel B: TG-repeat elimination across the pipeline-------
seq_table = load_sequences(panel_b_data_path)
cascade = motif_cascade(seq_table, order=protein_order)
stage_x = np.arange(cascade.shape[1])

for protein in protein_order:
    axB.plot(stage_x, cascade.loc[protein], marker='o', markersize=3.5,
             linewidth=1.2, color=protein_palette[protein],
             label=PROTEIN_LABELS[protein], clip_on=False, zorder=3)

axB.set_xticks(stage_x)
axB.set_xticklabels(cascade.columns, fontsize=8)
axB.set_ylabel('TG repeat codons', fontsize=8)
axB.set_xlim(-0.2, len(stage_x) - 0.8)
axB.set_ylim(0, 32)
axB.set_yticks([0, 10, 20, 30])
axB.tick_params(axis='y', labelsize=8)
axB.spines[['right', 'top']].set_visible(False)
# Two columns inside the upper right, where every trace has fallen to zero.
axB.legend(frameon=False, fontsize=PROTEIN_LABEL_SIZE, loc='upper right',
           ncol=2, handlelength=0.8, columnspacing=0.7,
           handletextpad=0.35, labelspacing=0.2, borderaxespad=0.1)

# -------Panel C: nucleotide divergence against amino acid preservation-------
identity = identity_summary(seq_table, panel_codon_table_path,
                            order=protein_order)
protein_x = np.arange(len(protein_order))
bar_width = 0.36

# Both halves of the break carry the same bars; the y-limits decide which
# half each one is visible in.
for axis in (axC_top, axC):
    for position, protein in enumerate(protein_order):
        axis.bar(position - bar_width/2,
                 identity.loc[protein, 'codon_identity'],
                 width=bar_width, color=protein_palette[protein],
                 edgecolor='white', linewidth=0.5, zorder=3)
        axis.bar(position + bar_width/2,
                 identity.loc[protein, 'aa_identity'],
                 width=bar_width, facecolor='white',
                 edgecolor=protein_palette[protein], linewidth=0.8,
                 hatch='////', zorder=3)

axC_top.set_ylim(94, 103)
axC_top.set_yticks([100])
axC.set_ylim(0, 21)
axC.set_yticks([0, 5, 10, 15, 20])

for axis in (axC_top, axC):
    axis.set_xlim(-0.6, len(protein_order) - 0.4)
    axis.tick_params(axis='y', labelsize=8)
    axis.spines[['right']].set_visible(False)

axC_top.spines[['bottom', 'top']].set_visible(False)
axC_top.tick_params(axis='x', bottom=False, labelbottom=False)
axC.spines['top'].set_visible(False)
axC.set_xticks(protein_x)
axC.set_xticklabels([PROTEIN_LABELS[p] for p in protein_order],
                    fontsize=PROTEIN_LABEL_SIZE)
axC.set_ylabel('Identity (%)', fontsize=8)
axC.yaxis.set_label_coords(-0.26, 0.72)

# Diagonal marks across the break, drawn in axes coordinates so they stay
# the same size whatever the data limits are.
break_kwargs = dict(marker=[(-1, -0.6), (1, 0.6)], markersize=5,
                    linestyle='none', color='k', mec='k', mew=0.8,
                    clip_on=False)
axC_top.plot([0, 1], [0, 0], transform=axC_top.transAxes, **break_kwargs)
axC.plot([0, 1], [1, 1], transform=axC.transAxes, **break_kwargs)

identity_handles = [
    plt.Rectangle((0, 0), 1, 1, facecolor='#777777', edgecolor='none'),
    plt.Rectangle((0, 0), 1, 1, facecolor='white', edgecolor='#777777',
                  hatch='////'),
]
axC_top.legend(identity_handles, ['Codon', 'Amino acid'], frameon=False,
               fontsize=6, loc='lower center', ncol=2,
               bbox_to_anchor=(0.5, 1.05), handlelength=0.9,
               columnspacing=0.8, handletextpad=0.4, borderaxespad=0)

# -------Panel E: cleaned nucleotide identity plot-------
sequences = read_clean(panel_b_data_path)
sequences['protein'] = (sequences['data_source'].str.split('_').str[-1]
                        .str.split('.').str[0].str.lower())

graph_pos = {'env': 10, 'pol': 18, 'pro': 26, 'gag': 34}
palette_b = {'pol': '#520B57', 'gag': '#80A4DA',
             'pro': '#0BBDA3', 'env': '#FF960A'}

sequences['original_codon_adjusted_positions'] = (
    sequences['protein'].map(graph_pos) + 0
)
sequences['adjusted_position_syn'] = (
    sequences['protein'].map(graph_pos) - sequences['syn_nucleotide_identity']
)

for protein, df in sequences.groupby('protein'):
    df = df.reset_index(drop=True)
    base = graph_pos[protein]
    color = palette_b.get(protein, '#897FB8')

    markerline, stemlines, _ = axE.stem(
        range(len(df)), df['adjusted_position_syn'], bottom=base,
        linefmt=color, markerfmt=color, basefmt='k')
    markerline.set_markersize(0.8)
    plt.setp(stemlines, linewidth=0.3)

    markerline, stemlines, _ = axE.stem(
        range(len(df)), base + df['nucleotide_identity'],
        bottom=base, linefmt='#858585', markerfmt='#858585', basefmt='k')
    markerline.set_markersize(0.8)
    plt.setp(stemlines, linewidth=0.3)

    markerline, stemlines, _ = axE.stem(
        range(len(df)), df['original_codon_adjusted_positions'], bottom=base,
        linefmt='#915A95', markerfmt='#915A95', basefmt='k')
    markerline.set_markersize(0.8)
    plt.setp(stemlines, linewidth=0.3)

    # TG-repeat markers. Each marker sits on the band it belongs to, so one
    # colour serves throughout: sequence state is given by position, not hue.
    # The upward band is the codon-optimised sequence (82 flagged codons across
    # the four proteins); the downward band carries no markers because the
    # final synonymous design eliminates the motif entirely, so no scatter is
    # drawn for it.
    optimised_tg = df[df['R_found_optimised'].eq('Y')]
    axE.scatter(optimised_tg.index,
                base + optimised_tg['nucleotide_identity'],
                s=2.2, color='#A00935', zorder=4)

    consensus_tg = df[df['R_found_orig'].eq('Y')]
    axE.scatter(consensus_tg.index,
                consensus_tg['original_codon_adjusted_positions'],
                s=2.2, color='#A00935', zorder=4)

axE.set_xlabel('Codon', fontsize=8)
axE.set_ylabel('Nucleotide identity', labelpad=34, fontsize=8)
axE.set_xlim(0, 1000)
axE.set_ylim(5, 40)
axE.set_xticks([0, 250, 500, 750, 1000])

# Each protein occupies a band centred on its own baseline: grey stems rise
# for the optimised sequence, coloured stems fall for the final synonymous
# one, both spanning 0-3 nucleotides. Ticks therefore read 3-0-3 within every
# band, as offsets from the baseline rather than absolute positions.
axE.set_yticks([pos + offset
                for pos in graph_pos.values() for offset in (-3, 0, 3)],
               labels=['3', '0', '3'] * len(graph_pos))
axE.tick_params(axis='both', labelsize=7)
axE.spines[['right', 'top']].set_visible(False)

# Protein names sit horizontally, outside the tick labels.
name_transform = mtransforms.blended_transform_factory(axE.transAxes,
                                                       axE.transData)
for protein, ypos in graph_pos.items():
    axE.text(-0.032, ypos, PROTEIN_LABELS[protein.upper()],
             transform=name_transform, fontsize=PROTEIN_LABEL_SIZE,
             ha='right', va='center')

# Legend. The RO entry is drawn as the four protein colours side by side,
# since those stems are coloured per protein rather than with one colour.
ro_handles = tuple(
    Line2D([], [], color=protein_palette[p], linewidth=1.4)
    for p in protein_order
)
legend_e = [
    # The black rule through each band is the consensus itself: the reference
    # the other two states are measured against, so it is flat rather than a
    # stem field.
    (Line2D([], [], color='k', linewidth=1.4), 'Con (baseline)'),
    (Line2D([], [], color='#858585', linewidth=1.4), 'O (above)'),
    (ro_handles, 'RO (below)'),
    # One marker entry only: position on the band already says which sequence
    # a repeat belongs to.
    (Line2D([], [], color='none', marker='o', markerfacecolor='#A00935',
            markeredgecolor='none', markersize=3), 'TG repeat'),
]
# Stacked inside the upper right of the panel, which is empty: Gag is the
# shortest sequence and Pol, the only band reaching that far, sits two rows
# lower.
axE.legend([h for h, _ in legend_e], [t for _, t in legend_e],
           handler_map={tuple: HandlerTuple(ndivide=None, pad=0)},
           frameon=False, fontsize=7, ncol=1, loc='upper right',
           handlelength=1.6, labelspacing=0.75, handletextpad=0.5,
           borderaxespad=0.2)

# -------Panel D: cleaned codon-optimacy comparison plot-------
syn_protein_codon = read_clean(panel_c_base + 'codon-usage-syn.csv')
original_protein_codon = read_clean(panel_c_base + 'codon-usage-original-sequence.csv')

syn_protein_codon = syn_protein_codon[
    ~syn_protein_codon['aminoacid'].str.contains('stp', case=False, na=False)
].copy()
syn_protein_codon['syn_codon_usage'] = (
    syn_protein_codon['syn_nucleotide_identity'] /
    syn_protein_codon['optimal_frequency']
)
ro_codon_comparison = syn_protein_codon[
    ['syn_codon', 'aminoacid', 'syn_codon_usage', 'protein']
].copy()
# codon-usage-syn.csv stores protein lowercase ('env'), so upper() before
# mapping; otherwise every row maps to NaN and the four 'Final' bars vanish.
ro_codon_comparison['sequence'] = ro_codon_comparison['protein'].str.upper().map({
    'ENV': 'Final ENV', 'GAG': 'Final GAG',
    'POL': 'Final POL', 'PRO': 'Final PRO',
})

original_protein_codon = original_protein_codon[
    ~original_protein_codon['aminoacid'].str.contains('stp', case=False, na=False)
].copy()
original_protein_codon['original_codon_usage'] = (
    original_protein_codon['nucleotide_identity'] /
    original_protein_codon['optimal_frequency']
)
original_codon_comparison = original_protein_codon[
    ['original_codon', 'aminoacid', 'original_codon_usage', 'protein']
].copy()
# as above: codon-usage-original-sequence.csv also stores protein lowercase
original_codon_comparison['sequence'] = original_codon_comparison['protein'].str.upper().map({
    'ENV': 'ENVcon', 'GAG': 'GAGcon',
    'POL': 'POLcon', 'PRO': 'PROcon',
})

rENV_comparison = read_clean(panel_c_misc + 'codon-usage-randomised_ENV-sequence.csv')
oENV_TUB_comparison = read_clean(panel_c_misc + 'codon-usage-TUBA1A-oENV.csv')
EGFP_comparison = read_clean(panel_c_misc + 'codon-usage-EGFP-sequences.csv')

comparison = pd.concat([
    ro_codon_comparison,
    original_codon_comparison,
    rENV_comparison,
    oENV_TUB_comparison,
    EGFP_comparison,
], ignore_index=True)
# Each source file carries its values in a differently named column; the sum
# collapses them into one. 'original_RSCU' belongs to the EGFP file and is
# distinct from 'original_codon_usage' above; omitting it zeroes the wild-type
# EGFP bar.
comparison['all_comparisons'] = (
    comparison['syn_codon_usage'].fillna(0)
    + comparison['original_codon_usage'].fillna(0)
    + comparison['rand_RSCU'].fillna(0)
    + comparison['RSCU'].fillna(0)
    + comparison['new_RSCU'].fillna(0)
    + comparison['original_RSCU'].fillna(0)
)

idx = comparison.groupby(['sequence', 'aminoacid'])['all_comparisons'].idxmax()
visible_data = comparison.loc[idx].reset_index(drop=True)

# Colour carries the protein, not the sequence state: every Env bar is Env
# orange whether it is the consensus or the randomised-optimised final, so
# the eye groups by protein and reads state from the axis tier below.
# Non-HERV controls are greys.
CONTROL_GREYS = {'EGFP': '#B4B4B4', 'rEGFP': '#7D7D7D', 'TUBA1A': '#4F4F4F'}
palette_c = {
    'GAGcon': protein_palette['GAG'], 'Final GAG': protein_palette['GAG'],
    'PROcon': protein_palette['PRO'], 'Final PRO': protein_palette['PRO'],
    'POLcon': protein_palette['POL'], 'Final POL': protein_palette['POL'],
    'ENVcon': protein_palette['ENV'], 'oENV': protein_palette['ENV'],
    'rENV': protein_palette['ENV'], 'Final ENV': protein_palette['ENV'],
    **CONTROL_GREYS,
}
# Ordered so each group runs through the pipeline: Con -> O -> R -> RO.
# The env controls oENV and rENV are the optimised-only and randomised-only
# intermediates of that same sequence, so they belong inside the Env group.
order_c = [
    'GAGcon', 'Final GAG',
    'PROcon', 'Final PRO',
    'POLcon', 'Final POL',
    'ENVcon', 'oENV', 'rENV', 'Final ENV',
    'EGFP', 'rEGFP',
    'TUBA1A',
]

# Marker and error-bar sizes are in points and so do not shrink with the
# panel; they are scaled for the ~12.5 cm published panel width rather than
# the ~19.5 cm thesis version this plot came from.
#
# Both calls are seeded so the panel renders identically every time. The error
# bars are 95% bootstrap confidence intervals (seaborn's default) and the dots
# are jittered, so without a seed each run would redraw the panel slightly
# differently. seaborn takes a seed for the bootstrap but not for the jitter,
# which draws from numpy's global generator, hence the two mechanisms below.
sns.barplot(
    data=visible_data,
    x='sequence', y='all_comparisons', hue='sequence', hue_order=order_c,
    order=order_c, palette=palette_c, capsize=0.12, width=0.72,
    err_kws={'linewidth': 0.6}, edgecolor='white', linewidth=0.4,
    legend=False, seed=0, ax=axD,
)
np.random.seed(0)
sns.stripplot(
    data=visible_data,
    x='sequence', y='all_comparisons', hue='sequence', hue_order=order_c,
    order=order_c, palette=palette_c, size=2.4, jitter=0.17,
    edgecolor='white', linewidth=0.2, alpha=0.9,
    dodge=False, legend=False, ax=axD,
)

# Upper tier names the sequence state using the same codes as panel B;
# the lower tier names the gene beneath a rule spanning its bars.
label_c = {
    'GAGcon': 'Con', 'Final GAG': 'RO',
    'PROcon': 'Con', 'Final PRO': 'RO',
    'POLcon': 'Con', 'Final POL': 'RO',
    'ENVcon': 'Con', 'oENV': 'O', 'rENV': 'R', 'Final ENV': 'RO',
    'EGFP': 'Con', 'rEGFP': 'R',
    'TUBA1A': '',
}
axD.set_xticks(np.arange(len(order_c)))
axD.set_xticklabels([label_c[s] for s in order_c],
                    fontsize=PROTEIN_LABEL_SIZE)
axD.tick_params(axis='y', labelsize=8)
axD.tick_params(axis='both', width=0.6, length=2.5)
axD.set_xlabel('')
axD.set_ylabel('Maximum suitability per residue', fontsize=8)
axD.spines[['right', 'top']].set_visible(False)

# Second tier: a rule under each gene's bars, with its name beneath.
group_transform = axD.get_xaxis_transform()
# HERV genes keep the shared protein-label size; the two control genes sit one
# point smaller so 'EGFP' and 'TUBA1A' clear each other.
groups_d = [('Gag', 0, 1, PROTEIN_LABEL_SIZE), ('Pro', 2, 3, PROTEIN_LABEL_SIZE),
            ('Pol', 4, 5, PROTEIN_LABEL_SIZE), ('Env', 6, 9, PROTEIN_LABEL_SIZE),
            ('EGFP', 10, 11, 7), ('TUBA1A', 12, 12, 7)]
for name, left, right, size in groups_d:
    axD.plot([left - 0.36, right + 0.36], [-0.14, -0.14],
             transform=group_transform, color='black', linewidth=0.7,
             clip_on=False)
    axD.text((left + right) / 2, -0.185, name,
             transform=group_transform, ha='center', va='top',
             fontsize=size)

# ------------Figure admin------------
# Labels are applied last, once each image panel's axes box has been shrunk to
# its artwork, so the letter sits against the artwork rather than the empty
# margin left by the aspect correction.
add_panel_labels([axA, axB, axC_top, axD, axE],
                 ['A', 'B', 'C', 'D', 'E'], fig)

# Saved without bbox_inches='tight', which would crop to whatever the artists
# span and so change the canvas size whenever a label moves. Writing the
# figsize verbatim gives a fixed double-column width that other figures match.
plt.savefig(f'{output_folder}{figure_name}.svg', transparent=True, dpi=1000,
            metadata={'Date': None})
plt.savefig(f'{output_folder}{figure_name}.png', transparent=True, dpi=1000)
plt.show()
 
 
# The figure legend is drafted in figures/legends.md.