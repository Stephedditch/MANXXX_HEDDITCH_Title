import os
import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
import matplotlib.transforms as mtransforms
from skimage import io
# from src.utilities.visualise import bardotplot, plot_interpolated_ecdf
# from src.utilities.analyze import distribution_ks, fitting_ecdfs
 
from loguru import logger
 
logger.info('Import OK')
 
output_folder = 'figures/'
figure_name = 'figure_1'
 
if not os.path.exists(output_folder):
    os.makedirs(output_folder)
 
 
def read_clean(input_path):
    df = pd.read_csv(input_path)
    return df.drop([col for col in df.columns if 'Unnamed: ' in col], axis=1)
 
 
# =================Panel A: schematic / representative image=================
image_path = None  # e.g. 'data/microscopy-tissue/representative_image.tif'
 
# =================Panel B: <measure>=================
# panel_b = read_clean('data/<dataset>/<summary>.csv')
# panel_b = panel_b[(panel_b['sample_type'] == 'soak')].copy().dropna(subset='Category')
# panel_b = panel_b.groupby(['Sample_ID', 'Region', 'Category']).mean(numeric_only=True).reset_index()
 
rng = np.random.default_rng(0)  # dummy data: delete once real input is wired in
panel_b = pd.DataFrame({
    'Category': np.repeat(['Control', 'SOD1', 'TDP-43'], 4),
    'Region': np.tile(['Cerebellum', 'FCx'], 6),
    'value': rng.normal(np.repeat([1, 1.2, 1.8], 4), 0.2),
})
 
# =================Panel C: <measure>=================
panel_c = pd.DataFrame({
    'Category': np.repeat(['Control', 'SOD1', 'TDP-43'], 50),
    'value': np.concatenate([rng.normal(m, 1, 50) for m in [0, 0.5, 2]]),
})
 
 
# ================Compile figure================
font = {'family': 'arial', 'weight': 'normal', 'size': 8}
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
 
fig = plt.figure(figsize=(18.8*cm, 6.1*3*cm))  # 8.9 cm single / 18.8 cm double column
gs = fig.add_gridspec(nrows=3, ncols=6, wspace=0.6, hspace=0.5)

# Row 1: A is one-third width and B is two-thirds width.
axA = fig.add_subplot(gs[0, 0:2])
axB = fig.add_subplot(gs[0, 2:6])

# Row 2: C is two-thirds width and D occupies the right-hand third.
axC = fig.add_subplot(gs[1, 0:4])
axD = fig.add_subplot(gs[1:, 4:6])

# Row 3: E and F fill the left and middle thirds beneath C.
axE = fig.add_subplot(gs[2, 0:2])
axF = fig.add_subplot(gs[2, 2:4])

# D spans the complete right-hand column across rows 2 and 3.

# label physical distance to the left and up (points; 72 pt = 1 inch)
for ax, label, xpos in zip([axA, axC, axD, axE, axF],
                           ['A', 'C', 'D', 'E', 'F'],
                           [-10, -10, -10, -10, -10]):
    trans = mtransforms.ScaledTranslation(xpos/72, -8/72, fig.dpi_scale_trans)
    ax.text(0.0, 1.1, label, transform=ax.transAxes + trans,
            fontsize=12, va='bottom', fontweight='bold')

# -------Panel A: image-------
if image_path:
    axA.imshow(io.imread(image_path), cmap='Greys_r')
else:
    axA.annotate('image / schematic', xy=(0.5, 0.5), xycoords='axes fraction',
                 ha='center', va='center', color='grey')
axA.axis('off')

# -------Panel B: per-region summary-------
# Split B internally into two panels while keeping the overall B footprint.
B_gs = gs[0, 2:6].subgridspec(nrows=1, ncols=2, wspace=0.25)
axBi = fig.add_subplot(B_gs[0, 0])
axBii = fig.add_subplot(B_gs[0, 1])
axB.remove()

trans = mtransforms.ScaledTranslation(-10/72, -8/72, fig.dpi_scale_trans)
axBi.text(0.0, 1.1, 'B', transform=axBi.transAxes + trans,
          fontsize=12, va='bottom', fontweight='bold')

for ax, (region, df) in zip([axBi, axBii], panel_b.groupby('Region')):
    means = df.groupby('Category')['value'].agg(['mean', 'std']).reindex(order)
    ax.bar(range(len(order)), means['mean'], yerr=means['std'], capsize=2,
           color=[palette[c] for c in order], alpha=0.5,
           error_kw={'linewidth': 0.5})
    for i, cat in enumerate(order):
        vals = df[df['Category'] == cat]['value']
        ax.scatter(np.full(len(vals), i), vals, color=palette[cat],
                   edgecolor='black', linewidth=0.5, s=10, zorder=3)

    ax.set_title(region_map[region], fontsize=8)
    ax.set_xticks(np.arange(0, len(order)),
                  labels=[label_map[c] for c in order], fontsize=8)
axBi.set_ylabel('Measure (AU)', labelpad=0)
axBii.set_ylabel('')

# -------Panel C: distribution-------
for cat in order:
    vals = np.sort(panel_c[panel_c['Category'] == cat]['value'])
    axC.plot(vals, np.arange(1, len(vals) + 1) / len(vals),
             color=palette[cat], label=label_map[cat])
axC.set(xlabel='Measure (AU)', ylabel='Proportion')
axC.legend(fontsize=8, frameon=False, handlelength=0.75,
           labelspacing=0.1, handletextpad=0.2, borderaxespad=0.05)

# -------Panels D-F: placeholders-------
for ax, text in zip([axD, axE, axF], ['D', 'E', 'F']):
    ax.annotate(f'panel {text}\nadd data / plot', xy=(0.5, 0.5),
                xycoords='axes fraction', ha='center', va='center', color='grey')


# ------------Figure admin------------
for ax in [axBi, axBii, axC, axD, axE, axF]:
    ax.spines[['right', 'top']].set_visible(False)
plt.savefig(f'{output_folder}{figure_name}.svg', transparent=True, dpi=1000, bbox_inches='tight')
plt.savefig(f'{output_folder}{figure_name}.png', transparent=True, dpi=1000, bbox_inches='tight')
plt.show()
 
 
"""
<Figure title sentence.> **A** <Panel A description.> **B** <Panel B description>. Shown is mean ± S.D. for each cohort (CRL *n*=X, SOD1 *n*=X, TDP-43 *n*=X); statistical significance determined by <test> with Holm-Bonferroni correction. **C** <Panel C description.>
"""