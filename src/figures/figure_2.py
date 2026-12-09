"""Figure 2: expression of the synonymously recoded HERV-K constructs.

Unlike figure_1.py, this figure plots nothing. Every panel is finished
artwork drawn in Inkscape -- a domain map, a western blot and an ICC montage
-- so the script's whole job is layout: allocate a cell to each panel, drop
the artwork in at its own aspect ratio, and letter the result consistently
with the other figures.

Keeping that in a script rather than assembling the page by hand in Inkscape
means panel sizes, spacing and label positions are reproducible, and a
re-exported source panel flows through on the next run.
"""

import os
import sys

import matplotlib
import matplotlib.pyplot as plt

# Allow the script to be run directly (python src/figures/figure_2.py) as well
# as as a module (python -m src.figures.figure_2).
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
matplotlib.rcParams['svg.hashsalt'] = 'figure_2'
matplotlib.rcParams['font.family'] = 'sans-serif'
matplotlib.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans']

output_folder = 'figures/'
figure_name = 'figure_2'

if not os.path.exists(output_folder):
    os.makedirs(output_folder)

# ================Panel sources================
# All three are Inkscape artwork carrying their own type, so nothing here
# re-letters or re-labels them; the sizes below are their drawn dimensions.
source_folder = 'data_and_resources/Figure 2/'

# Panel A, 109.3 x 77.5 mm. Domain maps of the four constructs plus Rec, with
# the ALFA tag at each C-terminus and the predicted species numbered (i)-(vii).
panel_a_path = source_folder + 'schematic_E-roHERV-sequences.svg'

# Panel B, 53.1 x 45.1 mm. Anti-ALFA western blot. Its arrowheads carry the
# same (i)-(vii) numerals and the same per-protein colours as panel A, which
# is why the two sit side by side: the blot is read against the map.
panel_b_path = source_folder + 'schematic_F-roHERV-WB.svg'

# Panel C, 96.2 x 59.3 mm. ICC montage, constructs across and channels down.
# The vertical cut of the same experiment, schematic_D-vertical-ICC.svg, is
# kept in the same folder but is not used: at 57.9 x 92.6 mm it would force
# the map and blot into a narrow column beside it.
panel_c_path = source_folder + 'schematic_A-horizontal-ICC-LUT-applied.svg'

# ================Compile figure================
font = {'family': 'Arial', 'weight': 'normal', 'size': 8}
matplotlib.rc('font', **font)
plt.rcParams['svg.fonttype'] = 'none'
plt.rcParams['figure.dpi'] = 500
cm = 1/2.54  # centimeters in inches

# Double column, matching figure 1's 18 cm width.
#
# Row heights follow the artwork rather than a uniform grid, because these
# panels cannot be reflowed: each has one true aspect ratio and will letterbox
# inside any cell shaped differently.
#   Row 0, 8.1 cm: panel A over two columns is 11.3 cm wide and so needs
#                  11.3 / 1.40 = 8.1 cm of height.
#   Row 1, 11.1 cm: panel C across the full 18 cm needs 18 / 1.62 = 11.1 cm.
#
# The third column is widened past an even split because panel B is limited by
# width, not height: at an even third it would be 6 cm wide and 5.1 cm tall in
# an 8.1 cm row, and since both panels carry type drawn at their own scale,
# shrinking the blot that far also shrinks its lane labels and kDa markers
# below the size of the equivalent type in panel A.
FIG_WIDTH = 18
ROW_A, ROW_C = 8.1, 11.1
fig = plt.figure(figsize=(FIG_WIDTH*cm, (ROW_A + ROW_C + 0.9)*cm))
gs = fig.add_gridspec(nrows=2, ncols=3, wspace=0.08, hspace=0.10,
                      height_ratios=[ROW_A, ROW_C],
                      width_ratios=[1, 1, 1.18],
                      left=0.03, right=0.99, bottom=0.01, top=0.95)

axA = fig.add_subplot(gs[0, 0:2])   # domain map
axB = fig.add_subplot(gs[0, 2])     # western blot
axC = fig.add_subplot(gs[1, 0:3])   # ICC montage

# Name each panel's group in the SVG (id="panel_B" rather than id="axes_2"),
# so Inkscape edits can be attributed back to a panel.
for _ax, _gid in ((axA, 'panel_A'), (axB, 'panel_B'), (axC, 'panel_C')):
    _ax.set_gid(_gid)

# -------Panels A-C: pre-drawn artwork-------
# Anchors decide where each panel sits in the slack its aspect ratio leaves.
# A and C are pinned west/north-west so they align with the figure's left
# margin and with each other; B is pinned north so the blot centres under its
# share of the row rather than drifting against the domain map.
#
# The ICC montages embed the confocal images at full resolution, so they are
# rasterised once and cached by panel_images.render_svg; the first run of this
# script is therefore much slower than later ones.
add_image_panel(axA, panel_a_path, dpi=600, anchor='NW',
                placeholder='A: construct domain map')
add_image_panel(axB, panel_b_path, dpi=600, anchor='N',
                placeholder='B: anti-ALFA western blot')
add_image_panel(axC, panel_c_path, dpi=400, anchor='NW',
                placeholder='C: HERV-K ICC montage')

# ------------Figure admin------------
# Applied last, once each panel's axes box has been shrunk to its artwork, so
# the letter sits against the artwork rather than in the margin the aspect
# correction left behind.
add_panel_labels([axA, axB, axC], ['A', 'B', 'C'], fig)

# Saved without bbox_inches='tight', which would crop to whatever the artists
# span and so change the canvas size whenever a label moves. Writing the
# figsize verbatim gives a fixed double-column width that other figures match.
plt.savefig(f'{output_folder}{figure_name}.svg', transparent=True, dpi=1000,
            metadata={'Date': None})
plt.savefig(f'{output_folder}{figure_name}.png', transparent=True, dpi=1000)
plt.show()


# The figure legend is drafted in figures/legends.md.
