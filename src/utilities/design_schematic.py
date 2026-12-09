"""Panel A: the synonymous recoding strategy, drawn as a five-state cascade.

Drawn here rather than loaded from the original Inkscape artwork
(``schematic_A-roHERV-design.svg``), so that the panel fills its cell at the
right aspect, every label is set from the same size constants as the other
panels, and each state carries the short code it is also given in panels B, D
and E. Panel A therefore doubles as the key for the whole figure.

The worked example is seven codons, shorter than the nine of the original
artwork. Width is the constraint: at the figure's 8 pt floor a monospace
character cell is 1.69 mm, so a longer example needs a wider panel, which is
set by the figure's ``wspace``, not by this module. Seven codons still exercise
every stage of the pipeline, including codon optimisation *introducing* a TG
repeat absent from the consensus, which is what drives the rise at O in panel
B. The example omits a second consensus repeat that optimisation happens to
remove; the net direction of the change is unaffected.

Codon 6 is ATA, becoming ATT after optimisation; both are isoleucine. The
original drawing labelled that shape L.
"""

import numpy as np
from loguru import logger
from matplotlib.font_manager import FontProperties
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyArrow, PathPatch, Rectangle
from matplotlib.path import Path
from matplotlib.textpath import TextPath

# ---------------------------------------------------------------------------
# Appearance
# ---------------------------------------------------------------------------

# The sequence is set in a monospace face so that character cells line up with
# the residue shapes below them and with the motif boxes, which straddle codon
# boundaries (a TG repeat spans the last base of one codon and the first three
# of the next). A proportional face cannot do that: A, C, G and T differ in
# advance width, so the boxes would drift along the line.
MONO_FAMILY = ['DejaVu Sans Mono', 'Consolas', 'Courier New', 'monospace']
# Helvetica is deliberately not listed: it is absent on Windows, and matplotlib
# emits a findfont warning for every text object that names it.
LABEL_FAMILY = ['Arial', 'DejaVu Sans', 'sans-serif']

RESIDUE_FILL = '#8D8279'       # warm grey, carried over from the original
RESIDUE_EDGE = '#5F574F'
MOTIF_COLOUR = '#A00935'       # same red as the TG-repeat markers in panel E
CLUSTER_COLOUR = '#1A1A1A'
INK = '#1A1A1A'

# Residue glyphs. Shape encodes amino acid identity, which is what stays
# constant down the cascade while the codons underneath it all change.
RESIDUE_SHAPES = {
    'Y': 'circle', 'V': 'square', 'Q': 'star',
    'H': 'pentagon', 'P': 'diamond', 'I': 'triangle',
}

# How far each glyph reaches beyond the nominal shape size, as a multiplier.
# The widest of these sets how large the nominal size may be before glyphs
# start colliding with their neighbours.
SHAPE_OVERSIZE = {'star': 1.12, 'triangle': 1.15}

# ---------------------------------------------------------------------------
# The worked example
# ---------------------------------------------------------------------------
# Spans are character indices into the spaced codon string, so codon i runs
# [4i, 4i+3). A span of (2, 7) is "T GTG": the final base of codon 1 plus all
# of codon 2, which is the TGTG repeat written across the boundary.
#
# Callout levels stack upward from the sequence: level 0 sits immediately
# above it, level 1 above that, alongside the stage code.

RESIDUES = ['Y', 'V', 'Q', 'H', 'P', 'I', 'V']

# Every state but the first is introduced by the arrow that produces it: the
# arrow sits centred in the gap above the state, with "code: operation" to its
# right. Con has no incoming arrow, so it carries its code as a header above
# its own sequence.
#
# The dashed boxes are named once, by a key along the bottom of the panel.
# Each entry carries a swatch drawn with the same colour, weight and dash
# pattern as the boxes it stands for.
KEY_ITEMS = [
    ('#A00935', 'TG repeat'),           # MOTIF_COLOUR
    ('#1A1A1A', 'Conserved cluster'),   # CLUSTER_COLOUR
]

STATES = [
    {
        'code': 'Con',
        'operation': 'Consensus',
        'codons': ['TAT', 'GTG', 'CAG', 'CAC', 'CCC', 'ATA', 'GTG'],
        'motifs': [(2, 7)],
        'clusters': [],
    },
    {
        'code': 'O',
        'operation': 'Codon optimisation',
        'codons': ['TAT', 'GTG', 'CAG', 'CAC', 'CCC', 'ATT', 'GTG'],
        'motifs': [(2, 7), (22, 27)],
        # Optimisation leaves the consensus repeat in place and introduces a
        # second at codon 6 (ATA -> ATT): one box at Con, two here. This is why
        # the motif count rises at O in panel B.
        'clusters': [(8, 19)],
    },
    {
        'code': 'R',
        'operation': 'Randomise cluster',
        'codons': ['TAT', 'GTG', 'CAA', 'CAT', 'CCA', 'ATT', 'GTG'],
        'motifs': [(2, 7), (22, 27)],
        'clusters': [],
    },
    {
        'code': 'Rev',
        'operation': 'Revert new repeat',
        'codons': ['TAT', 'GTG', 'CAA', 'CAT', 'CCA', 'ATA', 'GTG'],
        'motifs': [(2, 7)],
        'clusters': [],
    },
    {
        'code': 'RO',
        'operation': 'Randomise remaining',
        'codons': ['TAC', 'GTA', 'CAA', 'CAT', 'CCA', 'ATA', 'GTG'],
        'motifs': [],
        'clusters': [],
    },
]


# ---------------------------------------------------------------------------
# Geometry helpers
# ---------------------------------------------------------------------------

def _mono_advance_mm(size):
    """Advance width of one monospace character, in mm, at `size` points.

    Measured from the font that actually resolves rather than assumed, so a
    fallback to Consolas (which is narrower than DejaVu Sans Mono) does not
    quietly leave the character cells too wide.
    """
    prop = FontProperties(family=MONO_FAMILY, size=size)
    extents = TextPath((0, 0), 'A' * 10, prop=prop).get_extents()
    return (extents.x1 - extents.x0) / 10 * 25.4 / 72


def _label_width_mm(text, size, weight='normal'):
    """Rendered width of `text` in mm, used to place the header operation
    immediately after the bold stage code without guessing at a gap."""
    prop = FontProperties(family=LABEL_FAMILY, size=size, weight=weight)
    extents = TextPath((0, 0), text, prop=prop).get_extents()
    return (extents.x1 - extents.x0) * 25.4 / 72


def _polygon(n, rotation):
    """Unit-radius regular polygon, as a closed vertex array."""
    angles = np.linspace(0, 2 * np.pi, n, endpoint=False) + rotation
    return np.column_stack([np.cos(angles), np.sin(angles)])


def _star(points=5, inner=0.55):
    """Unit-radius star, alternating outer and inner vertices."""
    angles = np.linspace(0, 2 * np.pi, 2 * points, endpoint=False) + np.pi / 2
    radii = np.where(np.arange(2 * points) % 2 == 0, 1.0, inner)
    return np.column_stack([radii * np.cos(angles), radii * np.sin(angles)])


def _residue_patch(kind, x, y, size):
    """One residue glyph, centred on (x, y) and `size` mm across."""
    r = size / 2
    common = dict(facecolor=RESIDUE_FILL, edgecolor=RESIDUE_EDGE,
                  linewidth=0.4, zorder=3)

    if kind == 'circle':
        return Circle((x, y), r, **common)
    if kind == 'square':
        return Rectangle((x - r * 0.88, y - r * 0.88),
                         r * 1.76, r * 1.76, **common)

    verts = {
        'star': _star(),
        'pentagon': _polygon(5, np.pi / 2),
        'diamond': _polygon(4, np.pi / 2),
        'triangle': _polygon(3, np.pi / 2),
    }[kind]
    # Stars and triangles enclose far less area than a circle of the same
    # radius and each has to hold a letter, so both are enlarged slightly. The
    # star is drawn fat (inner radius 0.55 rather than the usual 0.4) because a
    # slimmer one needs a much larger outer radius to hold the same letter,
    # and its points then reach into the neighbouring residues. The resulting
    # overshoot is what draw_design_schematic checks the codon pitch against.
    scale = r * SHAPE_OVERSIZE.get(kind, 1.0)
    verts = verts * scale + np.array([x, y])
    return PathPatch(Path(np.vstack([verts, verts[:1]]), closed=True), **common)


# ---------------------------------------------------------------------------
# Main entry point
# ---------------------------------------------------------------------------

def draw_design_schematic(ax, width=None, height=None, seq_size=8,
                          code_size=8, label_size=8, arrow_label_size=8,
                          residue_label_size=6.5):
    """Draw the recoding cascade into `ax`, in millimetre data coordinates.

    Both dimensions default to the true physical size of the axes box the
    gridspec handed out, so one data unit really is one millimetre. That
    matters because everything here is laid out in millimetres while the type
    is specified in points: if the two scales come apart, the character cells
    stop matching the glyph widths and the sequence either crowds or gapes.

    Naming a nominal size instead is what goes wrong. The cell is 6 x 12 cm on
    paper, but ``wspace`` narrows the drawable box to about 34 x 87 mm, so
    passing ``width=60`` makes each data unit about 0.57 mm -- the 8 pt text
    then needs far more room than its cell allows and the codons run together.
    Passing a height that does not match the box aspect letterboxes the
    drawing instead, which is the empty-cell fault this panel was rewritten to
    fix.

    Sizes are at the figure's 8 pt floor, except the residue letters, which sit
    inside 5 mm glyphs and would not otherwise fit.
    """
    pos = ax.get_position()
    fig = ax.get_figure()
    box_w = pos.width * fig.get_figwidth() * 25.4        # mm
    box_h = pos.height * fig.get_figheight() * 25.4      # mm
    if width is None:
        width = box_w
    if height is None:
        height = width * box_h / box_w

    ax.set_xlim(0, width)
    ax.set_ylim(height, 0)          # y increases downward, as the cascade does
    ax.set_aspect('equal')
    ax.axis('off')

    # ---- horizontal layout ----------------------------------------------
    # Letter cells are set to the monospace advance width at `seq_size`, so
    # the glyphs sit at their natural spacing instead of being stretched or
    # crowded by a cell width picked independently of the font. Whatever is
    # left over goes to the gaps between codons, which is what makes the line
    # read as codons rather than as a run of bases.
    codons = STATES[0]['codons']
    n_codons = len(codons)
    n_chars = 4 * n_codons - 1

    char_w = _mono_advance_mm(seq_size)
    gap_w = (width - 3 * n_codons * char_w) / (n_codons - 1)
    if gap_w < 0.3:
        logger.warning(
            f'Panel A: only {width:.1f} mm for {3 * n_codons} characters at '
            f'{seq_size} pt, leaving {gap_w:.2f} mm between codons. Widen the '
            f'panel (figure wspace) or shorten the worked example.')

    # Left edge of every character cell, spaces included.
    edges, x = [], 0.0
    for i in range(n_chars):
        edges.append(x)
        x += gap_w if i % 4 == 3 else char_w
    edges.append(x)

    def char_x(index):
        """Centre of character cell `index`."""
        return edges[index] + 0.5 * (gap_w if index % 4 == 3 else char_w)

    def span_x(start, end):
        """Left and right edges of the character span [start, end)."""
        return edges[start], edges[end]

    # ---- vertical layout -------------------------------------------------
    # Each row reserves `clearance` above the sequence centre plus one line
    # per label level. The clearance term is needed because labels are drawn on
    # their baseline with the text rising above it, so the topmost line of a
    # row would otherwise overrun into the arrow block above. The gap between
    # rows is solved from what is left rather than hard-coded, so the cascade
    # fills the cell exactly whatever the label layout comes to.
    line_h = 3.0                    # >= the 2.8 mm height of 8 pt text
    clearance = 1.9                 # sequence centre to the first baseline
    seq_to_shape = 3.8
    # Sized against the pitch and the widest glyph, so the star's points stop
    # short of the residues either side however wide the panel turns out.
    codon_pitch = 3 * char_w + gap_w
    shape_size = min(5.6, 0.90 * codon_pitch / max(SHAPE_OVERSIZE.values()))

    # Only the first state carries a label line above its sequence; every
    # other one is named beside the arrow that produces it.
    def n_levels(index):
        return 1 if index == 0 else 0

    row_heights = [clearance + n_levels(i) * line_h + seq_to_shape + shape_size
                   for i in range(len(STATES))]

    # The key is laid out first so its height is known: it wraps onto a second
    # line when the entries do not fit across the panel, and the rows have to
    # be told how much room that leaves them.
    swatch_w, swatch_h, swatch_pad, item_pad = 5.2, 3.2, 0.9, 3.0
    key_widths = [swatch_w + swatch_pad + _label_width_mm(t, label_size)
                  for _, t in KEY_ITEMS]
    key_lines, line = [], []
    for item, w in zip(KEY_ITEMS, key_widths):
        trial = sum(key_widths[KEY_ITEMS.index(i)] for i in line + [item])
        trial += item_pad * len(line)
        if line and trial > width:
            key_lines.append(line)
            line = [item]
        else:
            line.append(item)
    if line:
        key_lines.append(line)

    top_pad, bottom_pad = 1.0, 1.0
    # key_pad separates the key from the last residue chain. It is counted in
    # the reserved height as well as used when placing the text, so the band
    # is tall enough for the entries to clear the shapes above them.
    key_pad = 1.8
    key_h = key_pad + len(key_lines) * line_h
    slack = height - top_pad - key_h - bottom_pad - sum(row_heights)
    gap = slack / (len(STATES) - 1)     # arrow block height

    arrow_x = char_x(0)
    label_x = arrow_x + 2.2
    y = top_pad

    for state_index, state in enumerate(STATES):
        levels = n_levels(state_index)
        y_seq = y + clearance + levels * line_h
        y_shapes = y_seq + seq_to_shape

        def level_y(level, _y_seq=y_seq):
            """Baseline for a label `level` above the sequence."""
            return _y_seq - clearance - level * line_h

        # ---- header, for the one state with no incoming arrow ------------
        # Set as "Con: Consensus", matching the "code: operation" of every
        # arrow label below it. The code is the one used on panel B's axis,
        # panel D's upper tier and panel E's legend, which is what makes this
        # panel the figure's key.
        if state_index == 0:
            code = f"{state['code']}:"
            ax.text(label_x, level_y(0), code, ha='left', va='bottom',
                    fontsize=code_size, fontweight='bold',
                    family=LABEL_FAMILY, color=INK)
            ax.text(label_x + _label_width_mm(code, code_size, 'bold') + 1.0,
                    level_y(0), state['operation'], ha='left', va='bottom',
                    fontsize=arrow_label_size, family=LABEL_FAMILY, color=INK)

        # ---- highlight boxes, drawn under the text -----------------------
        for spans, colour in ((state['motifs'], MOTIF_COLOUR),
                              (state['clusters'], CLUSTER_COLOUR)):
            for start, end in spans:
                x0, x1 = span_x(start, end)
                ax.add_patch(Rectangle(
                    (x0 - 0.25, y_seq - 1.9), (x1 - x0) + 0.5, 3.8,
                    facecolor='none', edgecolor=colour, linewidth=0.6,
                    linestyle=(0, (2.2, 1.4)), zorder=2))

        # ---- the sequence, one character at a time -----------------------
        # Per-character placement is what keeps the boxes aligned; it also
        # lets the bases inside a repeat take the motif colour.
        spaced = ' '.join(state['codons'])
        in_motif = np.zeros(n_chars, dtype=bool)
        for start, end in state['motifs']:
            in_motif[start:end] = True

        for i, ch in enumerate(spaced):
            if ch == ' ':
                continue
            ax.text(char_x(i), y_seq, ch, ha='center', va='center',
                    fontsize=seq_size, family=MONO_FAMILY, zorder=3,
                    color=MOTIF_COLOUR if in_motif[i] else INK,
                    fontweight='bold' if in_motif[i] else 'normal')

        # ---- residue chain -----------------------------------------------
        codon_centres = [char_x(4 * i + 1) for i in range(len(RESIDUES))]
        yc = y_shapes + shape_size / 2
        ax.add_line(Line2D([codon_centres[0], codon_centres[-1]], [yc] * 2,
                           color=RESIDUE_EDGE, linewidth=0.5, zorder=1))
        for cx, residue in zip(codon_centres, RESIDUES):
            ax.add_patch(_residue_patch(RESIDUE_SHAPES[residue], cx, yc,
                                        shape_size))
            ax.text(cx, yc, residue, ha='center', va='center', zorder=4,
                    fontsize=residue_label_size, family=LABEL_FAMILY,
                    color='white')

        y += row_heights[state_index]

        # ---- transition arrow --------------------------------------------
        # Centred in the gap rather than running the full height of it, so
        # it clears the residue chain above and the labels below. Its label
        # names the state it produces -- "O: Codon optimisation" -- and sits
        # beside the arrow, not centred in the empty space.
        if state_index < len(STATES) - 1:
            nxt = STATES[state_index + 1]
            arrow_len = min(4.5, gap * 0.5)
            y_top = y + (gap - arrow_len) / 2
            ax.add_patch(FancyArrow(
                arrow_x, y_top, 0, arrow_len, width=0.14, head_width=1.2,
                head_length=1.3, length_includes_head=True, facecolor=INK,
                edgecolor='none', zorder=3))

            y_mid = y + gap / 2
            code = f"{nxt['code']}:"
            ax.text(label_x, y_mid, code, ha='left', va='center',
                    fontsize=code_size, fontweight='bold',
                    family=LABEL_FAMILY, color=INK)
            ax.text(label_x + _label_width_mm(code, code_size, 'bold') + 1.0,
                    y_mid, nxt['operation'], ha='left', va='center',
                    fontsize=arrow_label_size, family=LABEL_FAMILY, color=INK)
            y += gap

    # ---- the key ---------------------------------------------------------
    # Swatches are drawn with the same colour, weight and dash pattern as the
    # boxes above, so the key is the boxes rather than a description of them.
    y_key = y + key_pad + line_h / 2
    for line_items in key_lines:
        # Justified across the panel: first entry flush left, last flush
        # right. Packed left-to-right instead, the key trails off mid-panel
        # and reads as though it had been left unfinished.
        widths = [swatch_w + swatch_pad + _label_width_mm(t, label_size)
                  for _, t in line_items]
        if len(line_items) > 1:
            between = max(item_pad,
                          (width - sum(widths)) / (len(line_items) - 1))
        else:
            between = 0.0
        x = 0.0
        for (colour, text), w in zip(line_items, widths):
            ax.add_patch(Rectangle(
                (x, y_key - swatch_h / 2), swatch_w, swatch_h,
                facecolor='none', edgecolor=colour, linewidth=0.6,
                linestyle=(0, (2.2, 1.4)), zorder=2))
            ax.text(x + swatch_w + swatch_pad, y_key, text, ha='left',
                    va='center', fontsize=label_size, family=LABEL_FAMILY,
                    color=colour)
            x += w + between
        y_key += line_h
