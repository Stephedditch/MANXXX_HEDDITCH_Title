"""Helpers for placing image and SVG schematic panels into matplotlib figures.

Figure scripts frequently need to drop a pre-made panel -- an Inkscape
schematic, a representative micrograph, a blot scan -- into one axes of a
gridspec layout. This module centralises that so each figure script does not
repeat the same cairosvg boilerplate per panel.

Typical use::

    from src.utilities.panel_images import add_image_panel, add_panel_labels

    add_image_panel(axA, 'data_and_resources/Figure 1/schematic_A.svg')
    add_panel_labels([axA, axB, axC], ['A', 'B', 'C'], fig)
"""

import hashlib
import io
import os
import shutil
import subprocess

import matplotlib.transforms as mtransforms
from loguru import logger

# SVG user units are interpreted by cairosvg at 96 dpi. Rendering at a higher
# dpi and letting matplotlib scale down keeps schematics crisp in the final
# figure, which is typically saved at 500-1000 dpi.
SVG_REFERENCE_DPI = 96

# Rasterised panels are cached here, keyed by source path, modification time
# and dpi. The ICC montages are 35-45 MB of embedded image data and take tens
# of seconds to rasterise, which would otherwise be paid on every run of every
# figure script that uses them. The directory is disposable: deleting it only
# costs one re-render. It sits at the repository root, not under figures/, so
# that figures/ holds only finished panels and nothing has to distinguish an
# output from a build artefact when that folder is tidied.
RENDER_CACHE_DIR = '.render-cache'

# Inkscape is the fallback rasteriser for when cairosvg cannot load its native
# cairo library. cairocffi finds libcairo through PATH, so on Windows it works
# from an activated conda environment but not when the environment's python.exe
# is invoked by its full path, which leaves Library\bin off PATH. Inkscape drew
# these schematics in the first place, so it is also the renderer whose output
# matches what the artwork looks like in the editor.
INKSCAPE_CANDIDATES = (
    'inkscape',
    r'C:\Program Files\Inkscape\bin\inkscape.exe',
    r'C:\Program Files (x86)\Inkscape\bin\inkscape.exe',
    '/Applications/Inkscape.app/Contents/MacOS/inkscape',
)


def find_inkscape():
    """Return a usable Inkscape executable path, or ``None``."""
    for candidate in INKSCAPE_CANDIDATES:
        resolved = shutil.which(candidate) if os.sep not in candidate else (
            candidate if os.path.exists(candidate) else None)
        if resolved:
            return resolved
    return None


def read_image(source):
    """Read an image file (or file-like object) as an array.

    matplotlib's reader is used rather than ``skimage.io``: it goes through
    Pillow, handles every format these figures use, and is already imported
    by any caller drawing a figure, so reading one panel does not pull in
    scikit-image. It returns float RGB(A) in 0-1 rather than uint8, which
    ``imshow`` accepts unchanged.
    """
    import matplotlib.image as mpimg
    return mpimg.imread(source)


def _cache_path(svg_path, dpi):
    """Cache filename for ``svg_path`` at ``dpi``, invalidated by mtime."""
    key = f'{os.path.abspath(svg_path)}|{os.path.getmtime(svg_path)}|{dpi}'
    digest = hashlib.sha1(key.encode('utf-8')).hexdigest()[:16]
    stem = os.path.splitext(os.path.basename(svg_path))[0]
    return os.path.join(RENDER_CACHE_DIR, f'{stem}-{digest}.png')


def _import_cairosvg():
    """Import cairosvg once per process, remembering failure.

    The import is retried otherwise on every panel, and its failure message
    on a conda Windows install is a six-line dlopen dump, so a figure with
    several image panels drowns its own log in repeats of the same notice.
    """
    global _CAIROSVG
    if _CAIROSVG is not _UNPROBED:
        return _CAIROSVG

    try:
        import cairosvg
        _CAIROSVG = cairosvg
    except (ImportError, OSError) as exception:
        # OSError here is cairocffi failing to dlopen libcairo, which it
        # raises at import time rather than at call time.
        logger.info(f'cairosvg unavailable, using Inkscape to rasterise SVG '
                    f'panels ({str(exception).splitlines()[0]})')
        _CAIROSVG = None
    return _CAIROSVG


_UNPROBED = object()
_CAIROSVG = _UNPROBED


def _render_svg_cairo(svg_path, dpi):
    """Rasterise with cairosvg. Returns PNG bytes, or ``None`` if unavailable."""
    cairosvg = _import_cairosvg()
    if cairosvg is None:
        return None

    try:
        png_bytes = io.BytesIO()
        cairosvg.svg2png(url=svg_path, write_to=png_bytes,
                         scale=dpi / SVG_REFERENCE_DPI)
        return png_bytes.getvalue()
    except Exception as exception:          # noqa: BLE001 - backend fallback
        logger.debug(f'cairosvg could not render {svg_path} ({exception}); '
                     'trying Inkscape')
        return None


def _render_svg_inkscape(svg_path, dpi):
    """Rasterise with the Inkscape CLI. Returns PNG bytes, or ``None``.

    ``--export-dpi`` honours the document's physical size, so a schematic
    drawn 58 mm wide renders to ``58 / 25.4 * dpi`` pixels across, matching
    the cairosvg path above.
    """
    inkscape = find_inkscape()
    if inkscape is None:
        return None

    target = _cache_path(svg_path, dpi)
    os.makedirs(os.path.dirname(target), exist_ok=True)
    try:
        subprocess.run(
            [inkscape, os.path.abspath(svg_path), '--export-type=png',
             f'--export-filename={os.path.abspath(target)}',
             f'--export-dpi={dpi}'],
            check=True, capture_output=True, timeout=600)
    except (subprocess.SubprocessError, OSError) as exception:
        logger.warning(f'Inkscape could not render {svg_path}: {exception}')
        return None

    if not os.path.exists(target):
        return None
    with open(target, 'rb') as handle:
        return handle.read()


def render_svg(svg_path, dpi=600):
    """Rasterise an SVG and return it as an RGBA array.

    Parameters
    ----------
    svg_path : str
        Path to the ``.svg`` file.
    dpi : int
        Target resolution. The SVG's physical size (its ``width``/``height``
        attributes, usually in mm) is honoured, so a schematic drawn at 58 mm
        wide renders to ``58 mm * dpi`` pixels across.

    Rendering is tried with cairosvg first and Inkscape second, and the
    result is cached under ``RENDER_CACHE_DIR``.

    Returns
    -------
    numpy.ndarray or None
        The rasterised image, or ``None`` if no renderer was available or
        the file could not be rendered.
    """
    cached = _cache_path(svg_path, dpi)
    if os.path.exists(cached):
        logger.debug(f'Using cached render of {svg_path}')
        return read_image(cached)

    png_bytes = _render_svg_cairo(svg_path, dpi)
    if png_bytes is None:
        png_bytes = _render_svg_inkscape(svg_path, dpi)
    if png_bytes is None:
        logger.warning(f'No SVG renderer could handle {svg_path}. Install a '
                       'working cairosvg, or Inkscape on PATH.')
        return None

    os.makedirs(os.path.dirname(cached), exist_ok=True)
    with open(cached, 'wb') as handle:
        handle.write(png_bytes)
    return read_image(io.BytesIO(png_bytes))


def add_image_panel(ax, image_path, dpi=600, anchor='NW', placeholder=None):
    """Draw an image or SVG schematic into ``ax``, with axes decoration removed.

    The axes box is shrunk to the image's own aspect ratio and pinned to
    ``anchor`` within its gridspec cell. Pinning matters for panel lettering:
    with the default ``'NW'`` the image sits hard against the top-left of its
    cell, so a label placed at axes-fraction (0, 1) lands beside the artwork
    rather than floating in the empty margin left by the aspect correction.

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        Target axes. Its frame and ticks are turned off.
    image_path : str or None
        Path to an ``.svg``, or to any raster format readable by
        ``skimage.io.imread``. ``None`` draws the placeholder instead.
    dpi : int
        Render resolution for SVG input; ignored for raster input.
    anchor : str
        Matplotlib anchor code ('NW', 'C', 'N', ...) positioning the image
        within its cell once the aspect ratio is applied.
    placeholder : str, optional
        Grey centred text shown when the panel cannot be drawn. Defaults to a
        generic 'image / schematic' note.

    Returns
    -------
    bool
        ``True`` if artwork was drawn, ``False`` if the placeholder was used.
    """
    placeholder = placeholder or 'image / schematic'
    image = None

    if image_path:
        if not os.path.exists(image_path):
            logger.warning(f'Panel source not found: {image_path}')
        elif os.path.splitext(image_path)[1].lower() == '.svg':
            image = render_svg(image_path, dpi=dpi)
        else:
            image = read_image(image_path)

    if image is None:
        ax.annotate(placeholder, xy=(0.5, 0.5), xycoords='axes fraction',
                    ha='center', va='center', color='grey')
        ax.axis('off')
        return False

    ax.imshow(image)
    ax.set_anchor(anchor)
    ax.axis('off')
    return True


def add_panel_labels(axes, labels, fig, size=12, offset=(-10, -2),
                     weight='bold', family='Arial'):
    """Letter a set of panels with one consistent physical offset.

    Labels are anchored to the top-left corner of each axes box and nudged by
    ``offset``, given in points so that the inset is identical for every panel
    regardless of its size. Panels sharing a column therefore align vertically.

    Parameters
    ----------
    axes : sequence of matplotlib.axes.Axes
    labels : sequence of str
        One label per axes, e.g. ``['A', 'B', 'C']``.
    fig : matplotlib.figure.Figure
        Needed for ``dpi_scale_trans``.
    size : int
        Font size in points.
    offset : tuple of float
        ``(x, y)`` displacement in points from the axes' top-left corner.
    """
    dx, dy = offset
    for ax, label in zip(axes, labels):
        trans = mtransforms.ScaledTranslation(dx / 72, dy / 72,
                                              fig.dpi_scale_trans)
        ax.text(0.0, 1.0, label, transform=ax.transAxes + trans,
                family=family, fontsize=size, va='bottom', ha='left',
                fontweight=weight)
