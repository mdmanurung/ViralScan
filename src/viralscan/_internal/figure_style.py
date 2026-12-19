"""House figure style helpers for ViralScan plots and documentation vignettes.

Implements the typography, mm page sizing, colour-blind-safe label-keyed
palettes, WCAG contrast helper, and canvas-clipping check without adding
runtime dependencies outside the locked package environment.
"""

from __future__ import annotations

import re
from collections.abc import Iterable, Iterator, Mapping, Sequence
from contextlib import contextmanager
from typing import Any

# Font hierarchy in points: main 8 for axes/legends/titles, small 6 for in-plot
# labels (the print floor), tiny 5 for dense secondary text, large 10 for panel
# letters.
FONT_PT: dict[str, int] = {"main": 8, "small": 6, "tiny": 5, "large": 10}

# Page widths in mm: single journal column or full double-column page.
PAGE_MM: dict[str, int] = {"single": 89, "double": 183}

# Under this many points per group a box plot misleads; draw points + median.
FEW_POINTS: int = 10

# Volcano / direction colours: blue down, red up, grey not significant.
DIRECTION: dict[str, str] = {"down": "#2166AC", "up": "#B2182B", "ns": "#999999"}

NEUTRAL_GREY: str = "#999999"
CONTEXT_GREY: str = "#CCCCCC"
REF_GREY: str = "#666666"
THRESHOLD_DARK: str = "#222222"

TOL_BRIGHT: list[str] = [
    "#4477AA",
    "#EE6677",
    "#228833",
    "#CCBB44",
    "#66CCEE",
    "#AA3377",
    "#BBBBBB",
]
OKABE_ITO: list[str] = [
    "#E69F00",
    "#56B4E9",
    "#009E73",
    "#F0E442",
    "#0072B2",
    "#D55E00",
    "#CC79A7",
    "#000000",
]
TOL_MUTED: list[str] = [
    "#CC6677",
    "#332288",
    "#DDCC77",
    "#117733",
    "#88CCEE",
    "#882255",
    "#44AA99",
    "#999933",
    "#AA4499",
]
TABLEAU_CB10: list[str] = [
    "#1170AA",
    "#FC7D0B",
    "#A3ACB9",
    "#57606C",
    "#5FA2CE",
    "#C85200",
    "#7B848F",
    "#A3CCE9",
    "#FFBC79",
    "#C8D0D9",
]
TOL_RAINBOW_HEX: list[str] = [
    "#E8ECFB",
    "#D9CCE3",
    "#D1BBD7",
    "#CAACCB",
    "#BA8DB4",
    "#AE76A3",
    "#AA6F9E",
    "#994F88",
    "#882E72",
    "#1965B0",
    "#437DBF",
    "#5289C7",
    "#6195CF",
    "#7BAFDE",
    "#4EB265",
    "#90C987",
    "#CAE0AB",
    "#F7F056",
    "#F7CB45",
    "#F6C141",
    "#F4A736",
    "#F1932D",
    "#EE8026",
    "#E8601C",
    "#E65518",
    "#DC050C",
    "#A5170E",
    "#72190E",
    "#42150A",
]
TOL_RAINBOW_INDEX: dict[int, list[int]] = {
    11: [8, 9, 11, 13, 14, 16, 17, 20, 23, 25, 27],
    12: [2, 5, 8, 9, 11, 13, 14, 16, 17, 20, 23, 25],
    13: [2, 5, 8, 9, 11, 13, 14, 15, 16, 17, 20, 23, 25],
    14: [2, 5, 8, 9, 11, 13, 14, 15, 16, 17, 19, 21, 23, 25],
    15: [2, 5, 8, 9, 11, 13, 14, 15, 16, 17, 19, 21, 23, 25, 27],
    16: [2, 4, 6, 8, 9, 11, 13, 14, 15, 16, 17, 19, 21, 23, 25, 27],
    17: [2, 4, 6, 7, 8, 9, 11, 13, 14, 15, 16, 17, 19, 21, 23, 25, 27],
    18: [2, 4, 6, 7, 8, 9, 11, 13, 14, 15, 16, 17, 19, 21, 23, 25, 26, 27],
    19: [1, 3, 4, 6, 7, 8, 9, 11, 13, 14, 15, 16, 17, 19, 21, 23, 25, 26, 27],
    20: [1, 3, 4, 6, 7, 8, 9, 10, 12, 13, 14, 15, 16, 17, 19, 21, 23, 25, 26, 27],
    21: [1, 3, 4, 6, 7, 8, 9, 10, 12, 13, 14, 15, 16, 17, 18, 20, 22, 24, 25, 26, 27],
    22: [1, 3, 4, 6, 7, 8, 9, 10, 12, 13, 14, 15, 16, 17, 18, 20, 22, 24, 25, 26, 27, 28],
    23: [0, 1, 3, 4, 6, 7, 8, 9, 10, 12, 13, 14, 15, 16, 17, 18, 20, 22, 24, 25, 26, 27, 28],
}

MARKER_SHAPES: tuple[str, ...] = ("o", "s", "^", "D", "v", "P", "X", "<", ">")
PLOTLY_SYMBOLS: tuple[str, ...] = (
    "circle",
    "square",
    "triangle-up",
    "diamond",
    "cross",
    "x",
    "triangle-down",
    "pentagon",
)


def categorical_palette(labels: Iterable[object]) -> dict[str, str]:
    """Return a colour-blind-safe dict keyed by label from the smallest set that fits."""
    unique_labels = list(dict.fromkeys(str(label) for label in labels))
    n = len(unique_labels)
    for colours in (TOL_BRIGHT, OKABE_ITO, TOL_MUTED, TABLEAU_CB10):
        if n <= len(colours):
            return dict(zip(unique_labels, colours, strict=False))
    if n in TOL_RAINBOW_INDEX:
        return {
            lab: TOL_RAINBOW_HEX[i]
            for lab, i in zip(unique_labels, TOL_RAINBOW_INDEX[n], strict=True)
        }
    raise ValueError(
        f"categorical_palette: {n} categories; no colour set stays colour-blind safe "
        "past 23. Facet, label directly or lump rare categories."
    )


def palette_for(labels: Iterable[object], pal: Mapping[str, str]) -> list[str]:
    """Look up colours for *labels*; any unknown label raises KeyError."""
    label_strs = [str(label) for label in labels]
    missing = sorted(set(label_strs) - set(pal.keys()))
    if missing:
        raise KeyError(
            f"palette_for: labels not in the palette: {missing}; "
            "add them explicitly or fix the labels."
        )
    return [pal[label] for label in label_strs]


def text_colour(fill: str) -> str:
    """Return '#000000' or '#FFFFFF' for maximum WCAG luminance contrast on *fill*."""
    hex_clean = fill.lstrip("#")
    rgb = [int(hex_clean[i : i + 2], 16) / 255.0 for i in (0, 2, 4)]
    lin = [c / 12.92 if c <= 0.03928 else ((c + 0.055) / 1.055) ** 2.4 for c in rgb]
    lum = 0.2126 * lin[0] + 0.7152 * lin[1] + 0.0722 * lin[2]
    return "#000000" if (lum + 0.05) / 0.05 >= 1.05 / (lum + 0.05) else "#FFFFFF"


def mm_to_in(mm: float) -> float:
    """Convert millimetres to inches."""
    return float(mm) / 25.4


def figsize_mm(width_mm: float, height_mm: float) -> tuple[float, float]:
    """Return ``(width_in, height_in)`` for a journal-column mm size."""
    return (mm_to_in(width_mm), mm_to_in(height_mm))


def n_tick_label(label: object, n: int) -> str:
    """Format a group tick label with ``(n = k)`` on a second line."""
    return f"{label}\n(n = {n:,})"


def wrap_label(text: str, length_mm: float, size_pt: int = FONT_PT["main"]) -> str:
    """Break *text* into lines that fit *length_mm* at *size_pt*."""
    from matplotlib.font_manager import FontProperties
    from matplotlib.textpath import TextToPath

    font = FontProperties(size=size_pt)

    def fits(line: str) -> bool:
        width_pt = TextToPath().get_text_width_height_descent(line, font, False)[0]
        return width_pt <= length_mm / 25.4 * 72.0

    if fits(text):
        return text
    lines = [""]
    for word in re.findall(r"[^\s_]*_+|[^\s_]+", text):
        sep = "" if not lines[-1] or lines[-1].endswith("_") else " "
        if lines[-1] and not fits(lines[-1] + sep + word):
            lines.append(word)
        else:
            lines[-1] += sep + word
    return "\n".join(lines)


def house_rc_params() -> dict[str, Any]:
    """Return matplotlib rcParams for the house figure style."""
    return {
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "font.size": FONT_PT["main"],
        "axes.titlesize": FONT_PT["main"],
        "axes.titleweight": "bold",
        "axes.labelsize": FONT_PT["main"],
        "xtick.labelsize": FONT_PT["main"],
        "ytick.labelsize": FONT_PT["main"],
        "legend.fontsize": FONT_PT["small"],
        "legend.title_fontsize": FONT_PT["main"],
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.major.size": 3.0,
        "ytick.major.size": 3.0,
        "savefig.dpi": 300,
        "figure.dpi": 150,
    }


@contextmanager
def house_rc_context() -> Iterator[None]:
    """Temporarily apply :func:`house_rc_params` around matplotlib figure creation."""
    import matplotlib as mpl

    params: Any = house_rc_params()
    with mpl.rc_context(params):
        yield


def style_axes(ax: Any, *, hide_left: bool = False, hide_bottom: bool = False) -> None:
    """Apply clean classic spines and main font sizes to *ax*."""
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    if hide_left:
        ax.spines["left"].set_visible(False)
    if hide_bottom:
        ax.spines["bottom"].set_visible(False)
    ax.tick_params(axis="both", labelsize=FONT_PT["main"], width=0.6, length=3.0)


def panel_tag(ax: Any, letter: str) -> Any:
    """Place a bold lowercase panel letter at ``FONT_PT['large']`` top-left of *ax*."""
    return ax.annotate(
        letter,
        xy=(0.0, 1.02),
        xycoords="axes fraction",
        xytext=(-6, 4),
        textcoords="offset points",
        ha="right",
        va="bottom",
        fontsize=FONT_PT["large"],
        fontweight="bold",
        annotation_clip=False,
    )


def clipped_text(fig: Any) -> list[str]:
    """Return unclipped visible texts that extend outside *fig*'s canvas."""
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.text import Text

    canvas_agg: Any = FigureCanvasAgg(fig)
    renderer: Any = canvas_agg.get_renderer()
    fig.draw(renderer)
    undrawn: set[int] = set()
    for ax in fig.axes:
        for axis in (ax.xaxis, ax.yaxis):
            low, high = sorted(axis.get_view_interval())
            slack = 1e-9 * max(abs(low), abs(high), 1.0)
            for tick in axis.get_major_ticks() + axis.get_minor_ticks():
                if not low - slack <= tick.get_loc() <= high + slack:
                    undrawn |= {id(tick.label1), id(tick.label2)}
    canvas = fig.bbox.padded(1)
    clipped: list[str] = []
    for text in fig.findobj(Text):
        has_clip = text.get_clip_box() is not None or text.get_clip_path() is not None
        shown = text.get_visible() and text.get_text().strip()
        if not shown or id(text) in undrawn or (text.get_clip_on() and has_clip):
            continue
        box = text.get_window_extent(renderer)
        if not (canvas.contains(box.x0, box.y0) and canvas.contains(box.x1, box.y1)):
            clipped.append(text.get_text())
    return clipped


def check_palette_labels(labels: Sequence[object], pal: Mapping[str, str]) -> list[str]:
    """Validate and return *labels* mapped through *pal* (convenience wrapper)."""
    return palette_for(labels, pal)
