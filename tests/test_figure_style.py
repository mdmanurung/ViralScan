"""Unit tests for the house figure-style helpers."""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pytest

from viralscan._internal.figure_style import (
    FONT_PT,
    PAGE_MM,
    TOL_BRIGHT,
    categorical_palette,
    clipped_text,
    figsize_mm,
    house_rc_context,
    n_tick_label,
    palette_for,
    panel_tag,
    style_axes,
    text_colour,
)


def test_categorical_palette_sizes_and_overflow() -> None:
    pal2 = categorical_palette(["a", "b"])
    assert list(pal2.values()) == TOL_BRIGHT[:2]
    pal23 = categorical_palette([f"L{i}" for i in range(23)])
    assert len(set(pal23.values())) == 23
    with pytest.raises(ValueError, match="past 23"):
        categorical_palette([f"L{i}" for i in range(24)])


def test_palette_for_rejects_unknown_label() -> None:
    pal = {"ctrl": "#4477AA", "stim": "#EE6677"}
    assert palette_for(["stim", "ctrl"], pal) == ["#EE6677", "#4477AA"]
    with pytest.raises(KeyError, match="unknown"):
        palette_for(["ctrl", "unknown"], pal)


def test_text_colour_wcag_contrast() -> None:
    assert text_colour("#000000") == "#FFFFFF"
    assert text_colour("#F0E442") == "#000000"


def test_house_rc_context_and_clipped_text() -> None:
    with house_rc_context():
        assert plt.rcParams["pdf.fonttype"] == 42
        assert plt.rcParams["ps.fonttype"] == 42
        assert plt.rcParams["font.size"] == FONT_PT["main"]
        fig, ax = plt.subplots(figsize=figsize_mm(PAGE_MM["single"], 65), layout="constrained")
        ax.plot([0, 1], [0, 1])
        ax.set_xlabel("Host molecules")
        ax.set_ylabel("Viral molecules")
        panel_tag(ax, "a")
        style_axes(ax)
        assert not ax.spines["top"].get_visible()
        assert not ax.spines["right"].get_visible()
        assert clipped_text(fig) == []
        plt.close(fig)


def test_clipped_text_detects_off_canvas_label() -> None:
    with house_rc_context():
        fig, ax = plt.subplots(figsize=figsize_mm(PAGE_MM["single"], 60))
        ax.text(-0.5, 0.5, "OFF_CANVAS_LABEL", transform=fig.transFigure)
        assert "OFF_CANVAS_LABEL" in clipped_text(fig)
        plt.close(fig)


def test_n_tick_label() -> None:
    assert n_tick_label("Called cells", 1200) == "Called cells\n(n = 1,200)"
