# Configuration file for the Sphinx documentation builder.
# https://www.sphinx-doc.org/en/master/usage/configuration.html

import sys
from pathlib import Path

# Make the package importable without installing it.
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

# -- Project information -------------------------------------------------------

project = "ViralScan"
copyright = "2026, Emma Vonk (Leiden University Medical Centre)"
author = "Emma Vonk"

# Single-source the version from the package (src/viralscan/__init__.py), so the
# docs never advertise a stale release. Fall back gracefully if the import fails.
try:
    from viralscan import __version__ as release
except Exception:  # noqa: BLE001 — a doc build must not hard-fail on version import
    release = "0.0.0"
version = ".".join(release.split(".")[:2])

# -- General configuration -----------------------------------------------------

extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.napoleon",  # NumPy / Google docstrings
    "sphinx.ext.viewcode",
    "sphinx.ext.intersphinx",
    "sphinx_autodoc_typehints",  # render type annotations in docs
    "myst_parser",  # Markdown source files
    "nbsphinx",  # Jupyter notebook vignettes
]

# MyST extensions
myst_enable_extensions = [
    "colon_fence",
    "deflist",
    "tasklist",
]

templates_path = ["_templates"]
exclude_patterns = [
    "_build",
    "Thumbs.db",
    ".DS_Store",
    # Internal planning / manuscript drafts — not part of the public docs build.
    "manuscript_draft.md",
    "review-*.md",
    "write-docs-prompt.md",
    "showcase_runbook.md",
    "plans/**",
    "handoffs/**",
    "reviews/**",
    # Draft retraction notice: not a published page (see notices/README.md).
    "notices/CAT-30_retraction_DRAFT.md",
    "superpowers/**",
    "PUBLICATION_READINESS*.md",
    "IMPLEMENTATION_PLAN.md",
    "ROADMAP.md",
    "reference_panel_research*.md",
    "vignettes/VIGNETTES_PLAN.md",
]

# Source file suffixes (nbsphinx registers .ipynb itself)
source_suffix = {
    ".rst": "restructuredtext",
    ".md": "markdown",
}

# The vignettes include real workflow commands and external downloads. Render
# the saved notebook content in docs builds instead of executing them.
nbsphinx_execute = "never"

# The root document
root_doc = "index"

# Intersphinx — link to external docs
intersphinx_mapping = {
    "python": ("https://docs.python.org/3", None),
    "pandas": ("https://pandas.pydata.org/docs", None),
    "scanpy": ("https://scanpy.readthedocs.io/en/stable", None),
}

# Link checking (`sphinx -W -b linkcheck`). Release compare/tag URLs in the
# changelog 404 until the matching tags are pushed (REL-15 / release step), and
# the ACP journal DOI answers bots with 403 although it resolves in a browser.
linkcheck_ignore = [
    r"https://github\.com/mdmanurung/ViralScan/(compare|releases/tag)/.*",
    r"https://doi\.org/10\.7326/.*",
]

# -- Options for HTML output ---------------------------------------------------

html_theme = "sphinx_rtd_theme"
html_static_path = []

html_theme_options = {
    "logo_only": False,
    "prev_next_buttons_location": "bottom",
    "style_external_links": True,
    "collapse_navigation": True,
    "sticky_navigation": True,
    "navigation_depth": 4,
}

# -- Autodoc configuration -----------------------------------------------------

autodoc_default_options = {
    "members": True,
    "undoc-members": False,
    "show-inheritance": True,
}
autodoc_member_order = "bysource"
add_module_names = False
