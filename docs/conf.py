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
    "sphinx_design",  # cards and grids on the landing page
    "sphinx_copybutton",  # copy button on code blocks
]

# MyST extensions
myst_enable_extensions = [
    "colon_fence",
    "deflist",
    "tasklist",
]
myst_heading_anchors = 3

templates_path = ["_templates"]
exclude_patterns = [
    "_build",
    "Thumbs.db",
    ".DS_Store",
    # Internal planning / manuscript drafts — not part of the public docs build.
    "manuscript_draft.md",
    "review-*.md",
    "plans/**",
    "handoffs/**",
    "reviews/**",
    "superpowers/**",
    "PUBLICATION_READINESS*.md",
    "IMPLEMENTATION_PLAN.md",
    "ROADMAP.md",
    "reference_panel_research*.md",
    "vignettes/VIGNETTES_PLAN.md",
    "install_runs/**",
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
# Ensembl answers bots with 403 (via its archive redirect) and 10x Genomics
# rate-limits CI with 429; both open in a browser. www.kallistobus.tools serves
# GitHub Pages' *.github.io wildcard certificate (SSLCertVerificationError in linkcheck).
linkcheck_ignore = [
    r"https://github\.com/mdmanurung/ViralScan/(compare|releases/tag)/.*",
    r"https://doi\.org/10\.7326/.*",
    r"https://www\.ensembl\.org/info/.*",
    r"https://www\.10xgenomics\.com/.*",
    r"https://(www\.)?kallistobus\.tools/.*",
    # Badge images: shields.io times out on the PyPI badge while the package is unpublished.
    r"https://img\.shields\.io/.*",
]

# -- Options for HTML output ---------------------------------------------------

html_theme = "scanpydoc"  # the scverse theme, as used by pertpy
html_title = "ViralScan"
html_static_path = ["_static"]
html_show_sphinx = False

html_theme_options = {}

# -- Autodoc configuration -----------------------------------------------------

autodoc_default_options = {
    "members": True,
    "undoc-members": False,
    "show-inheritance": True,
}
autodoc_member_order = "bysource"
add_module_names = False
