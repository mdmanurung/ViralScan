# Configuration file for the Sphinx documentation builder.
# https://www.sphinx-doc.org/en/master/usage/configuration.html

import sys
from pathlib import Path

# Make the package importable without installing it.
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

# -- Project information -------------------------------------------------------

project = "ViralScan"
copyright = "2025-2026, Leiden University Medical Centre"
author = "Emma Vonk, Mikhael D. Manurung"
repository_url = "https://github.com/mdmanurung/ViralScan"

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
    "sphinx.ext.autosummary",
    "sphinx.ext.napoleon",  # NumPy / Google docstrings
    "sphinx.ext.viewcode",
    "sphinx.ext.intersphinx",
    "sphinx.ext.mathjax",
    "sphinx_autodoc_typehints",  # render type annotations in docs
    "myst_parser",  # Markdown source files
    "nbsphinx",  # Jupyter notebook vignettes
    "sphinx_design",  # cards, grids, and tabs (scvi-tools style)
    "sphinx_copybutton",  # copy button on code blocks
]
autosummary_generate = False

# MyST extensions (aligned with scvi-tools)
myst_enable_extensions = [
    "amsmath",
    "colon_fence",
    "deflist",
    "dollarmath",
    "html_admonition",
    "html_image",
    "tasklist",
]
myst_url_schemes = ("http", "https", "mailto")
myst_heading_anchors = 3

templates_path = ["_templates"]
exclude_patterns = [
    "_build",
    "plans",
    "Thumbs.db",
    ".DS_Store",
    "**.ipynb_checkpoints",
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
    "anndata": ("https://anndata.scverse.org/en/stable/", None),
    "matplotlib": ("https://matplotlib.org/stable/", None),
    "numpy": ("https://numpy.org/doc/stable/", None),
    "pandas": ("https://pandas.pydata.org/docs/", None),
    "python": ("https://docs.python.org/3", None),
    "scanpy": ("https://scanpy.scverse.org/en/stable/", None),
    "scipy": ("https://docs.scipy.org/doc/scipy/", None),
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
    # Oxford Academic (Bioinformatics, Brain) answers bots with 403 although DOIs resolve in a browser.
    r"https://doi\.org/10\.1093/.*",
    r"https://www\.ensembl\.org/info/.*",
    r"https://www\.10xgenomics\.com/.*",
    r"https://(www\.)?kallistobus\.tools/.*",
    # Badge images: shields.io times out on the PyPI badge while the package is unpublished.
    r"https://img\.shields\.io/.*",
]

# -- Options for HTML output (scvi-tools 1.3.3 sphinx-book-theme layout) -------

html_theme = "sphinx_book_theme"
html_title = project
html_static_path = ["_static"]
html_css_files = ["css/override.css"]
html_show_sphinx = False
pygments_style = "default"

html_theme_options = {
    "logo": {
        "image_light": "_static/logo.svg",
        "image_dark": "_static/logo_dark.svg",
        "alt_text": "ViralScan documentation",
    },
    "repository_url": repository_url,
    "use_repository_button": True,
    "use_issues_button": True,
    "use_edit_page_button": False,
    "use_download_button": True,
    "show_prev_next": True,
    "show_toc_level": 1,
    "path_to_docs": "docs/",
    "repository_branch": "main",
    "navigation_with_keys": False,
}

# -- Autodoc & Napoleon configuration ------------------------------------------

autodoc_default_options = {
    "members": True,
    "undoc-members": False,
    "show-inheritance": True,
}
autodoc_member_order = "bysource"
add_module_names = False
napoleon_google_docstring = True
napoleon_numpy_docstring = True
napoleon_include_init_with_doc = False
napoleon_use_rtype = True
napoleon_use_param = True
typehints_defaults = "braces"
