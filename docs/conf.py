"""Sphinx configuration for the StarSearch documentation."""

from starsearch import __version__

project = "StarSearch"
author = "João Camacho"
release = __version__
extensions = ["myst_parser", "sphinx.ext.autodoc", "sphinx.ext.napoleon"]
templates_path = ["_templates"]
exclude_patterns = ["_build"]
html_theme = "sphinx_rtd_theme"
html_static_path = ["_static"]
html_logo = "_static/logo_starsearch.png"
