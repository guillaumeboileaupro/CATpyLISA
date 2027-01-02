import os
import sys

# -- Path setup --------------------------------------------------------------
# Add the project directories to sys.path to enable Sphinx to find the modules
sys.path.insert(0, os.path.abspath('../../src'))  # catpylisa package (src/ layout)
sys.path.insert(0, os.path.abspath('../../'))  # project root
sys.path.insert(0, os.path.abspath('../../GalacticBinaries'))  # Path to `GalacticBinaries` folder
sys.path.insert(0, os.path.abspath('../../MassiveBinariesBlackHoles'))  # Path to `MassiveBinariesBlackHoles` folder

# -- Project information -----------------------------------------------------
project = 'CATpyLISA'
copyright = '2024, Guillaume Boileau'
author = 'Guillaume Boileau'
import re as _re
# Version from pyproject.toml, so the docs cannot drift from the package (CAT-17).
release = _re.search(r'^version = "([^"]+)"', open(os.path.join(os.path.dirname(__file__), "../../pyproject.toml"), encoding="utf-8").read(), _re.M).group(1)
version = release

# -- General configuration ---------------------------------------------------
extensions = [
    'sphinx.ext.autodoc',       # Automatically documents modules and classes
    'sphinx.ext.napoleon',      # Supports Google-style and NumPy-style docstrings
    'sphinx.ext.viewcode',      # Adds links to source code
    'sphinx.ext.intersphinx',   # Links to external project documentation
]

# Napoleon settings (for Google-style or NumPy-style docstrings)
napoleon_google_docstring = True
napoleon_numpy_docstring = True
napoleon_include_init_with_doc = True
napoleon_include_private_with_doc = False
napoleon_include_special_with_doc = True
napoleon_use_admonition_for_examples = False
napoleon_use_param = True
napoleon_use_rtype = True

# autodoc configuration (how Python members are documented)
autodoc_default_options = {
    'members': True,              # Include class and module members
    'undoc-members': True,        # Include members without docstrings
    'private-members': False,     # Exclude private members (e.g., _example)
    'special-members': '__init__', # Include special methods like __init__
    'show-inheritance': True,     # Show base classes in class documentation
}
autodoc_member_order = 'bysource'

# The documentation build does not install the scientific stack (CAT-17): the
# heavy third-party imports are mocked so autodoc can read signatures and
# docstrings. PyYAML is real (requirements/docs.txt).
autodoc_mock_imports = [
    "numpy", "scipy", "pandas", "matplotlib", "astropy", "healpy", "h5py",
    "ldc", "lisacattools", "lisaconstants", "lisaorbits", "fastgb", "lisabeta",
    "sklearn", "seaborn", "corner", "bokeh", "tqdm", "sympy", "xarray", "acor",
    "tables", "ligo", "catpylisa.constants",
]

# The legacy scientific modules read a config.yaml at import time (CAT-11):
# give them a throw-away one unless the builder already set CATPYLISA_CONFIG.
if not os.environ.get("CATPYLISA_CONFIG"):
    import tempfile as _tempfile
    _cfg_dir = _tempfile.mkdtemp(prefix="catpylisa-docs-")
    _cfg = os.path.join(_cfg_dir, "config.yaml")
    with open(_cfg, "w", encoding="utf-8") as _fh:
        _fh.write(f"project_root: {_cfg_dir}\nworkdir: {_cfg_dir}\n")
    os.environ["CATPYLISA_CONFIG"] = _cfg  # Maintain the order of members as in the source code

templates_path = ['_templates']  # Directory for custom templates
exclude_patterns = []            # List of patterns to exclude from the build

# -- Options for HTML output -------------------------------------------------
#html_theme = 'alabaster'  # Theme for the HTML documentation
html_theme = "sphinx_rtd_theme"        
html_static_path = ['_static']    # Directory for static assets like CSS and images
html_logo = "../../assets/logo.svg"  # approved logo (CAT-16)
html_css_files = ['custom.css']
