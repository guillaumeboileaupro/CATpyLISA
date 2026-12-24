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
release = '0.1.0'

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
autodoc_member_order = 'bysource'  # Maintain the order of members as in the source code

templates_path = ['_templates']  # Directory for custom templates
exclude_patterns = []            # List of patterns to exclude from the build

# -- Options for HTML output -------------------------------------------------
#html_theme = 'alabaster'  # Theme for the HTML documentation
html_theme = "sphinx_rtd_theme"        
html_static_path = ['_static']    # Directory for static assets like CSS and images
html_logo = "../../assets/logo.svg"  # approved logo (CAT-16)
html_css_files = ['custom.css']
