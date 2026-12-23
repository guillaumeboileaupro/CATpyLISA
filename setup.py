#!/usr/bin/env python3

from setuptools import setup, find_packages
from setuptools.command.install import install
import os
import subprocess

class CustomInstallCommand(install):
    def run(self):
        install.run(self)
        self.initialize_project()

    def initialize_project(self):
        base_dir = os.getenv("CATpyLISA_BASEDIR", os.getcwd())
        script_path = os.path.join(base_dir, "initialize_project.sh")

        if os.path.isfile(script_path):
            subprocess.check_call(["bash", script_path])
        else:
            print(f"Initialization script not found: {script_path}. Skipping initialization.")

    def run_setup_env(self):
        """
        Executes setup_env.py to configure project paths.
        """
        setup_env_path = os.path.join(os.getcwd(), "setup_env.py")

        if os.path.isfile(setup_env_path):
            subprocess.check_call(["python", setup_env_path])
        else:
            print("setup_env.py not found. Skipping environment setup.")
            

setup(
    name="CATpyLISA",
    version="0.1.0",
    author="Boileau Guillaume",
    author_email="guillaume.boileau@oca.eu",
    description="A Python package for LISA MBHB and GB analysis and visualization tools",
    long_description=open("README.md").read(),
    long_description_content_type="text/markdown",
    url="https://gitlab.oca.eu/gboileau/lisa_l3_tools",
    download_url="https://gitlab.oca.eu/gboileau/lisa_l3_tools",
    packages=find_packages(),
    classifiers=[
        "Programming Language :: Python :: 3",
        "License :: OSI Approved :: GNU General Public License v3 (GPLv3)",
        "Operating System :: OS Independent",
    ],
    python_requires='>=3.7',
    install_requires=[
        "numpy>=1.20.0",
        "matplotlib>=3.3.0",
        "pandas>=1.1.0",
        "h5py>=2.10.0",
        "astropy>=4.2",
        "pyyaml>=5.4.0",
        "scipy>=1.5.0"
    ],
    cmdclass={
        'install': CustomInstallCommand,
    },
    include_package_data=True,
)

"""
from setuptools import setup, find_packages

setup(
    name="CATpyLISA",
    version="0.1.0",
    author="Boileau Guillaume",
    author_email="guillaume.boileau@oca.eu",
    description="A Python package for LISA MBHB analysis and visualization tools",
    long_description=open("README.md").read(),
    long_description_content_type="text/markdown",
    url="https://gitlab.oca.eu/gboileau/lisa_l3_tools",
    download_url="https://gitlab.oca.eu/gboileau/lisa_l3_tools",
    packages=find_packages(include=["GalacticBinaries", "MassiveBinariesBlackHoles"]),
    classifiers=[
        "Programming Language :: Python :: 3",
        "License :: OSI Approved :: GNU General Public License v3 (GPLv3)",
        "Operating System :: OS Independent",
    ],
    python_requires=">=3.7",
    install_requires=[
        "numpy>=1.20.0",
        "matplotlib>=3.3.0",
        "pandas>=1.1.0",
        "h5py>=2.10.0",
        "astropy>=4.2",
        "pyyaml>=5.4.0",
        "scipy>=1.5.0"
    ],
    include_package_data=True,
    license="GNU General Public License v3",
)

"""

"""
from setuptools import setup, find_packages

setup(
    name="CATpyLISA",
    version="0.1.0",
    author="Boileau Guillaume",
    author_email="guillaume.boileau@oca.eu",
    #description="Une description courte du package",
    long_description=open("README.md").read(),
    #long_description_content_type="text/markdown",
    url="https://gitlab.oca.eu/gboileau/lisa_l3_tools",
    download_url="https://gitlab.oca.eu/gboileau/lisa_l3_tools",
    packages=find_packages(),
    classifiers=[
        "Programming Language :: Python :: 3",
        "License :: OSI Approved :: GNU General Public License v3 (GPLv3)",
        "Operating System :: OS Independent",
    ],
    python_requires='>=3.7',
    install_requires=[
        # Liste des dépendances, par ex. "numpy>=1.20.0"
    ],
)
"""
