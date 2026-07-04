#!/usr/bin/env python3

from setuptools import setup, find_packages
from setuptools.command.install import install
import os
import subprocess

setup(
    name="catpylisa",
    version="0.1.0",
    author="Boileau Guillaume",
    author_email="guillaume.boileau@oca.eu",
    description="A Python package for LISA MBHB and GB analysis and visualization tools",
    long_description=open("README.md").read(),
    long_description_content_type="text/markdown",
    url="https://gitlab.oca.eu/gboileau/lisa_l3_tools",
    download_url="https://gitlab.oca.eu/gboileau/lisa_l3_tools",
    #packages=find_packages(),
    classifiers=[
        "Programming Language :: Python :: 3",
        "License :: OSI Approved :: GNU General Public License v3 (GPLv3)",
        "Operating System :: OS Independent",
    ],
    python_requires='>=3.7',
    install_requires=[
    ],
    include_package_data=True,
)
