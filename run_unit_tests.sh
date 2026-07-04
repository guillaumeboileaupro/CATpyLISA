#!/bin/sh
pip install pytest pytest-cov pytest-html
pytest -v test --doctest-modules --cov=GalacticBinaries --cov-report term --cov-report html:reports/coverage.html --cov-report xml:reports/coverage.xml --html=reports/junit.html --junitxml=reports/junit.xml

