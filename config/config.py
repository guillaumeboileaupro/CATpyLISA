#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu May 22 16:54:26 2025

@author: dsalabert
"""
import os
from dotenv import load_dotenv

# Load the correct .env file
ENV = os.getenv("ENV", "dev")  # Par défaut, charge l'environnement dev
dotenv_path = f"/home/dsalabert/Workspace/lisa/lisa_debug/.env.{ENV}"
load_dotenv(dotenv_path)

class BaseConfigEnv:
    DEBUG = os.getenv("DEBUG", "False") == "True"
    PROD = os.getenv("PROD", "False") == "True"
    SITE_URL = os.getenv("SITE_URL")
    TAP_URL = os.getenv("TAP_URL")
    DEFAULT_CATALOG = os.getenv("DEFAULT_CATALOG")
    FOLLOWUPOIFITS_CATALOG = os.getenv("FOLLOWUPOIFITS_CATALOG")
    OIDB_URL = os.getenv("OIDB_URL")

class BaseConfig:
    DEBUG = True
    PROD = False
    SITE_URL = "LISA-url"
    TAP_URL = "LISA-tap"
    DEFAULT_CATALOG = "LISA-cat"
    DB_URL = "LISA-db"
    PROJECTDIR = "/home/dsalabert/Workspace/lisa/lisa_l3_tools"
    SUBMISSION_DIR = "/home/dsalabert/Workspace/lisa/lisa_submissions"
    PRODUCT_DIR = "/home/dsalabert/Workspace/lisa/lisa_products"
    
    SUBMISSION_CONSTANTS = \
         {"apc-l2it": {"C_fdot_Lower": 1e-5, "C_fdot_Upper": 1.25e-6, "snr_threshold": 7, "fdot_slope_lower": 15 / 3, "fdot_slope_upper": 11 / 3},
          "eth": {"C_fdot_Lower": -5e-6, "C_fdot_Upper": 0.82e-6, "snr_threshold": 2, "fdot_slope_lower": 13 / 3, "fdot_slope_upper": 11 / 3},
         "Gee-moo": {"C_fdot_Lower": 1e-5, "C_fdot_Upper": 1.25e-6, "snr_threshold": 7, "fdot_slope_lower": 13 / 3, "fdot_slope_upper": 11 / 3},
         "msfc-montana": {"C_fdot_Lower": -5e-6, "C_fdot_Upper": 1.0e-6, "snr_threshold": 7, "fdot_slope_lower": 13 / 3, "fdot_slope_upper": 11 / 3},
         "erebor": {"C_fdot_Lower": 1.2e-5, "C_fdot_Upper": 1.35e-6, "snr_threshold": 7, "fdot_slope_lower": 15 / 3, "fdot_slope_upper": 11 / 3}}
    
    TEAMS = ['APC', 'ETH']
    
# Select the appropriate configuration depending on the environment
config = BaseConfig()