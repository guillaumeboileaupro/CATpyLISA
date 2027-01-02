"""Physical constants of the package, taken from GW-Constants (CAT-22).

Every analysis module uses these values. Observation time, arm length and
noise levels are analysis parameters and stay where they are used.

``HISTORICAL`` holds the rounded values of release 0.2.0 and earlier, only to
reproduce older numbers, for example::

    prior.update_constants(HISTORICAL)
"""

from types import MappingProxyType

try:
    from gw_constants import C_M_S, G_M3_KG_S2, PC_M, SOLAR_NOMINAL_GM_M3_S2
except ImportError as error:
    raise ImportError(
        "catpylisa.gb and catpylisa.mbhb need the gw-constants package; "
        "install it from requirements/build-from-source.txt (see README)"
    ) from error

C = C_M_S  # m/s
G = G_M3_KG_S2  # m^3/kg/s^2
MSUN = SOLAR_NOMINAL_GM_M3_S2 / G_M3_KG_S2  # kg, IAU 2015 nominal G*Msun over G
PC = PC_M  # m, IAU 2015

HISTORICAL = MappingProxyType({"c": 299792458, "G": 6.67430e-11, "Msun": 1.98847e30, "pc": 3.086e16})
