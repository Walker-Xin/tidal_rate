"""SI constants. Solar values follow IAU 2015 Resolution B3."""
from dataclasses import dataclass

C_SI = 299_792_458.0          # speed of light [m s^-1], exact
GM_SUN_SI = 1.3271244e20      # nominal solar mass parameter (GM)_sun^N [m^3 s^-2], IAU 2015 B3
R_SUN_SI = 6.957e8            # nominal solar radius R_sun^N [m], IAU 2015 B3
AU_SI = 149_597_870_700.0     # astronomical unit [m], IAU 2012 B2 (exact)
PARSEC_SI = AU_SI * 648_000 / 3.141592653589793   # parsec [m], IAU 2015 B2
JULIAN_YEAR_SI = 365.25 * 86_400.0                # Julian year [s]


@dataclass(frozen=True)
class Star:
    """A star in solar units with the disruption calibration eta.

    Disruption requires the stretching tidal eigenvalue to exceed
    eta * G M_star / R_star^3 (self-gravity acceleration eta G M_star / R_star^2).
    """
    mass: float = 1.0
    radius: float = 1.0
    eta: float = 1.0


SOLAR_STAR = Star()  # solar-type star, eta = 1
