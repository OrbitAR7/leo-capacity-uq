"""Calibration and global sensitivity analysis of a source-sink model of the
low Earth orbit (LEO) population.

Modules
-------
model
    Multi-shell, three-species rate equations, integration and equilibria.
collisions
    Collision rate coefficients and collision outcome rules.
breakup
    Fragment counts from the NASA standard breakup model.
atmosphere
    Static exponential atmosphere.
shells
    Altitude shell geometry.
constants
    Physical constants and unit conversions.
data
    Registry of the external data files listed in ``data/manifest.json``,
    with size and SHA-256 verification.
"""

__version__ = "0.1.0"

__all__ = ["__version__"]
