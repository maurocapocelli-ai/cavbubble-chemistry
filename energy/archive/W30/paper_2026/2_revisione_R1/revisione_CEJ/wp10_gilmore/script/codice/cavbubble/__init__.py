"""cavbubble: modello di bolla singola (Keller-Miksis, scambio di vapore, GRI-Mech 3.0) per l'attivazione di CO2 e H2O per cavitazione."""
from .chemistry import post_collapse, select_collapse
from .dynamics import Bubble, Result, acoustic_bubble, mix
from .energy import acoustic_requirement, energy_per_collapse, hydraulic_requirement, implied_bubble_density, merouani_energy_per_collapse
from .forcing import acoustic, hydrodynamic_code, hydrodynamic_profile
from .properties import acoustic_amplitude_from_intensity, bubble_composition_dissolved, bubble_composition_from_gas, henry_solubility, vapour_pressure

__version__ = "1.0"
