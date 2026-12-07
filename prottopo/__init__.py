"""prottopo: Declarative protein topology diagrams & ESPript-style annotated MSA SVGs."""
from __future__ import annotations

from .layout import draft_spec, ligand_contacts, ss_from_pymol, topology_figure, validate_spec, wrap_layout
from .msa import msa_ss_figure
from .topology import parse_ss, topology_diagram, topology_svg

__version__ = "0.1.0"

__all__ = [
    "__version__",
    "parse_ss",
    "topology_svg",
    "topology_diagram",
    "ss_from_pymol",
    "draft_spec",
    "validate_spec",
    "wrap_layout",
    "ligand_contacts",
    "topology_figure",
    "msa_ss_figure",
]
