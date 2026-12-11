"""ε-akışı: çekirdekten zincirle erişilen ε-disklerle grafik altı alan hesabı."""

from .core import (
    DEFAULT_QUAD_SEGS,
    BorderlineWarning,
    DegeneracyWarning,
    EpsilonFlowWarning,
    ResolutionWarning,
)
from .exact import ExactFlowResult, ExactRegion
from .umbra import ReachInfo, reach

__all__ = [
    "DEFAULT_QUAD_SEGS",
    "BorderlineWarning",
    "DegeneracyWarning",
    "EpsilonFlowWarning",
    "ExactFlowResult",
    "ExactRegion",
    "ReachInfo",
    "ResolutionWarning",
    "reach",
]

__version__ = "0.1.0"
