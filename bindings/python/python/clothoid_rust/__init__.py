"""Python access to the independent native Rust port of Clothoids.

Scientific credit belongs to the original Clothoids authors, Enrico
Bertolazzi and Marco Frego, and their contributors. Cite their research.
"""
from ._native import Bounds, Curve, Projection, Sample, fresnel

__all__ = ["Bounds", "Curve", "Projection", "Sample", "fresnel"]
