"""Package pybary: the barycenter method for direct optimization."""

# -*- coding: utf-8 -*-

from __future__ import annotations

from . import oracles, projections, schedules
from .core import Barycenter, BaryResult, minimize
from .oracles import PartialOracle, averaged
from .parallel import parallel_minimize
from .pybary import bary_batch, bary_recursive
from .scipy_method import scipy_method

__author__ = "Bruno Peixoto"
__email__ = "brunolnetto@gmail.com"

__all__ = [
    "Barycenter",
    "BaryResult",
    "PartialOracle",
    "averaged",
    "bary_batch",
    "bary_recursive",
    "minimize",
    "parallel_minimize",
    "scipy_method",
    "oracles",
    "projections",
    "schedules",
]
