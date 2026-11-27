"""Executable decision contract for the osteosarcoma CAR-T target prioritization pilot.

Every scientific rule and threshold comes from config/decision_contract.yaml and
config/liability_tiers.yaml through `contract.load()`; nothing is hard-coded here.
"""
from . import benchmarks, contract, evidence, gate, hsc, tumor   # noqa: F401

__all__ = ["benchmarks", "contract", "evidence", "gate", "hsc", "tumor"]
