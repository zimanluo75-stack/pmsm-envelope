"""Steady-state torque envelopes for a fictional teaching motor."""

from .model import DriveLimits, Motor, dq_voltage, electromagnetic_torque
from .solver import EnvelopePoint, EnvelopeRow, solve, sweep, write_csv

__all__ = [
    "DriveLimits",
    "Motor",
    "dq_voltage",
    "electromagnetic_torque",
    "EnvelopePoint",
    "EnvelopeRow",
    "solve",
    "sweep",
    "write_csv",
]
