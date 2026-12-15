"""Amplitude-invariant d/q model for balanced sinusoidal quantities."""

from dataclasses import dataclass
import math
from numbers import Real


def finite_real(name: str, value: object) -> None:
    try:
        valid = (
            isinstance(value, Real)
            and not isinstance(value, bool)
            and math.isfinite(value)
        )
    except OverflowError:
        valid = False
    if not valid:
        raise ValueError(f"{name} must be a finite real number")


@dataclass(frozen=True)
class Motor:
    """Constant parameters. Resistance is phase resistance, not line-to-line."""

    pole_pairs: int
    rs_ohm: float
    ld_h: float
    lq_h: float
    pm_flux_wb: float

    def __post_init__(self) -> None:
        if type(self.pole_pairs) is not int or self.pole_pairs < 1:
            raise ValueError("pole_pairs must be a positive integer")
        finite_real("pole_pairs", self.pole_pairs)
        for name in ("rs_ohm", "ld_h", "lq_h", "pm_flux_wb"):
            finite_real(name, getattr(self, name))
        if self.rs_ohm < 0 or self.pm_flux_wb < 0:
            raise ValueError("rs_ohm and pm_flux_wb must be >= 0")
        if self.ld_h <= 0 or self.lq_h <= 0:
            raise ValueError("ld_h and lq_h must be > 0")

    def electrical_speed(self, mechanical_rpm: float) -> float:
        """Electrical rad/s from mechanical rpm; signed for model evaluations."""
        finite_real("mechanical_rpm", mechanical_rpm)
        speed = self.pole_pairs * (mechanical_rpm * (math.tau / 60))
        finite_real("electrical speed (rad/s)", speed)
        return speed


@dataclass(frozen=True)
class DriveLimits:
    """Current magnitude in phase peak A; voltage from ideal linear SVPWM."""

    current_peak_a: float
    dc_bus_v: float
    voltage_utilization: float = 1.0

    def __post_init__(self) -> None:
        for name in ("current_peak_a", "dc_bus_v", "voltage_utilization"):
            finite_real(name, getattr(self, name))
        if self.current_peak_a <= 0 or self.dc_bus_v <= 0:
            raise ValueError("current_peak_a and dc_bus_v must be > 0")
        if not 0 < self.voltage_utilization <= 1:
            raise ValueError("voltage_utilization must be in (0, 1]")
        if self.voltage_phase_peak_v <= 0:
            raise ValueError("voltage limit is too small to represent")

    @property
    def voltage_phase_peak_v(self) -> float:
        return (self.dc_bus_v / math.sqrt(3)) * self.voltage_utilization


def dq_voltage(
    motor: Motor, mechanical_rpm: float, id_a_peak: float, iq_a_peak: float
) -> tuple[float, float]:
    """Return steady (vd, vq) in phase-peak V, not RMS or line-to-line."""
    for name, value in (("id_a_peak", id_a_peak), ("iq_a_peak", iq_a_peak)):
        finite_real(name, value)
    w = motor.electrical_speed(mechanical_rpm)
    vd = motor.rs_ohm * id_a_peak - (w * motor.lq_h) * iq_a_peak
    vq = motor.rs_ohm * iq_a_peak + w * (motor.ld_h * id_a_peak + motor.pm_flux_wb)
    finite_real("vd", vd)
    finite_real("vq", vq)
    return vd, vq


def electromagnetic_torque(motor: Motor, id_a_peak: float, iq_a_peak: float) -> float:
    """Return signed electromagnetic torque in N·m (not shaft load torque)."""
    for name, value in (("id_a_peak", id_a_peak), ("iq_a_peak", iq_a_peak)):
        finite_real(name, value)
    torque = (1.5 * motor.pole_pairs) * (
        motor.pm_flux_wb + (motor.ld_h - motor.lq_h) * id_a_peak
    ) * iq_a_peak
    finite_real("electromagnetic torque", torque)
    return torque
