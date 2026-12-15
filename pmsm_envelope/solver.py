"""Solve each speed as a 1-D search over the feasible d-axis interval."""

import csv
from dataclasses import dataclass
import math
from typing import Callable, Iterable, Iterator, TextIO

from .model import DriveLimits, Motor, finite_real


@dataclass(frozen=True)
class EnvelopePoint:
    torque_nm: float
    id_a_peak: float
    iq_a_peak: float
    current_a_peak: float
    voltage_phase_peak_v: float
    active_limits: str


@dataclass(frozen=True)
class EnvelopeRow:
    mechanical_rpm: float
    electrical_rad_per_s: float
    current_limit_a_peak: float
    voltage_limit_phase_peak_v: float
    minimum: EnvelopePoint | None
    maximum: EnvelopePoint | None

    @property
    def status(self) -> str:
        return "feasible" if self.maximum is not None else "infeasible"


def _local_min(fn: Callable[[float], float], a: float, b: float) -> float:
    """Golden-section refinement including both original endpoints."""
    lo, hi = a, b
    invphi = (math.sqrt(5) - 1) / 2
    x = hi - (hi - lo) * invphi
    y = lo + (hi - lo) * invphi
    fx, fy = fn(x), fn(y)
    for _ in range(72):
        if not lo < x < y < hi:
            break
        if fx <= fy:
            hi, y, fy = y, x, fx
            x = hi - (hi - lo) * invphi
            fx = fn(x)
        else:
            lo, x, fx = x, y, fy
            y = lo + (hi - lo) * invphi
            fy = fn(y)
    return min((a, b, x, y, lo + (hi - lo) / 2), key=fn)


def _edge(feasible: Callable[[float], bool], bad: float, good: float) -> float:
    """Return the feasible side of an interval edge, not the infeasible side."""
    if feasible(bad):
        return bad
    for _ in range(72):
        mid = bad + (good - bad) / 2
        if mid == bad or mid == good:
            break
        if feasible(mid):
            good = mid
        else:
            bad = mid
    return good


class _SliceModel:
    """The voltage constraint at fixed id is an interval in iq."""

    def __init__(self, motor: Motor, limits: DriveLimits, omega_e: float):
        self.motor = motor
        self.i = limits.current_peak_a
        self.v = limits.voltage_phase_peak_v
        self.v_eps = 32 * math.ulp(self.v)
        self.w = omega_e
        self.u_d = -omega_e * motor.lq_h
        self.u_q = motor.rs_ohm
        self.u_norm = math.hypot(self.u_d, self.u_q)
        for name, value in (
            ("I_max * Ld", self.i * motor.ld_h),
            ("I_max * Lq", self.i * motor.lq_h),
            ("I_max * Rs", self.i * motor.rs_ohm),
            ("voltage intercept", omega_e * (self.i * motor.ld_h + motor.pm_flux_wb)),
            ("voltage iq coefficient * current limit", self.u_norm * self.i),
            ("torque scale", 1.5 * motor.pole_pairs * self.i
             * (motor.pm_flux_wb + abs(motor.ld_h - motor.lq_h) * self.i)),
        ):
            finite_real(name, value)
        self.ud_unit = self.u_d / self.u_norm if self.u_norm else 0.0
        self.uq_unit = self.u_q / self.u_norm if self.u_norm else 0.0
        self.delta_l = motor.ld_h - motor.lq_h
        self.torque_constant = 1.5 * motor.pole_pairs

    def current_half_width(self, d: float) -> float:
        ratio = min(1.0, abs(d) / self.i)
        return self.i * math.sqrt((1 - ratio) * (1 + ratio))

    def intercept(self, d: float) -> tuple[float, float]:
        return self.u_q * d, self.w * (self.motor.ld_h * d + self.motor.pm_flux_wb)

    def projection(self, vd0: float, vq0: float) -> tuple[float, float]:
        """Return voltage-best iq and signed perpendicular voltage."""
        return (
            -(self.ud_unit * vd0 + self.uq_unit * vq0) / self.u_norm,
            self.uq_unit * vd0 - self.ud_unit * vq0,
        )

    def voltage(self, d: float, q: float) -> float:
        vd0, vq0 = self.intercept(d)
        return math.hypot(vd0 + self.u_d * q, vq0 + self.u_q * q)

    def min_voltage(self, d: float) -> float:
        if not self.u_norm:
            return math.hypot(*self.intercept(d))
        q0, _ = self.projection(*self.intercept(d))
        qmax = self.current_half_width(d)
        return self.voltage(d, max(-qmax, min(q0, qmax)))

    def iq_interval(self, d: float) -> tuple[float, float] | None:
        qmax = self.current_half_width(d)
        if not self.u_norm:
            return (-qmax, qmax) if self.min_voltage(d) <= self.v else None
        q0, vp = self.projection(*self.intercept(d))
        if abs(vp) > self.v + self.v_eps:
            return None
        ratio = min(1.0, abs(vp) / self.v)
        # Multiply before dividing to handle a cancellation at tangency.
        radius = (self.v * math.sqrt((1 - ratio) * (1 + ratio))) / self.u_norm
        qlo, qhi = max(-qmax, q0 - radius), min(qmax, q0 + radius)
        if not (qlo <= qhi and math.isfinite(qlo) and math.isfinite(qhi)):
            # Near tangency, rounding of the projection may separate two equal
            # endpoints. Check the current-constrained minimum itself.
            q = max(-qmax, min(q0, qmax))
            if self.voltage(d, q) > self.v + self.v_eps:
                return None
            return q, q
        return qlo, qhi

    def torque_q_factor(self, d: float) -> float:
        return self.torque_constant * (self.motor.pm_flux_wb + self.delta_l * d)

    def point(self, d: float, q: float) -> EnvelopePoint:
        current, voltage = math.hypot(d, q), self.voltage(d, q)
        active = []
        if current >= self.i * (1 - 2e-8):
            active.append("current")
        if voltage >= self.v * (1 - 2e-8):
            active.append("voltage")
        return EnvelopePoint(
            self.torque_q_factor(d) * q,
            d, q, current, voltage,
            "+".join(active) or "none",
        )


def solve(
    motor: Motor, limits: DriveLimits, mechanical_rpm: float, *, id_samples: int = 257
) -> EnvelopeRow:
    """Find approximate min/max feasible electromagnetic torque at one speed.

    A convex voltage-minimization pass finds the feasible d-axis projection
    before sampling. 'Infeasible' is not encoded as a zero-torque result.
    """
    finite_real("mechanical_rpm", mechanical_rpm)
    if mechanical_rpm < 0:
        raise ValueError("mechanical_rpm must be >= 0 for the envelope")
    if type(id_samples) is not int or id_samples < 9:
        raise ValueError("id_samples must be an integer >= 9")

    w = motor.electrical_speed(mechanical_rpm)
    m = _SliceModel(motor, limits, w)
    center = _local_min(m.min_voltage, -m.i, m.i)
    header = (mechanical_rpm, w, m.i, m.v)
    closest = m.iq_interval(center)
    if closest is None:
        return EnvelopeRow(*header, None, None)
    feasible = lambda d: m.iq_interval(d) is not None
    lo = _edge(feasible, -m.i, center)
    hi = _edge(feasible, m.i, center)
    grid = {
        lo + (hi - lo) * (j / (id_samples - 1))
        for j in range(1, id_samples - 1)
    }
    grid.update((lo, center, hi))
    if m.delta_l:
        sign_change = -motor.pm_flux_wb / m.delta_l
        if lo < sign_change < hi:
            grid.add(sign_change)
    grid = sorted(grid)

    def find_point(direction: int) -> EnvelopePoint:
        # Resolve the best q exactly for each sample because torque is linear in q.
        def best_q(d: float) -> tuple[float, float]:
            qrange = m.iq_interval(d)
            if qrange is None:
                return -math.inf, 0.0
            factor = direction * m.torque_q_factor(d)
            if factor == 0:
                q = max(qrange[0], min(0.0, qrange[1]))
            else:
                q = qrange[1] if factor > 0 else qrange[0]
            return factor * q, q

        scores = [best_q(d)[0] for d in grid]
        best_index = max(range(len(grid)), key=scores.__getitem__)
        best_d, best_value = grid[best_index], scores[best_index]
        for j in range(1, len(grid) - 1):
            left, here, right = scores[j - 1:j + 2]
            if here >= max(left, right) and here > min(left, right):
                d = _local_min(lambda x: -best_q(x)[0], grid[j - 1], grid[j + 1])
                value, _ = best_q(d)
                if value > best_value:
                    best_d, best_value = d, value
        return m.point(best_d, best_q(best_d)[1])

    return EnvelopeRow(*header, find_point(-1), find_point(1))


def sweep(
    motor: Motor, limits: DriveLimits, speeds_rpm: Iterable[float], *,
    id_samples: int = 257,
) -> Iterator[EnvelopeRow]:
    for speed in speeds_rpm:
        yield solve(motor, limits, speed, id_samples=id_samples)


_PREFIX = (
    "mechanical_rpm", "electrical_rad_per_s", "status",
    "current_limit_a_peak", "voltage_limit_phase_peak_v",
)
_POINT_FIELDS = (
    "torque_nm", "id_a_peak", "iq_a_peak", "current_a_peak",
    "voltage_phase_peak_v", "active_limits",
)
CSV_COLUMNS = _PREFIX + tuple(
    f"{side}_{field}" for side in ("min", "max") for field in _POINT_FIELDS
)


def write_csv(rows: Iterable[EnvelopeRow], output: TextIO) -> None:
    """Write schema v1; empty point columns mean infeasible."""
    writer = csv.writer(output, lineterminator="\n")
    writer.writerow(CSV_COLUMNS)
    for row in rows:
        fields = [row.mechanical_rpm, row.electrical_rad_per_s, row.status,
                  row.current_limit_a_peak, row.voltage_limit_phase_peak_v]
        for point in (row.minimum, row.maximum):
            fields.extend(
                [""] * len(_POINT_FIELDS) if point is None
                else [getattr(point, key) for key in _POINT_FIELDS]
            )
        writer.writerow(fields)
