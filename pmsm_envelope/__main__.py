"""CLI for the fictional teaching-motor project."""

import argparse
import json
from pathlib import Path
import sys

from .model import DriveLimits, Motor, finite_real
from .solver import sweep, write_csv


def _unique_object(pairs):
    obj = {}
    for key, value in pairs:
        if key in obj:
            raise ValueError(f"duplicate configuration key: {key}")
        obj[key] = value
    return obj


def _keys(obj, name, required, optional=()):
    if not isinstance(obj, dict):
        raise ValueError(f"{name} must be a JSON object")
    unknown = obj.keys() - set(required) - set(optional)
    missing = set(required) - obj.keys()
    if unknown or missing:
        raise ValueError(
            f"{name}: missing keys {sorted(missing)}; unknown keys {sorted(unknown)}"
        )
    return obj


def _read_config(path: Path):
    raw = json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=_unique_object)
    _keys(raw, "configuration", ("motor", "limits", "sweep"))
    motor = Motor(**_keys(
        raw["motor"], "motor", ("pole_pairs", "rs_ohm", "ld_h", "lq_h", "pm_flux_wb")
    ))
    limits = DriveLimits(**_keys(
        raw["limits"], "limits", ("current_peak_a", "dc_bus_v"), ("voltage_utilization",)
    ))
    spec = _keys(
        raw["sweep"], "sweep", ("start_rpm", "stop_rpm", "points"), ("id_samples",)
    )
    start, stop, points = spec["start_rpm"], spec["stop_rpm"], spec["points"]
    finite_real("start_rpm", start)
    finite_real("stop_rpm", stop)
    if not 0 <= start <= stop:
        raise ValueError("sweep requires 0 <= start_rpm <= stop_rpm")
    if type(points) is not int or not 1 <= points <= 10_001:
        raise ValueError("points must be an integer in [1, 10001]")
    if points == 1 and start != stop:
        raise ValueError("use equal start_rpm and stop_rpm for a one-point sweep")
    if points > 1 and start == stop:
        raise ValueError("equal endpoints require a one-point sweep")
    samples = spec.get("id_samples", 257)
    if type(samples) is not int or not 9 <= samples <= 16_385:
        raise ValueError("id_samples must be an integer in [9, 16385]")
    speeds = (
        [start] if points == 1
        else [start, *(start + (stop - start) * (j / (points - 1))
                        for j in range(1, points - 1)), stop]
    )
    return motor, limits, speeds, samples


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="Steady-state teaching PMSM torque envelope")
    ap.add_argument("--config", type=Path, required=True, help="JSON with explicit SI units")
    ap.add_argument("--csv", default="-", help="destination CSV file; '-' means stdout")
    args = ap.parse_args(argv)
    try:
        motor, limits, speeds, samples = _read_config(args.config)
        # Evaluate before creating or truncating a destination so a validation
        # failure cannot leave a misleading partial CSV.
        rows = list(sweep(motor, limits, speeds, id_samples=samples))
        if args.csv == "-":
            write_csv(rows, sys.stdout)
        else:
            output = Path(args.csv)
            if output.resolve() == args.config.resolve():
                raise ValueError("CSV output may not overwrite the configuration")
            # Exclusive creation prevents accidental loss of a user's file.
            with output.open("x", newline="", encoding="utf-8") as fh:
                write_csv(rows, fh)
    except (OSError, ValueError, OverflowError) as exc:
        ap.exit(2, f"pmsm_envelope: {exc}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
