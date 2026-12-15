import csv
import io
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

from pmsm_envelope import (
    DriveLimits, Motor, dq_voltage, electromagnetic_torque, solve, sweep, write_csv,
)

ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = ROOT / "examples" / "teaching_motor.json"


def rpm_for_electrical_speed(omega_e, p=2):
    return 60 * omega_e / (math.tau * p)


def limits_from_phase_peak(current, voltage):
    return DriveLimits(current, voltage * math.sqrt(3))


class Models(unittest.TestCase):
    def test_hand_calculated_signed_dq_model(self):
        m = Motor(2, 0.5, 0.010, 0.020, 0.15)
        n = rpm_for_electrical_speed(100)
        vd, vq = dq_voltage(m, n, -2, 3)
        self.assertAlmostEqual(vd, -7)
        self.assertAlmostEqual(vq, 14.5)
        self.assertAlmostEqual(electromagnetic_torque(m, -2, 3), 1.53)

    def test_voltage_uses_dc_bus_and_phase_peak_not_rms(self):
        v = DriveLimits(10, 120, 0.9).voltage_phase_peak_v
        self.assertAlmostEqual(v, 108 / math.sqrt(3))

    def test_nonfinite_wrong_sign_and_boolean_inputs_are_rejected(self):
        for kwargs in (
            dict(pole_pairs=True), dict(pole_pairs=2.0), dict(rs_ohm=-1),
            dict(ld_h=0), dict(lq_h=float("nan")), dict(pm_flux_wb=float("inf")),
        ):
            p = dict(pole_pairs=2, rs_ohm=0, ld_h=0.01, lq_h=0.01, pm_flux_wb=0.04)
            with self.subTest(kwargs=kwargs), self.assertRaises(ValueError):
                Motor(**(p | kwargs))
        for args in ((0, 30, 1), (2, -1, 1), (2, 30, 1.1), (2, 30, False)):
            with self.subTest(args=args), self.assertRaises(ValueError):
                DriveLimits(*args)
        motor, limits = Motor(2, 0, 0.01, 0.01, 0.04), DriveLimits(2, 30)
        for invalid_speed in (-1, float("inf"), True):
            with self.assertRaises(ValueError):
                solve(motor, limits, invalid_speed)
        for invalid_samples in (8, 9.5, True):
            with self.assertRaises(ValueError):
                solve(motor, limits, 1, id_samples=invalid_samples)


class Envelope(unittest.TestCase):
    m = Motor(2, 0, 0.01, 0.01, 0.04)
    rpm = rpm_for_electrical_speed(1000)

    def test_standstill_current_limit_resistance_free(self):
        row = solve(self.m, limits_from_phase_peak(5, 25), 0)
        self.assertEqual(row.status, "feasible")
        self.assertAlmostEqual(row.maximum.torque_nm, 0.6, places=10)
        self.assertAlmostEqual(row.minimum.torque_nm, -0.6, places=10)
        self.assertEqual(row.maximum.active_limits, "current")
        self.assertEqual(row.maximum.voltage_phase_peak_v, 0)

    def test_standstill_voltage_limit_when_copper_drop_dominates(self):
        motor = Motor(2, 2, 0.01, 0.01, 0.04)
        row = solve(motor, limits_from_phase_peak(5, 4), 0)
        self.assertAlmostEqual(row.maximum.iq_a_peak, 2, places=8)
        self.assertAlmostEqual(row.maximum.torque_nm, 0.24)
        self.assertEqual(row.maximum.active_limits, "voltage")

    def test_two_circle_intersection_analytic(self):
        # At this speed and Rs=0 the voltage ellipse is a circle:
        # (id+4)^2+iq^2<=3^2. Its intersection with id^2+iq^2<=4^2
        # is at id=-23/8. The upper intersection maximizes SPMSM torque.
        row = solve(self.m, limits_from_phase_peak(4, 30), self.rpm)
        d = -23 / 8
        self.assertAlmostEqual(row.maximum.id_a_peak, d, places=6)
        self.assertAlmostEqual(row.maximum.iq_a_peak, math.sqrt(16 - d*d), places=6)
        self.assertEqual(row.maximum.active_limits, "current+voltage")

    def test_voltage_only_circle_top(self):
        row = solve(self.m, limits_from_phase_peak(7, 30), self.rpm)
        self.assertAlmostEqual(row.maximum.id_a_peak, -4, places=6)
        self.assertAlmostEqual(row.maximum.iq_a_peak, 3, places=6)
        self.assertEqual(row.maximum.active_limits, "voltage")

    def test_disjoint_and_tangent_constraints_are_not_confused(self):
        missing = solve(self.m, limits_from_phase_peak(1, 20), self.rpm)
        tangent = solve(self.m, limits_from_phase_peak(1, 30), self.rpm)
        self.assertEqual(missing.status, "infeasible")
        self.assertIsNone(missing.minimum)
        self.assertIsNone(missing.maximum)
        self.assertEqual(tangent.status, "feasible")
        self.assertAlmostEqual(tangent.maximum.id_a_peak, -1, places=6)
        self.assertAlmostEqual(tangent.maximum.torque_nm, 0.0, places=6)
        self.assertEqual(tangent.maximum.active_limits, "current+voltage")

    def test_narrow_negative_only_lens_with_resistance(self):
        m = Motor(2, 1, 0.01, 0.01, 0.04)
        # Minimum voltage over |i|<=1 is 40-sqrt(101).
        v = 40 - math.sqrt(101) + 0.001
        row = solve(m, limits_from_phase_peak(1, v), self.rpm, id_samples=9)
        self.assertEqual(row.status, "feasible")
        self.assertLessEqual(row.minimum.torque_nm, row.maximum.torque_nm)
        self.assertLess(row.maximum.torque_nm, 0)

    def test_reverse_saliency_pick_has_positive_d_axis(self):
        m = Motor(2, 0.1, 0.02, 0.009, 0.04)
        row = solve(m, limits_from_phase_peak(6, 60), 0)
        self.assertGreater(row.maximum.id_a_peak, 0)
        self.assertGreater(row.maximum.torque_nm, 1.5 * m.pole_pairs * m.pm_flux_wb * 6)

    def test_example_constraint_margins_torque_and_grid_consistency(self):
        spec = json.loads(EXAMPLE.read_text())
        m, limits = Motor(**spec["motor"]), DriveLimits(**spec["limits"])
        speeds = (0, 1200, 2300, 3100, 3900, 4400, 5500)
        rows = list(sweep(m, limits, speeds))
        self.assertEqual(rows[-1].status, "infeasible")
        self.assertEqual(rows[0].maximum.active_limits, "current")
        self.assertTrue(any(r.maximum and "voltage" in r.maximum.active_limits for r in rows))
        self.assertNotAlmostEqual(rows[2].maximum.torque_nm, -rows[2].minimum.torque_nm)
        for row in rows[:-1]:
            with self.subTest(speed=row.mechanical_rpm):
                dense = solve(m, limits, row.mechanical_rpm, id_samples=2049)
                for point, reference in ((row.minimum, dense.minimum), (row.maximum, dense.maximum)):
                    self.assertAlmostEqual(point.torque_nm, reference.torque_nm, places=7)
                    self.assertLessEqual(point.current_a_peak, limits.current_peak_a + 1e-9)
                    self.assertLessEqual(point.voltage_phase_peak_v, limits.voltage_phase_peak_v + 1e-9)
                    self.assertAlmostEqual(
                        point.torque_nm,
                        electromagnetic_torque(m, point.id_a_peak, point.iq_a_peak),
                    )
                    self.assertAlmostEqual(
                        point.voltage_phase_peak_v,
                        math.hypot(*dq_voltage(
                            m, row.mechanical_rpm, point.id_a_peak, point.iq_a_peak
                        )),
                    )

    def test_compares_to_independent_2d_feasible_grid(self):
        m = Motor(3, 0.3, 0.006, 0.012, 0.08)
        limits = limits_from_phase_peak(9, 42)
        rpm = 2400
        row = solve(m, limits, rpm)
        # This reference only samples the interior, so it must be enclosed by
        # the solver result, not match it exactly.
        inside = []
        for i in range(-70, 71):
            for j in range(-70, 71):
                d, q = i * 9 / 70, j * 9 / 70
                if math.hypot(d, q) <= 9 and math.hypot(*dq_voltage(m, rpm, d, q)) <= 42:
                    inside.append(electromagnetic_torque(m, d, q))
        self.assertTrue(inside)
        self.assertLessEqual(row.minimum.torque_nm, min(inside) + 1e-8)
        self.assertGreaterEqual(row.maximum.torque_nm, max(inside) - 1e-8)
        self.assertLess(row.maximum.torque_nm - max(inside), 0.12)

    def test_csv_does_not_replace_infeasible_with_zero(self):
        stream = io.StringIO()
        write_csv(sweep(self.m, limits_from_phase_peak(1, 20), (0, self.rpm)), stream)
        data = list(csv.DictReader(io.StringIO(stream.getvalue())))
        self.assertEqual(data[0]["status"], "feasible")
        self.assertEqual(data[1]["status"], "infeasible")
        self.assertEqual(data[1]["max_torque_nm"], "")
        self.assertEqual(data[1]["min_id_a_peak"], "")
        self.assertEqual(float(data[1]["voltage_limit_phase_peak_v"]), 20)


class CLI(unittest.TestCase):
    def call_cli(self, *args):
        return subprocess.run(
            [sys.executable, "-m", "pmsm_envelope", *map(str, args)],
            cwd=ROOT, text=True, capture_output=True, check=False,
        )

    def test_cli_example_stdout(self):
        result = self.call_cli("--config", EXAMPLE)
        self.assertEqual(result.returncode, 0, result.stderr)
        rows = list(csv.DictReader(io.StringIO(result.stdout)))
        self.assertEqual(len(rows), 12)
        self.assertEqual(float(rows[0]["mechanical_rpm"]), 0)
        self.assertEqual(float(rows[-1]["mechanical_rpm"]), 5500)
        self.assertEqual(rows[-1]["status"], "infeasible")

    def test_cli_writes_a_new_file_and_refuses_to_replace_it(self):
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "envelope.csv"
            ok = self.call_cli("--config", EXAMPLE, "--csv", output)
            self.assertEqual(ok.returncode, 0, ok.stderr)
            before = output.read_bytes()
            refused = self.call_cli("--config", EXAMPLE, "--csv", output)
            self.assertEqual(refused.returncode, 2)
            self.assertEqual(output.read_bytes(), before)

    def test_bad_or_duplicate_json_has_no_csv_output(self):
        with tempfile.TemporaryDirectory() as directory:
            config = Path(directory) / "bad.json"
            output = Path(directory) / "out.csv"
            config.write_text('{"motor": {}, "motor": {}}', encoding="utf-8")
            bad = self.call_cli("--config", config, "--csv", output)
            self.assertEqual(bad.returncode, 2)
            self.assertIn("duplicate configuration key", bad.stderr)
            self.assertFalse(output.exists())


if __name__ == "__main__":
    unittest.main()
