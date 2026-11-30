import contextlib
import io
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from cmnw24_ring.cli import main


class Table5CliTests(unittest.TestCase):
    def test_params_command_reports_dimensions_without_gpu(self):
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            main(["table5-params"])
        self.assertIn('"scalar_L": 33554432', output.getvalue())
        self.assertIn('"ring_L": 131072', output.getvalue())

    def test_cuda_command_requires_explicit_backend_and_limits(self):
        with self.assertRaises(SystemExit) as err:
            main(["table5-small"])
        self.assertEqual(err.exception.code, 2)

    def test_plan_is_available_without_cuda(self):
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            main(["table5-plan", "--preset", "table5-inspired-tiny"])
        self.assertIn('"gpu_peak_bytes"', output.getvalue())

    def test_static_plan_rejects_invalid_session_count(self):
        from cmnw24_ring.table5_experiments import table5_memory_plan
        from cmnw24_ring.table5_profile import tiny_profile
        for value in (0, -1, 1.5):
            with self.assertRaises(ValueError):
                table5_memory_plan(tiny_profile(), value)

    def test_invalid_budget_is_rejected_before_cuda_import(self):
        with self.assertRaises(SystemExit) as err:
            main(["table5-small", "--backend", "cuda", "--budget", "nan",
                  "--mem-gb", "1", "--gpu-gb", "1", "--out", "results/table5-invalid.json"])
        self.assertIn("有限", str(err.exception))

    def test_small_command_fails_for_incomplete_or_missing_success_gates(self):
        for result in ({"completed": False, "aborted": "TimeBudget"}, {"completed": True}):
            with patch("cmnw24_ring.table5_experiments.run_table5_tiny", return_value=result):
                with self.assertRaises(SystemExit):
                    main(["table5-small", "--backend", "cuda", "--budget", "1",
                          "--mem-gb", "1", "--gpu-gb", "1", "--out", "results/x.json"])

    def test_small_command_reports_runner_errors_without_traceback(self):
        # 予算超過・CuPy 不在・資源不足などの通常の運用ミスを生の traceback で出さない。
        for error in (ValueError("predicted memory exceeds explicit budget"),
                      ValueError("output must be a new path in an existing repository directory"),
                      ImportError("No module named 'cupy'"),
                      RuntimeError("CUDA driver unavailable"),
                      MemoryError("現在の GPU 空き容量が不足")):
            with self.subTest(error=type(error).__name__):
                with patch("cmnw24_ring.table5_experiments.run_table5_tiny", side_effect=error):
                    with self.assertRaises(SystemExit) as err:
                        main(["table5-small", "--backend", "cuda", "--budget", "1",
                              "--mem-gb", "1", "--gpu-gb", "1", "--out", "results/x.json"])
                self.assertIn(str(error), str(err.exception))

    def test_scale_dispatch_uses_profile_sessions_and_requires_all_gates(self):
        from cmnw24_ring.table5_profile import l25_profile

        with tempfile.TemporaryDirectory(dir="results") as temp_dir:
            out = str(Path(temp_dir) / "scale.json")
            success = {"completed": True, "full_experiment_completed": True,
                       "table5_bridge_gate": True}
            with patch("cmnw24_ring.table5_experiments.run_table5_cuda", return_value=success) as run:
                output = io.StringIO()
                with contextlib.redirect_stdout(output):
                    main(["table5-scale", "--backend", "cuda", "--seed", "0",
                          "--budget", "1", "--mem-gb", "16", "--gpu-gb", "5", "--out", out])
            run.assert_called_once_with(l25_profile(), 0, l25_profile().K + 2, 1.0, 16.0, 5.0,
                                        out, pilot=False)

            for result in (
                {"completed": False, "full_experiment_completed": True, "table5_bridge_gate": True},
                {"completed": True, "full_experiment_completed": False, "table5_bridge_gate": True},
                {"completed": True, "full_experiment_completed": True, "table5_bridge_gate": False},
            ):
                with patch("cmnw24_ring.table5_experiments.run_table5_cuda", return_value=result):
                    with self.assertRaises(SystemExit):
                        main(["table5-scale", "--backend", "cuda", "--seed", "0",
                              "--budget", "1", "--mem-gb", "16", "--gpu-gb", "5", "--out", out])

    def test_table5_modes_reject_inapplicable_options_and_validate_pilot_bounds(self):
        for args in (
            ["--sessions", "1"],
            ["--extra", "0"],
        ):
            command = "table5-scale" if args[0] == "--sessions" else "table5-pilot"
            with self.assertRaises(SystemExit) as err:
                main([command, "--backend", "cuda", "--seed", "0", "--budget", "1",
                      "--mem-gb", "1", "--gpu-gb", "1", "--out", "results/unused.json", *args])
            self.assertEqual(err.exception.code, 2)

        for sessions in (0, 4):
            with self.assertRaises(SystemExit):
                main(["table5-pilot", "--backend", "cuda", "--seed", "0", "--sessions",
                      str(sessions), "--budget", "1", "--mem-gb", "1", "--gpu-gb", "1",
                      "--out", "results/unused.json"])

    def test_pilot_requires_completed_non_full_result(self):
        with tempfile.TemporaryDirectory(dir="results") as temp_dir:
            out = str(Path(temp_dir) / "pilot.json")
            for result in (
                {"completed": False, "full_experiment_completed": False},
                {"completed": True, "full_experiment_completed": True},
            ):
                with patch("cmnw24_ring.table5_experiments.run_table5_cuda", return_value=result):
                    with self.assertRaises(SystemExit):
                        main(["table5-pilot", "--backend", "cuda", "--seed", "0", "--sessions", "1",
                              "--budget", "1", "--mem-gb", "1", "--gpu-gb", "1", "--out", out])


if __name__ == "__main__":
    unittest.main()
