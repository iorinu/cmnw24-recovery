"""binding 調査 CLI のテスト（小規模 smoke・新規ファイル限定の保存・上限の拒否）。"""

import contextlib
import io
import json
import tempfile
import unittest
from pathlib import Path

from cmnw24_recovery import binding as B
from cmnw24_recovery import binding_cli as CLI

TINY = ["--q", "5", "--r", "2", "--ell", "1", "--delta", "2"]


def run(argv):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        CLI.main(argv)
    return buf.getvalue()


class TestBindingCLI(unittest.TestCase):
    def test_large_estimate_and_game_b_invalid_parameters_are_safe(self):
        out = run(["estimate", *TINY, "--ell", "10001"])
        self.assertIn("unknown", out.lower())
        with self.assertRaises(SystemExit):
            run(["game-b", *TINY, "--ell", "129", "--extra", str(-(2**128)), "--max-candidates", "1"])

    def test_game_a_preflight_precedes_random_setup(self):
        args = ["game-a", "--q", "5", "--n", "10000", "--r", "2", "--kappa", "1",
                "--tau", "1", "--ell", "0", "--delta", "2"]
        from unittest import mock
        with mock.patch.object(B, "random_setup", side_effect=AssertionError("setup before preflight")):
            with self.assertRaises(SystemExit):
                run(args)

    def test_survey_preflight_precedes_random_setup(self):
        from unittest import mock
        args = ["survey", "--q", "5", "--n", "10000", "--r", "2", "--kappa", "1",
                "--tau", "1", "--ell", "0", "--delta", "2"]
        with mock.patch.object(B, "random_setup", side_effect=AssertionError("setup before preflight")):
            with self.assertRaises(SystemExit):
                run(args)

    def test_survey_cli_rejects_nonfinite_or_nonpositive_total_time(self):
        for limit in ("nan", "inf", "-1", "0"):
            with self.subTest(limit=limit), self.assertRaises(SystemExit):
                run(["survey", *TINY, "--total-time-limit", limit])

    def test_estimate_prints_space(self):
        out = run(["estimate", *TINY, "--max-candidates", "100"])
        self.assertIn("q^L = 625", out)
        self.assertIn("canonical_openings_only", out)

    def test_estimate_large_k_prints(self):
        out = run(["estimate", "--q", str(2**61 - 1), "--n", "4", "--kappa", "16", "--ell", "0",
                   "--delta", str(2**31), "--max-candidates", "10"])
        self.assertIn("誕生日目安 ≈ 2^", out)
        self.assertLess(max(len(line) for line in out.splitlines()), 400)  # 巨大整数を文字列化しない

    def test_estimate_extreme_ell_cli_does_not_overflow(self):
        for ell in (1024, 1010):
            with self.subTest(ell=ell):
                out = run(["estimate", *TINY, "--ell", str(ell), "--max-candidates", "1"])
                self.assertIn("Commit 乗算", out)
                self.assertIn("MiB", out)

    def test_game_b_warns_soft_time_limit(self):
        out = run(["game-b", *TINY, "--seed", "0", "--extra", "4"])
        self.assertIn("ソフト", out)

    def test_example(self):
        out = run(["example"])
        self.assertIn("binding_broken=True", out)
        self.assertIn("adversarial_weak_A", out)
        self.assertIn("手選び", out)

    def test_game_a_saves_new_json_and_refuses_overwrite(self):
        with tempfile.TemporaryDirectory() as d:
            out = Path(d) / "sub" / "a.json"
            text = run(["game-a", *TINY, "--setup-seed", "0", "--out", str(out), "--progress-every", "1"])
            self.assertIn("outcome=", text)
            data = json.loads(out.read_text())
            self.assertEqual(data["game"], "A")
            self.assertEqual(data["setup"]["kind"], "random_setup")
            self.assertIn("argv", data["run_info"])
            prog = Path(str(out) + ".progress.jsonl")
            self.assertTrue(prog.exists())
            before = out.read_bytes(), prog.read_bytes()
            with self.assertRaises(SystemExit) as cm:
                run(["game-a", *TINY, "--setup-seed", "1", "--out", str(out)])
            self.assertNotEqual(cm.exception.code, 0)
            self.assertEqual((out.read_bytes(), prog.read_bytes()), before)

    def test_existing_progress_file_blocks_run(self):
        with tempfile.TemporaryDirectory() as d:
            out = Path(d) / "a.json"
            prog = Path(str(out) + ".progress.jsonl")
            prog.write_text("keep\n")
            with self.assertRaises(SystemExit):
                run(["game-a", *TINY, "--out", str(out)])
            self.assertFalse(out.exists())
            self.assertEqual(prog.read_text(), "keep\n")

    def test_weak_A_is_labeled(self):
        with tempfile.TemporaryDirectory() as d:
            out = Path(d) / "w.json"
            run(["game-a", "--q", "5", "--r", "2", "--ell", "0", "--delta", "2",
                 "--weak-A-json", "[[1,1,0,0,0,0]]", "--weak-A-note", "test", "--out", str(out)])
            data = json.loads(out.read_text())
            self.assertEqual(data["setup"]["kind"], "adversarial_weak_A")
            self.assertFalse(data["counts_toward_random_setup_rate"])

    def test_survey_and_game_b(self):
        with tempfile.TemporaryDirectory() as d:
            s = Path(d) / "s.json"
            run(["survey", *TINY, "--setup-seed-start", "0", "--trials", "3", "--out", str(s)])
            data = json.loads(s.read_text())
            self.assertEqual(data["setup_seeds"], [0, 1, 2])
            self.assertEqual(data["trials"], 3)
            b = Path(d) / "b.json"
            text = run(["game-b", *TINY, "--seed", "0", "--extra", "4", "--tamper", "0", "--out", str(b)])
            data = json.loads(b.read_text())
            self.assertEqual(data["game"], "B")
            self.assertEqual(data["attack"]["rejected"], [0])
            self.assertIn("truth_check", data)
            self.assertIn("outcome=", text)

    def test_invalid_config_creates_no_files(self):
        with tempfile.TemporaryDirectory() as d:
            out = Path(d) / "x.json"
            for extra in (["--time-limit", "0"], ["--order", "random"]):
                with self.assertRaises(SystemExit):
                    run(["game-a", *TINY, "--out", str(out), *extra])
            with self.assertRaises(SystemExit):
                run(["game-b", *TINY, "--out", str(out), "--tamper", "999"])
            for bad in (["game-a", *TINY, "--eval-max-points", "0"],
                        ["survey", *TINY, "--trials", str(CLI.MAX_TRIALS + 1)]):
                with self.assertRaises(SystemExit):
                    run([*bad, "--out", str(out)])
            self.assertEqual(list(Path(d).iterdir()), [])

    def test_refuses_over_cap_and_bad_q(self):
        with self.assertRaises(SystemExit):
            run(["game-a", *TINY, "--max-candidates", str(B.HARD_MAX_CANDIDATES + 1)])
        with self.assertRaises(SystemExit):
            run(["game-a", "--q", "6"])
        with self.assertRaises(SystemExit):
            run(["game-a", *TINY, "--time-limit", "0"])


if __name__ == "__main__":
    unittest.main()
