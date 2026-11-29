"""容量 r0 r1 r2 n が L に足りない設定の拒否と、f の長さ検査のテスト。

Table 4 の L=2^16 列（容量 64584 < L=65536）を実際に動かすと重いので、
ここでは tiny-d4（容量 8）から L だけ変えた小さな合成設定で確かめる。
Table 4 の列は CLI 経由で、重い処理（見積もり・実験本体）をモックに差し替えて確認する。
"""

import contextlib
import io
import json
import random
import unittest
from dataclasses import replace
from unittest import mock

from cmnw24_ring import cli
from cmnw24_ring.experiments import run_scale, run_small
from cmnw24_ring.oracle import linear_model_analysis
from cmnw24_ring.params import tiny_presets
from cmnw24_ring.recovery import recover
from cmnw24_ring.scheme import Prover, commit, make_instance, run_session, verify


class _NoRandom:
    """乱数を 1 回でも引いたら失敗させる rng（拒否が乱数生成より前に起きることの確認用）。"""

    def __getattr__(self, name):
        raise AssertionError(f"拒否の前に乱数 rng.{name} が呼ばれた")


class _MustNotRun(Exception):
    pass


def base():
    return tiny_presets()["tiny-d4"]  # 容量 2·2·2·1 = 8, L = 7（ゼロ詰め 1 個）


def over():
    return replace(base(), L=9, label="over-capacity")  # 容量 8 < L = 9


def equal():
    return replace(base(), L=8, label="equal-capacity")  # 容量 = L（ゼロ詰めなし）


def rand_f(p, n, seed=0):
    rng = random.Random(seed)
    return [[rng.randrange(p.q) for _ in range(p.d)] for _ in range(n)]


def honest_ok(p, stmt, wit):
    tr = run_session(p, stmt, Prover(p, stmt, wit), random.Random(1))
    return verify(p, stmt, tr)


class TestMakeInstanceCapacity(unittest.TestCase):
    def test_rejects_L_over_capacity_before_randomness(self):
        p = over()
        self.assertEqual(p.capacity, 8)
        with self.assertRaises(ValueError) as cm:
            make_instance(p, _NoRandom())
        # エラー文に L と容量の両方が出ること
        self.assertIn("9", str(cm.exception))
        self.assertIn("8", str(cm.exception))

    def test_rejects_L_over_capacity_with_explicit_f(self):
        p = over()
        with self.assertRaises(ValueError):
            make_instance(p, _NoRandom(), f=rand_f(p, p.L))

    def test_rejects_explicit_f_length_mismatch(self):
        p = base()
        # L-1（短い）, L+1（= 容量。ゼロ詰め済みに見えても L とは違う）, 容量超過
        for n in (p.L - 1, p.L + 1, p.capacity + 1, 0):
            with self.subTest(len_f=n):
                with self.assertRaises(ValueError):
                    make_instance(p, _NoRandom(), f=rand_f(p, n))

    def test_explicit_f_of_length_L_is_zero_padded(self):
        p = base()
        f = rand_f(p, p.L)
        stmt, wit = make_instance(p, random.Random(3), f=f)
        self.assertEqual(wit.f[: p.L], f)
        self.assertEqual(wit.f[p.L:], [[0] * p.d] * p.padding)
        self.assertEqual(honest_ok(p, stmt, wit), (True, []))

    def test_equal_capacity_default_and_explicit(self):
        p = equal()
        self.assertEqual(p.padding, 0)
        stmt, wit = make_instance(p, random.Random(4))
        self.assertEqual(len(wit.f), p.capacity)
        self.assertEqual(honest_ok(p, stmt, wit), (True, []))
        f = rand_f(p, p.L)
        stmt, wit = make_instance(p, random.Random(5), f=f)
        self.assertEqual(wit.f, f)
        self.assertEqual(honest_ok(p, stmt, wit), (True, []))


class TestOtherApiBoundaries(unittest.TestCase):
    def setUp(self):
        self.stmt, self.wit = make_instance(base(), random.Random(6))

    def test_commit_rejects_f_not_capacity_long(self):
        p = base()
        for n in (p.L, p.capacity + 1):
            with self.subTest(len_f=n):
                with self.assertRaises(ValueError):
                    commit(p, self.stmt.A1, self.stmt.A2, rand_f(p, n))

    def test_commit_accepts_capacity_long_f(self):
        p = base()
        t, *_ = commit(p, self.stmt.A1, self.stmt.A2, self.wit.f)
        self.assertEqual(t, self.stmt.t)

    def test_recover_and_oracle_reject_over_capacity(self):
        with self.assertRaises(ValueError):
            recover(over(), self.stmt, [])
        with self.assertRaises(ValueError):
            linear_model_analysis(over(), self.stmt, [], "y_only")

    def test_experiments_reject_before_instance(self):
        with mock.patch("cmnw24_ring.experiments.make_instance", side_effect=_MustNotRun):
            with self.assertRaises(ValueError):
                run_small(over(), [0], with_oracle=False)
            with self.assertRaises(ValueError):
                run_scale(over(), 0, 0, 60, 2**30)


class TestCliTable4(unittest.TestCase):
    """Table 4 の各列を CLI で扱う。重い関数はモックにし、検査だけを実際に通す。"""

    def run_cli(self, argv):
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            cli.main(argv)
        return buf.getvalue()

    def test_table4_16_experiments_rejected_before_heavy_work(self):
        for sub in ("scale", "small"):
            with self.subTest(cmd=sub), \
                    mock.patch.object(cli, "estimate", side_effect=_MustNotRun), \
                    mock.patch.object(cli, "run_scale", side_effect=_MustNotRun), \
                    mock.patch.object(cli, "run_small", side_effect=_MustNotRun):
                with self.assertRaises(SystemExit) as cm:
                    self.run_cli([sub, "--preset", "table4-16"])
                msg = str(cm.exception.code)
                self.assertIn("64584", msg)
                self.assertIn("65536", msg)

    def test_table4_16_params_still_observable(self):
        s = json.loads(self.run_cli(["params", "--preset", "table4-16"]))
        self.assertEqual(s["capacity"], 64584)
        self.assertEqual(s["L"], 65536)
        self.assertFalse(s["checks"]["capacity_ge_L"])
        self.assertEqual(s["table4"]["r0"], 13)  # 論文の値はそのまま

    def test_table4_16_estimate_still_runs_and_warns(self):
        out = self.run_cli(["estimate", "--preset", "table4-16"])
        self.assertIn("予測時間", out)
        self.assertIn("容量不足", out)

    def test_table4_12_20_pass_capacity_check(self):
        fake_est = {"seconds": {"total_with_recover_runs": 0.0}, "memory_bytes": {"total": 0}}
        fake_res = {"completed": False, "aborted": "mock", "phases": {}, "seconds_total": 0, "peak_rss_bytes": 0}
        for row in (12, 20):
            with self.subTest(row=row), \
                    mock.patch.object(cli, "estimate", return_value=fake_est), \
                    mock.patch.object(cli, "run_scale", return_value=dict(fake_res)) as rs:
                out = self.run_cli(["scale", "--preset", f"table4-{row}"])
                rs.assert_called_once()
                self.assertNotIn("容量不足", out)
            with self.subTest(row=row, cmd="estimate-warning"), \
                    mock.patch.object(cli, "estimate", side_effect=_MustNotRun):
                # estimate のモックが呼ばれる＝容量検査で止まらなかった
                with self.assertRaises(_MustNotRun):
                    self.run_cli(["estimate", "--preset", f"table4-{row}"])


if __name__ == "__main__":
    unittest.main()
