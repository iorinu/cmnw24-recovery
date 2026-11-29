"""Table 4 の L=2^16 列を実験できるように値を変えた「調整プリセット」のテスト。

論文の表そのもの（TABLE4[16], プリセット table4-16）は容量不足のまま残し、拒否され続けることも確かめる。
調整プリセット table4-16-adjusted-n71 は n だけを 69 → 71 に変えたもので、論文の値ではない。

実規模（L=65536）のプロトコル実行は重いので行わない。代わりに、
- 実規模プリセットは値・差分・容量・CLI（params / estimate / scale の入口）を確かめ、
- プロトコルの正しさは、同じ関数 adjust_params で「容量不足を n だけ増やして解消した」小さな合成設定で確かめる。
新しい関数は各テストの中で属性として参照する（未実装でも import 時に全体が落ちず、RED をテスト単位で観測するため）。
"""

import contextlib
import copy
import io
import json
import random
import unittest
from dataclasses import fields, replace
from pathlib import Path
from unittest import mock

import cmnw24_ring.params as P
from cmnw24_ring import cli, experiments
from cmnw24_ring.experiments import run_scale, run_small
from cmnw24_ring.recovery import recover
from cmnw24_ring.scheme import Prover, make_instance, run_session, verify

NAME = "table4-16-adjusted-n71"
DOC = Path(__file__).resolve().parent.parent / "docs" / "table4-experiment.md"


class _Stop(Exception):
    pass


class _ZeroRng:
    """randrange を常に 0 にする高速な rng（実規模の make_instance の f の組み立てだけを見るため）。"""

    def randrange(self, *args):
        return 0


def run_cli(argv):
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        cli.main(argv)
    return buf.getvalue()


def small_over():
    # tiny-d4（r0=r1=r2=2, n=1 → 容量 8）の L だけを 9 にした容量不足の合成設定
    return replace(P.tiny_presets()["tiny-d4"], L=9, label="small-over")


def small_adjusted():
    # 実規模と同じ方針（n だけ増やす）で容量不足を解消：n=2 → 容量 16, ゼロ詰め 7
    return P.adjust_params(small_over(), "small-adjusted-n2", n=2)


class TestAdjustedPresetValues(unittest.TestCase):
    def test_registered_and_distinct_from_table(self):
        presets = P.all_presets()
        self.assertIn(NAME, presets)
        self.assertIn("table4-16", presets)  # 元のプリセットも残す
        p = presets[NAME]
        # ラベルは表の列（table4-L2^16）と混同しない名前
        self.assertEqual(p.label, NAME)
        self.assertNotEqual(p.label, presets["table4-16"].label)
        self.assertFalse(p.label.startswith("table4-L2^"))
        self.assertEqual(P.ADJUSTED_TABLE4[NAME]["row"], 16)
        self.assertEqual(P.ADJUSTED_TABLE4[NAME]["changes"], {"n": 71})

    def test_expected_values(self):
        p = P.all_presets()[NAME]
        self.assertEqual((p.r0, p.r1, p.r2, p.n, p.L), (13, 9, 8, 71, 2**16))
        self.assertEqual(p.capacity, 66456)  # 13·9·8·71
        self.assertEqual(p.padding, 920)  # 66456 - 65536
        self.assertEqual(p.dims()["f"], 66456)
        self.assertEqual((p.d, p.alpha, p.kappa, p.l, p.lam, p.log_q), (32, 4, 8, 3, 128, 60))
        p.require_capacity()  # 例外にならない
        self.assertTrue(all(p.checks().values()), p.checks())
        # A.3 のコミットメント式 r0·n·d·⌈log q⌉ も n に比例して変わる（Table 4 の値とは比べない）
        self.assertEqual(p.commitment_bits(), 13 * 71 * 32 * 60)

    def test_only_n_differs_from_table_row(self):
        orig, adj = P.table4_params(16), P.all_presets()[NAME]
        diff = {f.name: (getattr(orig, f.name), getattr(adj, f.name))
                for f in fields(orig) if f.name != "label" and getattr(orig, f.name) != getattr(adj, f.name)}
        self.assertEqual(diff, {"n": (69, 71)})
        self.assertNotEqual(orig, adj)

    def test_table_and_original_preset_unchanged(self):
        self.assertEqual(
            P.TABLE4[16],
            dict(L=2**16, log_q=60, d=32, n=69, alpha=4, kappa=8, l=3, r0=13, r1=9, r2=8,
                 commitment_kb=242, proof_kb=602),
        )
        orig = P.all_presets()["table4-16"]
        self.assertEqual((orig.n, orig.capacity, orig.label), (69, 64584, "table4-L2^16"))
        self.assertFalse(orig.checks()["capacity_ge_L"])
        with self.assertRaises(ValueError):
            orig.require_capacity()

    def test_adjustment_info(self):
        info = P.adjustment_info(NAME)
        self.assertIs(info["is_table4_value"], False)
        self.assertIs(info["security_evaluated"], False)
        self.assertEqual(info["base_preset"], "table4-16")
        self.assertEqual(info["table4_row"], P.TABLE4[16])
        self.assertEqual(info["changes"], {"n": {"table4": 69, "adjusted": 71}})
        self.assertEqual(info["capacity"], {"table4": 64584, "adjusted": 66456})
        self.assertEqual(info["padding"], {"table4": -952, "adjusted": 920})
        # 返した dict を書き換えても TABLE4 は変わらない（コピーを返す）
        info["table4_row"]["n"] = 0
        self.assertEqual(P.TABLE4[16]["n"], 69)

    def test_single_parameter_candidates(self):
        # 1 つの値だけを増やして L を満たす最小値と、そのときのゼロ詰め数
        c = P.single_param_candidates(P.table4_params(16))
        self.assertEqual(c, {
            "r0": {"value": 14, "capacity": 69552, "padding": 4016},
            "r1": {"value": 10, "capacity": 71760, "padding": 6224},
            "r2": {"value": 9, "capacity": 72657, "padding": 7121},
            "n": {"value": 71, "capacity": 66456, "padding": 920},
        })
        # 採用した n=71 はゼロ詰めが最小の候補
        self.assertEqual(min(c, key=lambda k: c[k]["padding"]), "n")
        # n=70 では 16 個足りない（だから 71）
        self.assertEqual(13 * 9 * 8 * 70, 65536 - 16)


class TestAdjustParams(unittest.TestCase):
    def test_rejects_bad_changes(self):
        base = small_over()
        with self.assertRaises(ValueError):
            P.adjust_params(base, "x")  # 変更なし
        with self.assertRaises(ValueError):
            P.adjust_params(base, "x", foo=1)  # 存在しない項目
        with self.assertRaises(ValueError):
            P.adjust_params(base, "x", n=1)  # 元と同じ値
        with self.assertRaises(ValueError):
            P.adjust_params(base, "x", L=10)  # まだ容量不足（8 < 10）

    def test_small_adjusted_values(self):
        p = small_adjusted()
        self.assertEqual((p.n, p.L, p.capacity, p.padding, p.label), (2, 9, 16, 7, "small-adjusted-n2"))
        self.assertEqual(small_over().n, 1)  # 元は変えない（frozen dataclass の replace）


class TestPaddingAtScale(unittest.TestCase):
    def test_make_instance_pads_920_zeros(self):
        # 実規模の調整プリセットで、commit に渡る f が長さ 66456・末尾 920 個が 0 であること。
        # commit 以降（重い）はモックで止める
        p = P.all_presets()[NAME]
        f = [[1] * p.d for _ in range(p.L)]
        seen = {}

        def fake_commit(pp, A1, A2, ff):
            seen["f"] = ff
            raise _Stop

        with mock.patch("cmnw24_ring.scheme.commit", side_effect=fake_commit):
            with self.assertRaises(_Stop):
                make_instance(p, _ZeroRng(), f=f)
        ff = seen["f"]
        self.assertEqual(len(ff), 66456)
        self.assertEqual(ff[: p.L], f)
        self.assertEqual(ff[p.L:], [[0] * p.d] * 920)

    def test_original_table_rejected_before_randomness(self):
        class NoRandom:
            def __getattr__(self, name):
                raise AssertionError(f"拒否の前に rng.{name} が呼ばれた")

        with self.assertRaises(ValueError) as cm:
            make_instance(P.all_presets()["table4-16"], NoRandom())
        self.assertIn("952", str(cm.exception))


class TestSmallProtocol(unittest.TestCase):
    """容量不足を n だけ増やして解消した小さな合成設定で、プロトコルと復元が正しく動くこと。"""

    def observe(self, seed, m):
        p = small_adjusted()
        rng = random.Random(seed)
        stmt, wit = make_instance(p, rng)
        prover = Prover(p, stmt, wit)
        return p, stmt, wit, [run_session(p, stmt, prover, rng) for _ in range(m)]

    def test_unadjusted_rejected(self):
        with self.assertRaises(ValueError):
            make_instance(small_over(), random.Random(0))

    def test_honest_accepted_tampered_rejected_and_recovered(self):
        for seed in range(3):
            with self.subTest(seed=seed):
                p, stmt, wit, trs = self.observe(seed, 4)
                self.assertEqual(p.r0 * p.r1, 4)  # ちょうど r0 r1 件を観測
                self.assertEqual(wit.f[p.L:], [[0] * p.d] * 7)  # 正しいゼロ詰め
                for tr in trs:
                    self.assertEqual(verify(p, stmt, tr), (True, []))
                bad = copy.deepcopy(trs[0])
                bad.y2[0] = [(bad.y2[0][0] + 1) % p.q] + bad.y2[0][1:]
                self.assertFalse(verify(p, stmt, bad)[0])
                res = recover(p, stmt, [bad] + trs)
                self.assertEqual(res.rejected, [0])
                self.assertEqual(res.status, "recovered")
                self.assertEqual(res.f, wit.f[: p.L])
                self.assertEqual(res.s1, wit.s1)
                self.assertEqual(res.s2, wit.s2)
                self.assertTrue(all(res.checks.values()), res.checks)
                # r0 r1 - 1 件では s2（と f）は決まらない
                self.assertEqual(recover(p, stmt, trs[:-1]).status, "rank_deficient")

    def test_reproducible(self):
        a = self.observe(5, 4)
        b = self.observe(5, 4)
        self.assertEqual(a[1].t, b[1].t)
        self.assertEqual(a[2].f, b[2].f)
        self.assertEqual(recover(a[0], a[1], a[3]).f, recover(b[0], b[1], b[3]).f)

    def test_run_small(self):
        # 密モデル（oracle）はこの設定で約 10 秒かかるので省く。構造化解法の復元だけを確かめる
        res = run_small(small_adjusted(), [0, 1], with_oracle=False)
        self.assertEqual(res["params"]["padding"], 7)
        rows = [r for r in res["rows"] if r["m"] == 4]
        self.assertTrue(all(r["status"] == "recovered" and r["f_equal"] for r in rows), rows)
        self.assertTrue(all(r["honest_rejected_total"] == 0 for r in res["rows"]))


class TestRunScaleProvenance(unittest.TestCase):
    def test_result_marks_adjusted_not_table_row(self):
        # インスタンス生成で時間上限に達したことにして、結果 dict の出自情報だけを確かめる
        p = P.all_presets()[NAME]
        with mock.patch.object(experiments, "make_instance", side_effect=experiments.TimeBudget):
            out = run_scale(p, 0, 0, None, None)
        self.assertNotIn("table4_row", out)
        self.assertIs(out["adjusted_from_table4"]["is_table4_value"], False)
        self.assertEqual(out["adjusted_from_table4"]["changes"], {"n": {"table4": 69, "adjusted": 71}})
        self.assertEqual(out["params"]["label"], NAME)
        # 元の表の列は従来どおり table4_row を付ける
        with mock.patch.object(experiments, "make_instance", side_effect=experiments.TimeBudget):
            out12 = run_scale(P.table4_params(12), 0, 0, None, None)
        self.assertEqual(out12["table4_row"], P.TABLE4[12])
        self.assertNotIn("adjusted_from_table4", out12)


class TestCli(unittest.TestCase):
    def test_params(self):
        s = json.loads(run_cli(["params", "--preset", NAME]))
        self.assertEqual((s["label"], s["n"], s["capacity"], s["padding"], s["L"]), (NAME, 71, 66456, 920, 65536))
        self.assertTrue(s["checks"]["capacity_ge_L"])
        # 表そのものの値として "table4" キーを付けない（混同防止）。出自は別キーで明示
        self.assertNotIn("table4", s)
        adj = s["adjusted_from_table4"]
        self.assertIs(adj["is_table4_value"], False)
        self.assertEqual(adj["table4_row"]["n"], 69)
        self.assertEqual(adj["changes"], {"n": {"table4": 69, "adjusted": 71}})

    def test_params_original_unchanged(self):
        s = json.loads(run_cli(["params", "--preset", "table4-16"]))
        self.assertEqual((s["n"], s["capacity"]), (69, 64584))
        self.assertEqual(s["table4"], P.TABLE4[16])
        self.assertNotIn("adjusted_from_table4", s)

    def test_estimate(self):
        out = run_cli(["estimate", "--preset", NAME])
        self.assertIn("予測時間", out)
        self.assertIn("予測メモリ", out)
        self.assertNotIn("容量不足", out)
        self.assertIn("論文 Table 4 の値ではない", out)
        self.assertIn("n: 69 → 71", out)

    def test_scale_passes_capacity_check_but_original_rejected(self):
        fake_est = {"seconds": {"total_with_recover_runs": 0.0}, "memory_bytes": {"total": 0}}
        fake_res = {"completed": False, "aborted": "mock", "phases": {}, "seconds_total": 0, "peak_rss_bytes": 0}
        with mock.patch.object(cli, "estimate", return_value=fake_est), \
                mock.patch.object(cli, "run_scale", return_value=dict(fake_res)) as rs:
            run_cli(["scale", "--preset", NAME])
        rs.assert_called_once()
        self.assertEqual(rs.call_args.args[0].n, 71)
        with mock.patch.object(cli, "estimate", side_effect=_Stop), \
                mock.patch.object(cli, "run_scale", side_effect=_Stop):
            with self.assertRaises(SystemExit):
                run_cli(["scale", "--preset", "table4-16"])


class TestDoc(unittest.TestCase):
    def test_doc_describes_adjustment(self):
        text = DOC.read_text()
        for s in (NAME, "66456", "920", "64584", "952", "安全性", "論文の値ではない"):
            with self.subTest(s=s):
                self.assertIn(s, text)


if __name__ == "__main__":
    unittest.main()
