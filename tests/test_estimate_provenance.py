"""estimate --out で保存される JSON にパラメータの出自が入ることのテスト。

以前の見積もり JSON（例：results/estimate_table4-16-adjusted-n71.json）は ops・時間・メモリだけで、
どのプリセット・どの値で見積もったかが残っていなかった。調整プリセットは論文 Table 4 の列と混同しやすいので、
- 使った全パラメータ（params）とプリセット名（preset）
- 出自の種別（provenance.kind）：表に列挙されたパラメータと一致 / 調整済み / 小規模・中間規模 / それ以外
- 調整済みなら adjusted_from_table4（論文値との差分）、表の列と一致するなら table4_row
- kind=table4 / is_table4_value=true は「表に列挙されたパラメータと一致するプリセット」の意味に限り、
  論文の方式・全値の再現ではない（q・δ は実験側で選択、最適化は未実装、安全性は未評価）ことの機械可読な注記
が JSON だけから読み取れることを確かめる。
実測の校正（calibrate）は重くないが、テストを速く・決定的にするためモックする。
新しい関数は各テストの中で属性として参照する（未実装でも import 時に全体が落ちず、RED をテスト単位で観測するため）。
"""

import contextlib
import io
import json
import unittest
from dataclasses import replace
from pathlib import Path
from unittest import mock

import cmnw24_ring.params as P
from cmnw24_ring import cli, experiments

ROOT = Path(__file__).resolve().parent.parent
ADJ = "table4-16-adjusted-n71"
FAKE_CAL = {"ring_mul_acc_s": 1e-6, "ring_enc_s": 1e-7, "zq_op_s": 1e-8}


def estimate_json(argv):
    """CLI の estimate を実行し、save に渡された dict を JSON 往復させて返す（ファイルは書かない）。"""
    saved = []
    with mock.patch.object(experiments, "calibrate", return_value=FAKE_CAL), \
            mock.patch.object(cli, "save", side_effect=lambda obj, path: saved.append((obj, path))), \
            contextlib.redirect_stdout(io.StringIO()):
        cli.main(["estimate", *argv, "--out", "results/_never_written.json"])
    assert len(saved) == 1
    obj, _ = saved[0]
    # 実際の保存と同じ変換を通し、JSON として読み戻せる内容だけを検査する
    return json.loads(json.dumps(obj, ensure_ascii=False, default=str))


class TestEstimateProvenance(unittest.TestCase):
    def test_adjusted_preset_records_origin_and_diff(self):
        e = estimate_json(["--preset", ADJ])
        self.assertEqual(e["preset"], ADJ)
        # 使った全パラメータ（基本値と導出値）
        p = P.all_presets()[ADJ]
        self.assertEqual(e["params"], json.loads(json.dumps(p.summary(), default=str)))
        for k in ("q", "d", "n", "delta", "kappa", "lambda", "r0", "r1", "r2", "L", "alpha", "capacity"):
            self.assertIn(k, e["params"])
        self.assertEqual(e["params"]["n"], 71)
        prov = e["provenance"]
        self.assertEqual(prov["kind"], "adjusted_table4")
        self.assertIs(prov["is_table4_value"], False)
        self.assertEqual(prov["base_preset"], "table4-16")
        # 調整済みは表の列（table4_row）として載せず、差分を別キーで明示
        self.assertNotIn("table4_row", e)
        adj = e["adjusted_from_table4"]
        self.assertIs(adj["is_table4_value"], False)
        self.assertEqual(adj["changes"], {"n": {"table4": 69, "adjusted": 71}})
        self.assertEqual(adj["table4_row"]["n"], 69)
        # 入力（セッション数・recover 回数）も残す
        self.assertEqual(e["inputs"], {"preset": ADJ, "sessions": p.r0 * p.r1 + 2, "recover_runs": 4})

    def test_table4_preset_marked_as_table_value(self):
        for row in (12, 16, 20):
            with self.subTest(row=row):
                e = estimate_json(["--preset", f"table4-{row}", "--sessions", "3"])
                self.assertEqual(e["preset"], f"table4-{row}")
                self.assertEqual(e["provenance"]["kind"], "table4")
                self.assertIs(e["provenance"]["is_table4_value"], True)
                self.assertEqual(e["table4_row"], json.loads(json.dumps(P.TABLE4[row])))
                self.assertNotIn("adjusted_from_table4", e)
                self.assertEqual(e["inputs"]["sessions"], 3)

    def test_table4_flag_scope_is_listed_params_only(self):
        # is_table4_value=true は列挙パラメータの一致だけを表し、方式・全値の再現や安全性評価を意味しない
        for row in (12, 16, 20):
            with self.subTest(row=row):
                prov = estimate_json(["--preset", f"table4-{row}", "--sessions", "3"])["provenance"]
                self.assertEqual(prov["is_table4_value_scope"], "table4_listed_params_only")
                listed = prov["table4_listed_params"]
                self.assertEqual(list(listed), list(P.TABLE4_LISTED_PARAMS))
                self.assertNotIn("commitment_kb", listed)  # 結果のサイズはパラメータとして扱わない
                self.assertNotIn("proof_kb", listed)
                for k, v in listed.items():
                    self.assertEqual(v["table4"], P.TABLE4[row][k])
                    self.assertIs(v["match"], True, k)
                scope = prov["table4_scope"]
                # 表にない q・δ はこの実験で選んだ値であることを明示
                self.assertIn("q", scope["chosen_by_this_experiment"])
                self.assertIn("delta", scope["chosen_by_this_experiment"])
                self.assertNotIn("q", scope["listed_params"])
                self.assertNotIn("delta", scope["listed_params"])
                self.assertIs(scope["paper_optimizations_implemented"], False)
                self.assertIs(scope["full_reproduction"], False)
                self.assertIs(scope["security_evaluated"], False)

    def test_adjusted_and_others_carry_scope(self):
        prov = estimate_json(["--preset", ADJ])["provenance"]
        self.assertEqual(prov["is_table4_value_scope"], "table4_listed_params_only")
        self.assertIs(prov["table4_listed_params"]["n"]["match"], False)  # n: 69 → 71
        self.assertEqual([k for k, v in prov["table4_listed_params"].items() if not v["match"]], ["n"])
        self.assertIs(prov["table4_scope"]["security_evaluated"], False)
        adj = P.adjustment_info(ADJ)
        self.assertEqual(adj["is_table4_value_scope"], "table4_listed_params_only")
        self.assertIs(adj["security_evaluated"], False)
        for name in ("tiny-d4", "mid-d32"):
            with self.subTest(name=name):
                prov = estimate_json(["--preset", name])["provenance"]
                self.assertEqual(prov["is_table4_value_scope"], "table4_listed_params_only")
                self.assertNotIn("table4_scope", prov)
        custom = P.preset_provenance(replace(P.table4_params(12), n=77))
        self.assertEqual(custom["is_table4_value_scope"], "table4_listed_params_only")

    def test_scope_note_not_shared_between_results(self):
        # 1 つの結果の注記を書き換えても、定数や他の結果に波及しない
        a = P.preset_provenance(P.table4_params(12))
        a["table4_scope"]["security_evaluated"] = True
        self.assertIs(P.TABLE4_SCOPE_NOTE["security_evaluated"], False)
        self.assertIs(P.preset_provenance(P.table4_params(12))["table4_scope"]["security_evaluated"], False)

    def test_table4_16_capacity_shortage_visible(self):
        # 表のままの L=2^16 列は容量不足。見積もり JSON からも分かること
        e = estimate_json(["--preset", "table4-16"])
        self.assertIs(e["params"]["checks"]["capacity_ge_L"], False)
        self.assertEqual(e["params"]["n"], 69)

    def test_small_and_mid_presets_not_table4(self):
        for name, kind in (("tiny-d4", "small"), ("tiny-d8-n2", "small"), ("mid-d32", "mid")):
            with self.subTest(name=name):
                e = estimate_json(["--preset", name])
                self.assertEqual(e["preset"], name)
                self.assertEqual(e["provenance"]["kind"], kind)
                self.assertIs(e["provenance"]["is_table4_value"], False)
                self.assertNotIn("table4_row", e)
                self.assertNotIn("adjusted_from_table4", e)

    def test_preset_provenance_detects_mismatch(self):
        # ラベルだけ表の列を名乗り、値が違うものは表の値として扱わない
        fake = replace(P.table4_params(12), n=77)
        prov = P.preset_provenance(fake)
        self.assertEqual(prov["kind"], "custom")
        self.assertIs(prov["is_table4_value"], False)
        self.assertIsNone(prov["preset"])
        fake_adj = replace(P.all_presets()[ADJ], n=72)
        self.assertEqual(P.preset_provenance(fake_adj)["kind"], "custom")

    def test_estimate_function_itself_records_provenance(self):
        # CLI を通さず estimate() を直接呼んでも出自が付く
        with mock.patch.object(experiments, "calibrate", return_value=FAKE_CAL):
            e = experiments.estimate(P.all_presets()[ADJ], 5)
        self.assertEqual(e["preset"], ADJ)
        self.assertEqual(e["provenance"]["kind"], "adjusted_table4")
        self.assertIn("adjusted_from_table4", e)


class TestExistingResultsNotOverwritten(unittest.TestCase):
    def test_estimate_out_refuses_existing_file(self):
        path = ROOT / "results" / f"estimate_{ADJ}.json"
        self.assertTrue(path.exists())
        before = path.read_bytes()
        with mock.patch.object(experiments, "calibrate", return_value=FAKE_CAL), \
                contextlib.redirect_stdout(io.StringIO()):
            with self.assertRaises(SystemExit):
                cli.main(["estimate", "--preset", ADJ, "--out", str(path)])
        self.assertEqual(path.read_bytes(), before)


if __name__ == "__main__":
    unittest.main()
