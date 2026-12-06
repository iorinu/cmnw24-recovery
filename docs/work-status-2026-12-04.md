# CMNW24 recovery / binding 作業状況（2026-12-04）

この文書は、これまでに実行した復元実験と binding 攻撃の結果を、成功・失敗・未検証を区別して一覧にする。個別の式・実装・詳細な試行記録は各専門ドキュメントにあり、本書はその入口と現在地を示す。

> **最初に結論**
> - **小規模な基本方式（有限体 `Z_q`、§4）の binding 反例は確認済み**。random Setup、canonical openings の範囲で、異なる `f` を持つ両 opening が通常 verifier・独立 dense checker・SIS 検査を通った。
> - **論文パラメータ（Table 4 の環方式）の binding は破れていない**。`A2` の短い kernel vector が見つからず、完全格子は生成できたが 23 GiB ホストの flatter では OOM した。
> - **Table 4 の復元実験は成功しているが、これは binding 破りでも論文の厳密再現でもない**。`L=2^20` の 814 セッション中 812 セッションで `s1`・`s2`・`f` が正解と一致した、という復元実験の記録である。
> - 以下の小規模反例を、実用パラメータや Table 4 の安全性への攻撃として一般化しない。

## 1. 現在地

| 項目 | 状態 | 根拠・成果物 |
|---|---|---|
| 論文の定義・パラメータ・記法の確認 | 完了 | [`binding-investigation.md`](binding-investigation.md)、[`table4-experiment.md`](table4-experiment.md) |
| 基本方式の構造化復元（`L=2^15` など） | 成功 | [`experiment-report.md`](experiment-report.md)、`results/scale_*.json` |
| Table 4 環方式の復元（`L=2^20`、CUDA） | 成功（近似実装） | [`table4-experiment.md`](table4-experiment.md)、[`table4_cuda_L20_seed0_full_v1.json`](../results/table4_cuda_L20_seed0_full_v1.json) |
| 基本方式の binding（小規模） | **反例確認済み** | [`binding-investigation.md`](binding-investigation.md)、`results/binding_small_q7_v1*`、`results/binding_larger_q31_q127_v1*`、`results/binding_confirm_q127_n2_seed3_*` |
| 基本方式のゼロコミットメント型攻撃 | 一部の custom 設定で成功 | [`binding-kernel-attack.md`](binding-kernel-attack.md) |
| Table 4 / 環方式の binding | **未達**（scaled n=1,2,4 は opening-level で成功） | [`ring-binding-checks.md`](ring-binding-checks.md)、[`binding-kernel-attack.md`](binding-kernel-attack.md) 第 6 節、本書 §4 |
| 環方式の opening 検査・評価観測 | 実装・scaled 成功 | [`ring-binding-checks.md`](ring-binding-checks.md)、`cmnw24_ring/binding.py`、`tests/test_ring_binding.py` |
| 環方式の valid-order 攻撃 | 小型 ring（`β2 > q/2` でノルム検査が無効）では成立、Table 4 は未完了 | [`ring-valid-order-attack.md`](ring-valid-order-attack.md) |
| 評価 binding（小規模 q=31） | 観測あり | [`binding-investigation.md`](binding-investigation.md) 第 13 節 |
| 論文本体の安全性主張の反証 | なし | どの実験もそのような主張をしない |

## 2. 論文パラメータとの区別

- 基本方式 §5.1 の `L` は **`Z_q` 成分数**である。環方式 Appendix A / Table 4 の `L` は **`R_q` 元の個数**であり、同じ記号でも単位が違う。
- Table 4 は `d=32`、`n=69〜76`、`r0/r1/r2` などの環パラメータを使う。基本方式の小規模実験（`q=7,31,127` など）を Table 4 の結果として扱わない。
- Table 4 の `q`・`δ`・`β` は論文の表にない値もあり、本リポジトリの復元実験は HNF 最適化、確率的ノルム上限、Fiat–Shamir を含まない。したがって「Table 4 の厳密再現」ではない。
- 基本方式の `open_check` はノルムを含めて検査する。環方式には同名の `open_check` / `judge_binding` がなく、環の完全な binding 判定は未実装である。

## 3. 実行した作業と結果

### 3.1 基本方式の復元

[`experiment-report.md`](experiment-report.md) に記録した構造化線形復元を実行した。主な確認は次のとおり。

- `L15-r32-a3`（`L=32768`、`n=κ=τ=1`、seed 0）で 1,088 セッションを観測し、1,024 件目に設計行列がフルランクになった。
- 復元した `f`・`s_0`・`s_1`・`s_2` は正解と一致し、公開情報だけの自己検査も通った。
- `r^ℓ = 1024` はこの構造化解法でフルランクになるための計数条件であり、復元全般の下界でも、少ない件数で必ず決まらないことの証明でもない。
- 大規模設定は主に 1 seed だけであり、成功率のばらつきや安全性は評価していない。

### 3.2 Table 4 環方式の復元

[`table4-experiment.md`](table4-experiment.md) と `cmnw24_ring/` の CUDA 経路で、公開 transcript からの復元を試した。

- `Table 4 L=2^20`、seed 0、814 セッションで、812 セッション（`r0·r1`）が `s1`・`s2`・`f` の全一致および自己検査 7 項目を満たした。811 セッションでは `s1` のみが決まった。
- `Table 4 L=2^12` の CPU 実行でも正解一致を確認した。
- `L=2^16` は容量 64,584 が `L=65,536` に 952 個足りず、実行を拒否した。
- これは近似実装・単一 seed の復元実験であり、論文の安全性主張や binding の破りではない。

### 3.3 基本方式の binding 小規模反例（今回の中心）

[`binding-investigation.md`](binding-investigation.md) の `binding.py` / `binding_cli.py` で、random Setup の `A` と固定 `t` に対する第二 opening を探索した。`binding_broken` の判定は次をすべて要求する。

1. `scheme.open_check` が両 opening を受理する。
2. 独立な密行列実装 `independent_open_check` が両方を受理する。
3. `sis_collision_check` が `A` の SIS 解（`Δ`）を得る。
4. `f` が mod `q` で異なる。

結果:

| 設定 | 試行 | `binding_broken` | 主な結果 |
|---|---:|---:|---|
| q=7, n=1, r=2, ℓ=1, δ=2 | 7 | 7/7 | Game A 5/5、Game B 2/2。全件で両検査と SIS が成功 |
| q=31, n=1, r=2, ℓ=3, δ=2 | 5 | 5/5 | Game A 3/3、Game B 2/2。評価 binding も 5/5 観測 |
| q=127, n=2, r=2, ℓ=3, δ=2 | 5 | 5/5 | Game A 3/3、Game B 2/2。評価拡張は未実装 |
| q=127, n=2, seed 3 の追加確認 | 2 | 2/2 | Game A/B を新規実行。後述 |

合計 19 件（q=7 の 7 件、q=31/q=127 の 10 件、seed 3 の追加 2 件）で `binding_broken` を確認した。ただし seed や設定をまたぐ独立標本ではなく、成功率・安全性の統計的推定には使わない。

小規模 q=7 の Game A は `q^L = 7^4 = 2,401` に対して commitment 空間が 7 しかないため、鳩の巣原理で衝突が保証される極小設定である。q=31 の commitment 空間も 31、q=127・n=2 は 16,129 であり、いずれも toy である。Game A と Game B は探索構造が異なるため、候補数を攻撃コストの比較に使わない。

成果物:

- q=7: [`summary`](../results/binding_small_q7_v1.summary.json)、[`provenance`](../results/binding_small_q7_v1.provenance.json)
- q=31/q=127: [`summary`](../results/binding_larger_q31_q127_v1.summary.json)、[`provenance`](../results/binding_larger_q31_q127_v1.provenance.json)
- 個別 JSON と progress: `results/binding_small_q7_v1_*`、`results/binding_larger_q31_q127_v1_*`

### 3.4 q=127, n=2, seed 3 の追加確認（2026-12-04）

既存の q=127 結果（seed 0〜2）とは別の random Setup として seed 3 を使い、Game A と Game B を新規に実行した。

- Game A: 159 候補で `binding_broken`。`t=(114,99)`。
- Game B: 48 sessions（`extra=40`）から改ざん index 1 を除外して復元し、2,296 候補で `binding_broken`。`t=(79,119)`。
- 両方で通常 `open_check` 2/2、独立 dense checker 2/2、SIS 成功（`delta_norm=1`、`bound_2beta=4`）。
- Game B は `recovered_f_equals_true_f=true`、`recovered_s_equals_true_s=true`、`second_f_equals_true_f=false`。
- 保存 JSON から `Params`・`SetupRecord`・`Opening` を再構築して `judge_binding` を再実行しても、両方 `binding_broken=true` だった（summary の `reaudit`）。

成果物: [`summary`](../results/binding_confirm_q127_n2_seed3_v1.summary.json)、[Game A](../results/binding_confirm_q127_n2_seed3_gamea_v1.json)、[Game B](../results/binding_confirm_q127_n2_seed3_gameb_v1.json)。この追加確認は実行前 source hash snapshot を取得しておらず、summary は成果物 SHA-256 のみを記録する。

### 3.5 基本方式のゼロコミットメント型攻撃（custom 設定）

[`binding-kernel-attack.md`](binding-kernel-attack.md) では、`t=0`、`s_0=0`、`f=0` の正直なゼロコミットメントに対し、`AΔ=0`、`GΔ≠0`、`||Δ||∞≤β` を満たす `Δ` を最上層に置く攻撃を調べた。

- `L9-r8-a3`（`L=512`）と custom `L1024-r4-l4`（`L=1024`）では、`judge_binding` まで含めて成功した。
- `L15-r32-a3` は既定の dense checker では `DENSE_ENTRY_CAP` を超えて `independent_check_too_large` になる。そこで blockwise な独立検査を追加し、`judge_binding(..., checker="blockwise")` で full gate を通した。`L15-r32-a3` seed 0〜3、`L15-r32-a4` seed 0、`L15-r8-l4` seed 0 の 6 ケースで、通常 `open_check` 2/2、blockwise 独立検査 2/2、SIS 成功、`f` 相異を確認した（`Δ` のノルムは 2〜4）。
- これは基本方式の custom パラメータでの結果であり、Table 4・環方式・論文の実用パラメータへの攻撃ではない。`L15-r16-k8` は今回の PoC の `κ=τ=1` 前提の対象外。

### 3.6 Table 4 / 環方式の binding と格子還元

[`binding-kernel-attack.md`](binding-kernel-attack.md) 第 6 節と [`ring-valid-order-attack.md`](ring-valid-order-attack.md) に記録した試行。

- Table 4 の commitment binding は、`A2Δ=0`、`GΔ≠0`、`||Δ||∞≤β` を満たす短い `Δ` を必要とする。
- `A2` 周りの RREF 部分格子の LLL を K'=150/200/300/320/400 で試したが、K'=150 の最短ベクトルは 2^59 台で β に届かず、K'=200 は 900 秒で timeout、K'=300/320/400 は `fast`/`heuristic` で `ReductionError: b'infinite loop in babai'`、`proved` で 21〜23 GiB の OOM になった。
- 完全 q-ary kernel（自由変数部分 + pivot の `q e_i` 2,432 行）を K'=320/400/500/684 で生成した（次元 10,240 / 12,800 / 16,000 / 21,888、入力 0.5〜1.7 GB）。`flatter -rhf 1.01` を 21 GiB 制限で実行したが、K'=320/400/500 は `GNU MP: Cannot allocate memory`、K'=684 は `std::bad_alloc` で、還元済み格子は得られなかった。`β = δ−1 = 2^20−1` なので存在上界には余裕があるが、このホストでは発見できていない。
- 環方式の valid-order 攻撃は小型 ring では成立したが（`β2 > q/2` でノルム検査が効かない設定）、Table 4 `L=2^12` の完全格子（4,928 次元）は LLL/BKZ/flatter が timeout または OOM した。
- 2026-12-06 に K'=130（4,160 次元、Table 4 の部分集合）を生成し、`flatter -rhf 1.01` を実行した。非 triangular では約 66 分で全行 2^59 台、triangular では 12 分で alpha 0.0144 まで還元されたが、行単体の最小ノルムは 2^59 台のままで `β2 ≈ 2^40.17` には届かなかった。自由 scalar 次元 1,728 が q 行 2,432 より小さいためと考えられる。K'=160（5,120 次元）と K'=154（4,928 次元）は 17.8 GiB RSS でメモリ不足になり、23 GiB ホストでは自由次元を q 行より大きくする実行ができなかった。詳細は [`ring-binding-checks.md`](ring-binding-checks.md)。
- 結論は「今回の計算資源・手法では Table 4 の binding 反例を構成できなかった」であり、Table 4 が安全である証明でも、破れない証明でもない。

### 3.7 検証器の周辺観察

- `Commit(0)=0` であり、`t=0,u=0` に対して zero-challenge 風の transcript が受理されることを確認したが、`f=0` の正直 witness が存在するため binding 破りではない。
- 任意の `t` を受理させるには `c1=0` が必要で、確率は無視できる。実用的な攻撃として扱わない。
- 環方式 `verify` の `gamma_const` が環要素の定数項だけを比較する点、`x0/x1/x2` の導出を再計算しない点を観察した。どちらも今回の valid-order 攻撃の成立には使っていない。

### 3.8 テストと環境

- blockwise checker 追加後の `tests.test_binding` は 90 件 pass。`tests.test_ring_binding` は 6 件 pass。全体 CPU テストは 280 件 pass、1 skip（CUDA または numpy 依存の既存 skip）だった。GPU テストは実行していない。
- 以前の binding 関連テスト 102 件（`tests.test_binding` + `tests.test_binding_cli`）は 102 pass / 0 skip の記録がある。
- 主な環境: WSL2/Linux、Python 3.11.15、CPU。Table 4 の CUDA 復元は GPU 環境で実行した既存記録を使っている。
- このリポジトリの Python パッケージは `package = false` であり、wheel 化はしない。

### 3.9 環方式の opening 検査と scaled A2 kernel 攻撃（2026-12-06）

[`ring-binding-checks.md`](ring-binding-checks.md) に、`cmnw24_ring/binding.py` と
Table 4 と同じ `q,d,δ,κ,r_i` で `n` だけを小さくした scaled 攻撃を記録した。

- n=1（次元 288）、n=2（次元 576）、n=4（triangular 入力、次元 1,152）では、
  flatter が `A2 y=0`、`G y≠0`、`‖y‖∞ ≤ β2` を満たす `y` を見つけた。
  n=4 の最良ノルムは 3,709,653（2^21.8）。`t=0` に対して 2 opening を作り、
  `ring_open_check` 2/2、`judge_openings` の opening-level `binding_broken=True`、
  `z=0` の評価観測 2/2 受理を確認した。
- n=8（次元 2,304）の非 triangular 入力では flatter が短い行を出さなかった。
  部分集合 K'=16（次元 512）は最良 2^40.47 で、`β2` の約 1.23 倍だった。
  K'=17（次元 544）は 28 分で alpha 0.0407、最良 2^79、K'=20（次元 640）は
  1 時間 20 分で alpha 0.0399、最良 2^74 だった。
- これは Table 4 の破りではない。`judge_openings` は `full_gate=False`、
  `sis_extraction="not_implemented"` のままで、環方式の SIS 抽出器は未実装である。

## 4. まだできていないこと

1. **Table 4 / 環方式の binding 反例**: 短い `Δ∈ker(A2)` が見つかっていない。完全格子は生成したが、23 GiB ホストの flatter では OOM した。K'=130（4,160 次元）も全行 2^59 台で、scaled n=1,2 の成功を n=76 に一般化できていない。
2. **Table 4 の valid-order 攻撃**: 4,928 次元の完全格子で、現行の LLL/BKZ/flatter は目標 `β2` に届いていない。
3. **Table 4 の評価 binding**: 環方式の opening 検査と評価観測は `cmnw24_ring/binding.py` に追加したが、Table 4 の評価 binding 攻撃は未実装で、成功も失敗も主張していない。scaled n=1,2 では `z=0` の 1 点観測のみ確認した。
4. **論文パラメータの厳密再現**: Table 4 の復元は近似実装で、HNF、確率的ノルム、Fiat–Shamir、知識健全性、MSIS 安全性を評価していない。
5. **統計的な成功率**: 小規模 binding は seed を限定した観測であり、成功率の推定や安全性の統計的主張ではない。

次に試す価値がある方向:

- 64 GiB 級以上のメモリで `K'` を上げ、`A2` の kernel lattice を再試行する。
- q-ary 格子向けの専用還元や、より強い BKZ block size を試す。
- `K'` の選び方・制約の取り方を変えて、valid-order/commitment の格子次元と行列式を下げる。lower-triangular 入力を flatter に渡す方法も試す（[`ring-binding-checks.md`](ring-binding-checks.md) §2.5）。
- Table 4 は計算的に保留し、実装監査・Fiat–Shamir・評価 binding の検証に進む。

## 5. 再現用コマンド

小規模 binding の追加確認（実行済みの出力名。既存ファイルがある場合は CLI が拒否する）:

```bash
uv run --offline python -m cmnw24_recovery.binding_cli game-a --setup-seed 3 --verifier-seed 0 \
    --q 127 --n 2 --r 2 --ell 3 --kappa 1 --tau 1 --delta 2 \
    --order random --search-seed 10003 --max-candidates 100000 --time-limit 15 \
    --progress-every 1000 --eval-max-points 7 \
    --out results/binding_confirm_q127_n2_seed3_gamea_v1.json

uv run --offline python -m cmnw24_recovery.binding_cli game-b --seed 3 --extra 40 --tamper 1 \
    --q 127 --n 2 --r 2 --ell 3 --kappa 1 --tau 1 --delta 2 \
    --order random --search-seed 20003 --max-candidates 100000 --time-limit 15 \
    --progress-every 1000 --eval-max-points 7 \
    --out results/binding_confirm_q127_n2_seed3_gameb_v1.json
```

テスト:

```bash
uv run --offline python -m unittest tests.test_binding tests.test_binding_cli -v
```

その他の復元・Table 4・環方式のコマンドは [`experiment-report.md`](experiment-report.md)、[`table4-experiment.md`](table4-experiment.md)、[`ring-valid-order-attack.md`](ring-valid-order-attack.md) を参照する。

## 6. 成果物と来歴の扱い

- 既存の `results/` は上書きせず、今回の確認は新しいファイル名に保存した。
- q=7 と q=31/q=127 の summary には provenance と試行 JSON の SHA-256 がある。
- 2026-12-04 の q=127 seed 3 確認は、実行前の source hash snapshot を取得していない。summary の `provenance` はその制約を明記し、成果物 SHA-256 だけを記録している。
- 小規模反例の探索範囲は `canonical_openings_only` である。非正規 opening、一般 SIS、一般の攻撃者能力は網羅していない。
- `.env`、`.ssh`、資格情報は読んでいない。GPU テストの未実行・skip を成功として扱っていない。
