# binding 破り: 試行と現時点の結論

CMNW24 のコミットメント binding を破れるか、特に Table 4 の環方式を対象に試したことと、
現時点で言えることの要約である。詳細・生データ・再現手順は各節のリンク先に置く。

## 0. 3行要約

- 基本方式の toy 設定（`q=7,31,127`）では binding 反例を確認した。MNO26 が再利用する CMNW commitment でも `q=2,000,003` から `q=67,108,859` まで（`n=1`）の toy で反例を確認した。
- 環方式は scaled `n=1,2,4` で opening-level の反例を作れたが、`n=8` は `β2` にわずかに届かなかった。
- Table 4（`n=76`）は `K'=160` でも最小 `2^59` 台で `β2≈2^40` に届かず、full gate も未実装のままである。

> **主張しないこと**
> - Table 4 の binding を破ったとは主張しない。
> - MNO26 の論文パラメータ・実用パラメータの binding を破ったとは主張しない。MNO26 は
>   §4.1 で CMNW24 の commitment をそのまま使うため、基本方式の toy 反例が適用できるだけである。
> - Table 4 が安全であるとも主張しない。示したのは、この環境・この手法・この時間範囲で
>   短い反例を見つけられなかった、という計算上の観測である。
> - opening レベルの反例と、環方式の SIS 抽出を含む full gate を混同しない。
>   `judge_openings` は `full_gate=False`、`sis_extraction="not_implemented"` のままである。

## 1. やったこと

1. **基本方式（有限体 `Z_q`）の小規模 binding 調査**
   - random Setup と固定 `t` に対して第二 opening を探索し、`q=7,31,127` の toy 設定で
     異なる `f` を持つ 2 opening を確認した。
   - MNO26 が §4.1 で再利用する CMNW commitment についても、`q=2,000,003` から
     `q=67,108,859` まで（`n=1`）の zero-commitment 型反例を確認した。実装は `cmnw24_recovery/kernel_attack.py`。
   - これは小規模な基本方式の反例であり、Table 4 の環方式や MNO26 の論文パラメータの破りではない。
   - 詳細: [`binding-investigation.md`](binding-investigation.md)、
     [`binding-kernel-attack.md`](binding-kernel-attack.md)。

2. **環方式の opening 検査**
   - Eq.(18) の `f`、`s1`、`s2`、ノルム条件を検査する `cmnw24_ring/binding.py` を追加した。
   - 同じ `t` に対する 2 opening の `f` の差を opening-level で判定する。
   - 詳細: [`ring-binding-checks.md`](ring-binding-checks.md) §1。

3. **A2 kernel 攻撃**
   - `A2 y = 0 (mod q)`、`G y ≠ 0`、`‖y‖∞ ≤ β2` を満たす短い `y` を探す。
   - 見つかれば `t=0` に対し、全ゼロ opening と `f=G y`、`s2` の先頭ブロックだけ `y` とする
     opening が同じ commitment を開く。
   - `K'` 個の環変数を選び、unit pivot のみの RREF から q-ary kernel 格子を作る。
     行を「pivot の `q e_i` 行 → 自由変数行」、列を「pivot → 自由」の順に並べた
     triangular 入力を flatter に渡した。
   - 実装: `cmnw24_ring/binding_attack.py`。格子生成、候補検査、2 opening 構成、
     `ring_open_check`/`judge_openings` の実行を提供する。
   - 回帰テスト: `tests/test_ring_binding_attack.py` の 7 件。

4. **scaled 実験と Table 4 実験**
   - Table 4 と同じ `q`（60 bit）、`d=32`、`δ=2^20`、`κ=8`、`r0/r1/r2=6/3/3` を使い、
     `n` だけを小さくした scaled 設定で end-to-end を確認した。
   - Table 4 は `n=76`、`K'=130/153/154/160` の部分格子を flatter で還元した。
   - 2026-12-07 の K'=153/154/160 は `-rhf 1.002` で実行した。従来 `-rhf 1.01` で
     OOM した K'=154/160 も今回は完走した。
   - 結果の provenance: [`table4_a2_k153_k154_k160_rhf1002_v1.json`](../results/table4_a2_k153_k154_k160_rhf1002_v1.json)。

## 2. わかったこと

| 対象 | 結果 | 備考 |
|---|---|---|
| 基本方式 `q=7,31,127` | binding 反例あり | 小規模な基本方式のみ |
| MNO26 が使う基本方式 `q=2,000,003`〜`67,108,859, n=1` | binding 反例あり | toy。§10 に各 q の trials。論文パラメータではない |
| 環方式 scaled n=1,2,4 | opening-level 成功 | n=4 最良 `3,709,653 ≈2^21.8` |
| 環方式 n=8 K'=16 | 最良 `1.526×10^12 ≈2^40.47` | `β2` の約 1.23 倍で未達 |
| Table 4 K'=130 | 最小 `≈2^59.0` | `β2≈2^40.17` に未達 |
| Table 4 K'=153/154 | 最小 `5.7573×10^17 ≈2^59.0` | `-rhf 1.002`、RSS 19.1/19.4 GiB |
| Table 4 K'=160 | 最小 `5.7507×10^17 ≈2^59.0` | `-rhf 1.002`、RSS 21.2 GiB |

- **Table 4 の binding 反例は見つかっていない。** K'=160 でも最小ノルムは `2^59` 台で、
  `β2` まで約 19 bit 足りない。
- **K' を増やしても単調に改善しない。** K'=153→160 で最小はほぼ変わらず、alpha も
  `0.01225 → 0.01172` 程度の改善にとどまった。K'=153 の second pass は first pass と
  出力 SHA-256 が一致した。
- **flatter の還元品質が頭打ちになっている。** target alpha は `0.005765` だが、
  K'=160 の達成値は `0.011719`（rhf `1.00427`）で、目標に届いていない。
- **メモリだけが障壁ではない。** K'=160 は 21.2 GiB で、23 GiB ホストの限界に近い。
  一方、Gaussian heuristic が使えるなら K'=130〜160 でも `β2` 以下の短いベクトルが
  存在してよい計算になり、実際の出力 `2^59` はそれより大幅に悪い。q-ary 格子の
  短い方向を flatter が取り切れていない可能性が高い。
- **GPU は今回の律速を直接解消しない。** RTX 5060（8.5 GiB VRAM）を CuPy 14.2.0 が
  認識し、Explicit P-layout GPU 回帰 2 件は pass したが、flatter は host RAM 律速で
  あり、格子還元には使っていない。
- **full gate は閉じたまま。** `full_gate=False`、SIS 抽出器は未実装である。

## 3. 現時点の推測

- 64 GiB ホストでは K'=200〜250 程度まで試せる見込み（K'=200 で約 33 GiB、
  K'=250 で約 52 GiB の粗い外挿）。ただし K'=160 までの傾向を見る限り、
  最小ノルムが `β2` まで下がる可能性は低い。
- alpha の改善傾向を単純外挿すると target には K'≈325〜375（90〜115 GiB 級）が必要で、
  64 GiB では足りない。さらに K' を増やしても最小ノルムが追随する保証はない。
- 次に試すなら、64 GiB で K'=200/240 を各 1 回だけ実行して改善の有無を確認し、
  改善しなければメモリ増設ではなく、基底の作り方・還元アルゴリズム
  （強い BKZ、sieving、別の格子定式化）を変える方が妥当である。

## 4. 参照

- 詳細な実験と限界: [`ring-binding-checks.md`](ring-binding-checks.md)
- 全体の作業状況: [`work-status-2026-12-04.md`](work-status-2026-12-04.md)
- 攻撃方法論・MSIS 監査: [`binding-attack-playbook.md`](binding-attack-playbook.md)
- 基本方式の小規模反例: [`binding-investigation.md`](binding-investigation.md)、
  [`binding-kernel-attack.md`](binding-kernel-attack.md)
- MNO26 への適用（toy）: [`binding-kernel-attack.md`](binding-kernel-attack.md) §10、
  [`binding_mno26_kernel_q2000003_n1_v1.json`](../results/binding_mno26_kernel_q2000003_n1_v1.json)、
  [`binding_mno26_kernel_q4194301_n1_v1.json`](../results/binding_mno26_kernel_q4194301_n1_v1.json)、
  [`binding_mno26_kernel_q16777213_n1_v1.json`](../results/binding_mno26_kernel_q16777213_n1_v1.json)、
  [`binding_mno26_kernel_q33554393_n1_v1.json`](../results/binding_mno26_kernel_q33554393_n1_v1.json)、
  [`binding_mno26_kernel_q67108859_n1_v1.json`](../results/binding_mno26_kernel_q67108859_n1_v1.json)
- Table 4 の A2 格子結果:
  [`table4_a2_k153_k154_k160_rhf1002_v1.json`](../results/table4_a2_k153_k154_k160_rhf1002_v1.json)
