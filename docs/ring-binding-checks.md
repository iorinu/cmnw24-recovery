# 環方式の opening 検査と scaled A2 kernel 攻撃

対象は `cmnw24_ring/` の Appendix A / Table 4 方式である。有限体上の基本方式
（`cmnw24_recovery/`）の binding 実験とはパラメータも式も混同しない。

> **主張しないこと**
> - Table 4 の binding を破ったとは主張しない。Table 4 の A2 kernel 格子は今回の
>   flatter / fplll では短いベクトルを得られなかった。
> - Table 4 が安全であるとも主張しない。示したのは、この環境・この手法・この時間範囲で
>   発見できなかった、という計算上の観測である。
> - n=1, n=2 の成功は、Table 4 と同じ `q, d, δ, κ, r0, r1, r2` を使いつつ `n` だけを
>   小さくした **scaled パラメータ** の結果である。論文パラメータの攻撃ではない。
> - `judge_openings` の `binding_broken` は opening レベルの判定であり、環方式の
>   Appendix D 相当の SIS 抽出を実装した full gate ではない。
> - 乱数は再現用の `random.Random` であり、暗号学的乱数ではない。

## 1. 追加した検査モジュール

`cmnw24_ring/binding.py` を追加した。`scheme.commit` / `scheme.verify` とは別の関数で
Eq.(18) の関係を検査する。

- `Opening`: `(f, s1, s2)` を保持する。
- `ring_open_check(p, A1, A2, t, f, s1, s2)`: `G s2 = f`、
  `G s1 = (I⊗A2) s2`、`(I⊗A1) s1 = t`、`‖s1‖∞ ≤ β1`、`‖s2‖∞ ≤ β2` を検査する。
- `judge_openings(p, A1, A2, t, op0, op1)`: 同じ `t` に対する 2 つの有効 opening で
  `f` が mod `q` で異なるかを判定する。`full_gate=False`、
  `sis_extraction="not_implemented"` を常に記録する。
- `evaluation_binding_observation(...)`: 同じ評価点 `z` で `u ≠ u′` となる 2 opening に
  ついて、検証者が毎回新しいチャレンジを選ぶ `scheme.run_session` を 2 回実行し、
  両方 `scheme.verify` が受理するかを 1 回観測する。

`tests/test_ring_binding.py` は 6 件で、honest commitment の受理、改ざんの拒否、
`A1=0` の adversarial setup での distinct-`f` 判定、評価観測、区別点なしの扱いを
確認する。`binding_attack` 追加後の全 CPU テストは 287 件 pass、1 skip
（CUDA 依存の既存 skip）だった。

## 2. scaled A2 kernel 攻撃

### 2.1 構成

Table 4 と同じ `q`（60 bit）、`d=32`、`δ=2^20`、`κ=8`、`r0=6`、`r1=3`、`r2=3` を使い、
`n` だけを 1, 2, 4, 8, 76 に変える。`L = r0·r1·r2·n` とする。

`A2` は `n × (r2 n α)` 環行列である。次の条件を満たす環ベクトル `y` を探す。

```
A2 y ≡ 0 (mod q)
G y ≢ 0 (mod q)
‖y‖∞ ≤ β2 = 1,236,949,401,600  (≈ 2^40.17)
```

見つかれば、`t=0` に対して次の 2 opening が同じ commitment を開く。

- opening 0: `f=0`, `s1=0`, `s2=0`
- opening 1: `f=G y`, `s1=0`, `s2` の先頭ブロックだけ `y`、残り 0

`f` は capacity 個の環元にゼロ詰めする。`(I⊗A2)s2=0` なので
`G s1 = (I⊗A2)s2 = 0`、`A1 s1=0` である。`A1` は任意でよいが、実験では
`random.Random(100+n)` で生成した。

### 2.2 格子

`A2` の列のうち `K'` 個の環変数（`K'·d` scalar 変数）を選び、環 RREF で
`rank = n` のピボットを取る。自由変数ごとの kernel 行と、ピボット列の `q e_i` 行で
q-ary kernel 格子を作る。

- 次元: `K'·d`
- 余次元: `n·d`（フル rank のとき）
- 行列式: `q^(n·d)`
- 攻撃目標: `β2`

`K'=n` では自由変数が 0 なので非零解はない。`K'` を rank より少し大きくすると
自由変数が増え、Gaussian heuristic の最短ベクトルが下がる。たとえば Table 4
（`n=76`）で `K'=130` のとき、次元 4,160、rank 2,432、root determinant
`2^(60·76/130) ≈ 2^35.1` である。

### 2.3 結果

flatter は Nix の `flatter-0-unstable-2025-08-25` を使った。既存の scaled 結果は
主に `-rhf 1.01`、Table 4 の K'=153/154/160 は `-rhf 1.002` で実行した。
出力行のうち、mod `q` で中心化したノルムが最小の非零行を候補とした。
候補は必ず `A2 y=0` と `G y≠0` を確認している。

| n | K' | 次元 | rank | 最良ノルム | β2 以下 | 備考 |
|---:|---:|---:|---:|---:|---|---|
| 1 | 9 | 288 | 32 | 3,264 (2^11.7) | yes | scaled 成功 |
| 2 | 18 | 576 | 64 | 181,111 (2^17.5) | yes | scaled 成功 |
| 4 | 36 | 1,152 | 128 | 2^59 台 | no | 非 triangular、flatter 60 秒 |
| 4 | 36 | 1,152 | 128 | 3,709,653 (2^21.8) | yes | triangular、flatter 29 分、全行 2^22〜2^24 |
| 8 | 72 | 2,304 | 256 | 2^59 台 | no | flatter 約 7 分 |
| 8 | 12 | 384 | 256 | 1.41×10^14 (2^47.0) | no | 部分集合 |
| 8 | 14 | 448 | 256 | 9.51×10^12 (2^43.1) | no | 部分集合 |
| 8 | 16 | 512 | 256 | 1.526×10^12 (2^40.47) | no | β2 の約 1.23 倍 |
| 8 | 48 | 1,536 | 256 | 2^59 台 | no | 部分集合 |
| 8 | 17 | 544 | 256 | 3.81×10^23 (2^79) | no | triangular、28 分、alpha 0.0407 |
| 8 | 20 | 640 | 256 | 1.23×10^22 (2^74) | no | triangular、80 分、alpha 0.0399 |
| 76 | 130 | 4,160 | 2,432 | 5.74×10^17 (2^59.0) | no | 非 triangular、約 66 分 |
| 76 | 130 | 4,160 | 2,432 | 5.76×10^17 (2^59.0) | no | triangular、12 分、alpha 0.0144 |
| 76 | 153 | 4,896 | 2,432 | 5.7573×10^17 (2^59.0) | no | triangular、`-rhf 1.002`、13:47、RSS 19.1 GiB、2nd pass も同一出力 |
| 76 | 154 | 4,928 | 2,432 | 5.7573×10^17 (2^59.0) | no | triangular、`-rhf 1.002`、14:33、RSS 19.4 GiB |
| 76 | 160 | 5,120 | 2,432 | 5.7507×10^17 (2^59.0) | no | triangular、`-rhf 1.002`、15:35、RSS 21.2 GiB |
| 76 | 160 | 5,120 | 2,432 | — | — | triangular、`-rhf 1.01`、27 分でメモリ不足、出力なし |
| 76 | 154 | 4,928 | 2,432 | — | — | triangular、`-rhf 1.01`、29 分でメモリ不足、出力なし |
| 76 | 154 | 4,928 | 2,432 | — | — | 非 triangular、約 42 分でメモリ不足、出力なし |

n=4 の非 triangular 入力では flatter の出力に 128 本の 60-bit 行と 1,024 本の
自由変数行が残り、自由変数行のピボット成分が q-scale のままだった。
`-rhf 1.001` でも 70 秒で同じ結果だった。fplll の LLL `fast` は 181 秒で
`infinite loop in babai` になり、部分出力の最小は 2^48 だった。fplll の BKZ-20 は
700 秒で timeout した。

一方、後述の lower-triangular 入力を同じ n=4 に使うと、flatter は 29 分で
alpha 0.0217（rhf 1.0111）まで還元し、全 1,152 行が 2^22〜2^24、最良
3,709,653（2^21.8）になった。したがって n=4 の失敗は格子の問題ではなく、
flatter に入力する向き・行順の問題だった可能性が高い。

n=8 の K'=16 は目標まで約 0.3 bit だった。しかし K'=17（28 分）は alpha 0.0407・
最良 2^79、K'=20（1 時間 20 分）は alpha 0.0399・最良 2^74 で、K' を増やせば
必ず改善するわけではない。Table 4 の K'=130 は次元が大きく、
同じ手法の延長では届かなかった。

### 2.4 scaled n=1,2,4 の end-to-end 確認

n=1, n=2, n=4 では、flatter の出力行から得た `y` を使って 2 opening を作り、
`ring_open_check` と `judge_openings` を通した。

| n | `‖y‖∞` | opening 0 | opening 1 | `judge_openings` | 評価観測 |
|---:|---:|---|---|---|---|
| 1 | 3,264 | ok | ok | `binding_broken=True`（opening-level） | 両方受理、`z=0` で `u0=0`, `u1≠0` |
| 2 | 181,111 | ok | ok | `binding_broken=True`（opening-level） | 両方受理、`z=0` で `u0=0`, `u1≠0` |
| 4 | 3,709,653 | ok | ok | `binding_broken=True`（opening-level） | 両方受理、`z=0` で `u0=0`, `u1≠0` |

`judge_openings` の `delta` は `norm_s1=0`、`norm_s2=‖y‖∞`、
`A1_delta_s1_zero=True`、`G_delta_s1_equals_A2_delta_s2=True` だった。
`f` の差は非零で、`G y` の最初の環元が評価値に現れる。

この構成では `y` 自身が `A2` の短い kernel vector であり、MSIS の候補にはなっている。
ただし `judge_openings` は環方式の Appendix D の抽出器を実装していないため、
`full_gate` は false のままである。opening レベルの反例と full gate を混同しない。

### 2.5 triangular 入力

flatter は入力が lower-triangular でないと
`Skipped determining input profile, as input is not lower-triangular.` と警告する。
q-ary kernel 基底は、行を「ピボットの `q e_i` 行 → 自由変数行」、列を
「ピボット scalar 座標 → 自由 scalar 座標」の順に並べると lower-triangular になる。
この並べ替えは座標の置換と基底の行順の変更だけであり、格子の幾何は変えない。

n=4 の 1,152 次元で triangular 入力を flatter `-rhf 1.01` に与えると、入力 profile が
認識され、行列式 `2^7680` が表示された。実行は 28 分 59 秒（user 10,458 秒、16 並列）、
最大 RSS 3.1 GiB で完了し、alpha 0.0217 を得た。出力行を元の座標に戻すと、全行が
2^22〜2^24、最良 3,709,653 で `A2 y=0`、`G y≠0`、`‖y‖∞ ≤ β2` を満たした。
n=1,2,4 の end-to-end 確認も通った。

Table 4 の K'=130（4,160 次元）でも triangular 入力を flatter `-rhf 1.01` に与えた。
入力 profile と行列式 `2^145920` が認識され、12 分 14 秒（最大 RSS 12.7 GiB）で
alpha 0.0144（rhf 1.00416）まで還元された。しかし、出力行を元の座標に戻して
中心化すると、非零行の最小ノルムは 2^59 台のままで、`β2` を満たす行はなかった。

これは、K'=130 では自由 scalar 次元が `(130-76)·32 = 1,728` で、q 行の本数
`76·32 = 2,432` より小さいためと考えられる。flatter の profile は改善しても、
短い方向が多数の行の結合としてしか現れず、行単体が短くならない。n=4 では
自由 scalar 次元 `(36-4)·32 = 1,024` が q 行 `4·32 = 128` より大きく、行単体が
短くなった。Table 4 では `K' > 152` にして自由次元を q 行より大きくする必要がある。
K'=160（5,120 次元、自由 2,688 > 2,432）と K'=154（4,928 次元、自由 2,496 > 2,432）は、
以前 `-rhf 1.01` では 17.8 GiB RSS で `GNU MP: Cannot reallocate memory` となった。
今回 `-rhf 1.002` で再実行すると、K'=153 は 13 分 40 秒・最大 RSS 19.1 GiB、
K'=154 は 14 分 33 秒・最大 RSS 19.4 GiB、K'=160 は 15 分 35 秒・最大 RSS 21.2 GiB で
完走した。しかし最小非零ノルムは K'=153/154 が 5.7573×10^17（2^59.0）、
K'=160 が 5.7507×10^17（2^59.0）で、`β2` には届かなかった。K'=153 の second pass も
alpha 0.0122549 のままで、出力 SHA-256 は first pass と同一だった。自由次元を q 行より
大きくするだけでは短い行は現れず、K'=160 は 23 GiB ホストの限界に近い。K'=200
（6,400 次元）はこのホストでは非現実的である。

### 2.6 再利用可能な実装と一般化

`cmnw24_ring/binding_attack.py` に、上の A2 kernel 攻撃を小さな API として実装した。
`a2_kernel_lattice` は `A2` の列部分集合から triangular q-ary kernel 基底を作り、
`check_kernel_vector` は `A2 y=0`、`G y≠0`、`‖y‖∞ ≤ β2` を検査する。
`openings_from_a2_kernel` は `s2` の先頭ブロックだけ `y` とする 2 opening を作り、
`attack_from_a2_kernel` は `ring_open_check` と `judge_openings` まで通す。
`full_gate` と `sis_extraction` は既存の `judge_openings` のまま閉じている。

構成の要点は次の 2 つである。

- `y` が `A2` の kernel vector なら、`s1=0`、`s2=(y,0,...,0)` として
  `(I⊗A2)s2=0=G s1`、`t=(I⊗A1)s1=0` が成り立つ。`G y≠0` なら
  `f=0` の opening と `f=G y` の opening が同じ `t` で異なる `f` を持つ。
- `y` のノルムが `β2` 以下なら `ring_open_check` のノルム条件も満たす。したがって
  攻撃は「短い `A2` kernel vector を 1 本見つける」問題に還元される。

一般の衝突ラティスは
`L = {(δs1, δs2) : (I⊗A1)δs1=0, Gδs1=(I⊗A2)δs2}`
と書けるが、A2 kernel 攻撃は `δs1=0` に固定した特別な場合である。一般形は
`r0 n (1+r1)` 本の環方程式と約 16,416 個の環変数を持ち、A2 のブロック構造を
使う場合より格子がはるかに大きい。そのため、まず A2 kernel の部分集合格子を
還元する方針が現実的である。

部分集合 `K'` の格子は次元 `K' d`、q 行 `n d`、自由 scalar 次元 `(K'-n)d` を持つ。
`K' > 2n` なら自由次元が q 行を上回り、行単体が短くなる可能性がある。Table 4 では
`2n=152` なので `K'≥153` が必要である。今回 `K'=153/154/160` は `-rhf 1.002` で
完走したが、最小は 2^59.0 のままで `β2` に届かなかった。`K'=160` の最大 RSS は
21.2 GiB で、23 GiB ホストの限界に近い。この実装は格子生成・検証・opening 構成までを
提供するが、格子還元そのもの（flatter/fplll）は外部ツールに依存する。

## 3. 限界

- Table 4 の binding は未達である。完全格子（`K'=684`、21,888 次元）は既存記録で
  OOM しており、今回の `K'=130`（4,160 次元）も全行 2^59 台で終わった。
  `K'=160`（5,120 次元）と `K'=154`（4,928 次元）は `-rhf 1.01` では 17.8 GiB で
  メモリ不足になったが、`-rhf 1.002` では K'=153/154/160 が完走した。それでも最小は
  2^59.0 で `β2` に届かず、K'=160 の最大 RSS は 21.2 GiB だった。このホストで
  `K'` をさらに増やす余裕は小さい。
- `K'` は選んだ部分集合であり、全 684 環変数を網羅していない。部分集合に短い解が
  存在する保証も、存在しない証明もない。
- scaled n=1,2 の成功は、同じ `q,d,δ,κ,r_i` でも `n` が小さいための結果である。
  `n=76` の Table 4 への一般化は示していない。
- 評価 binding は 1 点・1 回の観測であり、繰り返しゲームの成功率や定義全体を
  評価したものではない。チャレンジは検証者 RNG から生成し、攻撃者は指定していない。
- GPU は RTX 5060（8.5 GiB VRAM）だが、flatter は host RAM 律速であり、今回の
  格子還元には使っていない。CuPy の Explicit P-layout GPU 回帰 2 件は pass した。
- `cmnw24_ring/binding_attack.py` と `tests/test_ring_binding_attack.py` は
  格子生成・検証・opening 構成を実装するが、Table 4 の格子還元は未完了である。
  一時スクリプトは `/tmp/opencode/` にあり、リポジトリには含めていない。
  K'=153/154/160 の入出力 SHA-256・実行時間・RSS・最小ノルムは
  [`table4_a2_k153_k154_k160_rhf1002_v1.json`](../results/table4_a2_k153_k154_k160_rhf1002_v1.json)
  に記録した。既存の `results/` は変更していない。
