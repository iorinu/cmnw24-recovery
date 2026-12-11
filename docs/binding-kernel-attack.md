# 基本方式 CMNW24 に対するゼロコミットメント型 binding 攻撃

対象は `cmnw24_recovery/` の §4 基本コミットメント（有限体 `Z_q` 上の方式）である。環方式 `cmnw24_ring/` と Table 4 のパラメータは、この文書では破ったと主張しない（第 6 節）。

> **主張しないこと**
> - 論文の Theorem 4（SIS 帰着）が誤りであるとは主張しない。攻撃は実際に SIS 解を作るため、SIS が困難なら攻撃は失敗する。問題は**具体的なパラメータ選定**である。
> - 論文の Table 4・Table 5・環方式のパラメータを破ったとは主張しない。環方式への拡張は構造的な仮説と未検証の注意にとどめる。
> - MNO26 は §4.1 で CMNW24 の Setup/Commit/Open をそのまま使うため、本攻撃の toy 反例は MNO26 の commitment にも適用できる。ただし MNO26 の論文パラメータ・実用パラメータを破ったとは主張しない（第 10 節）。
> - 暗号学的乱数、定数時間性、Fiat–Shamir、知識健全性、実運用の安全性は評価していない。
> - 本調査の LLL は研究用の純 Python 実装（`fractions.Fraction` による exact LLL）であり、BKZ などの大規模格子攻撃を評価したものではない。

## 1. 記号

`cmnw24_recovery/params.py` と `scheme.py` に合わせる。

- `A ∈ Z_q^{n × rnα}`、`m = rnα`
- `L = r^{ℓ+1} κ n τ`
- `s_j ∈ Z^{r^{j+1}κnτα}`（`j = 0..ℓ`）
- `t ∈ Z_q^{κnτ}`
- opening のノルム上限 `β = p.beta0`（`beta=None` なら `β = δ`）
- gadget `G = I_{r^{ℓ+1}κτ} ⊗ G_n`、`G_n = g ⊗ I_n`、`g = (1, δ, …, δ^{α-1})`

`open_check` が検査する関係は次である。

```
(I_{κτ} ⊗ A) s_0 = t
G s_j = (I_{r^{j+1}κτ} ⊗ A) s_{j+1}   (j = 0..ℓ-1)
G s_ℓ = f
‖s_j‖∞ ≤ β                           (j = 0..ℓ)
```

## 2. 攻撃

### 2.1 構成

次の条件を満たす `Δ ∈ Z^{rnα}` を探す。

```
A Δ ≡ 0 (mod q)
G Δ ≢ 0 (mod q)
‖Δ‖∞ ≤ β
```

`Δ` を最上層 `s_ℓ` の 1 ブロック（長さ `rnα`）に埋め、残りを 0 にする。2 つの opening を次で定義する。

- opening 0: `f = 0`、すべての `s_j = 0`
- opening 1: `f' = GΔ`、`s_j = 0 (j < ℓ)`、`s_ℓ` の 1 ブロックだけ `Δ`

どちらも同じ `t = 0` に対する opening である。

### 2.2 なぜ binding 破りになるか

- `t = 0`、`s_0 = 0` なので `(I_{κτ} ⊗ A)s_0 = 0`。
- `j < ℓ-1` では両方の `s_j`, `s_{j+1}` が 0。
- `j = ℓ-1` では `G s_{ℓ-1} = 0`、`(I ⊗ A)s_ℓ = AΔ = 0`。
- `G s_ℓ = GΔ = f' ≢ 0`。
- ノルムは 0 または `‖Δ‖∞ ≤ β`。

したがって `open_check` は両方の opening を受理し、`f = 0 ≠ f' (mod q)` である。ゼロコミットメント `C = 0` は `f = 0` の正直なコミットメントでもあるため、ランダムな `A` に対しても成立する。

### 2.3 Appendix D の SIS 帰着との関係

`j*` を `(I_{r^jκτ} ⊗ A)s_{0,j} ≡ (I_{r^jκτ} ⊗ A)s_{1,j}` が成り立つ最大の `j` とする。今の構成では `j* = ℓ` で、次が成り立つ。

```
(I_{r^ℓκτ} ⊗ A) s_{0,ℓ} = 0
(I_{r^ℓκτ} ⊗ A) s_{1,ℓ} = AΔ = 0
G s_{0,ℓ} = 0 ≠ GΔ = G s_{1,ℓ}
```

よって `Δ` は `A` の SIS 解であり、`‖Δ‖∞ ≤ β ≤ 2β` を満たす。Theorem 4 の帰着と矛盾しない。攻撃が成功するのは、この SIS インスタンスが実際に容易なパラメータだからである。

### 2.4 評価 binding への拡張

`f' = GΔ` は非零なので、`f'(z) ≠ 0` となる評価点 `z` が存在する（`z = 0` で非零ならそのまま使える）。opening 0 の評価値は `0`、opening 1 は `f'(z)` である。opening 1 の witness `(s', f')` は関係を満たすため、正直証明者として評価証明を実行すれば検証者に受理される。これは同じ `z` で異なる `u` を両方受理させる評価 binding の破りになる。

## 3. 短い kernel vector の存在と探索

### 3.1 Minkowski 上界

`ker_q(A) = {x ∈ Z^m : Ax ≡ 0 (mod q)}` はランク `m`、余体積 `q^n` の格子である。Minkowski の第一定理より、最短非零ベクトルのノルムは

```
λ1 ≤ √m · q^{n/m}
   = √(rnα) · q^{1/(rα)}
   ≈ √(rnα) · δ^{1/r}          （δ^α ≈ q のとき）
```

を満たす。これが `β` 以下なら、攻撃用の `Δ` が存在する。`β = δ` の場合の十分条件は

```
√(rnα) · δ^{1/r} ≤ δ
⇔ rnα ≤ δ^{2 - 2/r}
```

である。`r ≥ 2` で `m = rnα` が `δ` に対して小さすぎる場合、この条件は容易に満たされる。`β = δ/2` でも同様のオーダーである。

### 3.2 LLL による構成

`A` の成分のうち可逆な列 `j` を選ぶ（`q` が素数で `A` が一様なら、実質すべての列が可逆）。

```
基底（行ベクトル）:
  q e_j
  e_i - (A_i · A_j^{-1} mod q) e_j    (i ≠ j)
```

この基底が `ker_q(A)` を生成する。これを exact LLL（Lovász 条件のパラメータ `3/4`）で縮約し、縮約後の各行について次を確認する。

1. `Σ_i A_i x_i ≡ 0 (mod q)`
2. `x ≠ 0`
3. `‖x‖∞ ≤ β`
4. `Gx ≢ 0 (mod q)`

条件 4 を満たす行のうちノルムが最小のものを `Δ` とする。`GΔ = 0` の場合は他の行やそれらの小さな整数結合を試す。`n = 1` の場合は `G` の核の余次元が大きいので、実用上は最初の候補で条件 4 を満たすことが多い。

本調査で使った LLL は、Gram–Schmidt 係数を `Fraction` で厳密に持つインクリメンタル LLL である。行列のサイズ削減では `b_k ← b_k - round(μ_{k,j}) b_j` を行い、Lovász 条件を満たさなければ隣接行を交換して局所更新する。`m ≤ 128` では純 Python でも数秒以内に終わった。

## 4. 検証結果

### 4.1 パラメータ

特に断りがない限り `q = q60() = prev_prime(2^60) = 1152921504606846883`、`n = 1`、`κ = 1`、`τ = 1`、`β = δ` である。`A` は `scheme.setup(p, random.Random(seed))` で生成した。

| 名前 | `r` | `ℓ` | `δ` | `α` | `L` | `m` | `β` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `L15-r32-a3` | 32 | 2 | `2^20` | 3 | 32768 | 96 | `2^20` |
| `L15-r32-a4` | 32 | 2 | `2^15` | 4 | 32768 | 128 | `2^15` |
| `L15-r8-l4` | 8 | 4 | `2^20` | 3 | 32768 | 24 | `2^20` |
| `L15-r16-k8` | 16 | 2 | `2^20` | 3 | 32768 | 48 | `2^20` |
| `L9-r8-a3` | 8 | 2 | `2^20` | 3 | 512 | 24 | `2^20` |
| custom `L1024-r4-l4` | 4 | 4 | `2^20` | 3 | 1024 | 12 | `2^20` |

### 4.2 結果

`open_check` は両方の opening を受理した。`judge` 列は `binding.judge_binding` の結果である。

| 設定 | seed | `Δ` のノルム | `open_check` | `judge_binding` |
|---|---:|---:|---|---|
| `L15-r32-a3` | 0 | 3 | 両方 true | `binding_broken = true`（blockwise + SIS） |
| `L15-r32-a3` | 1 | 3 | 両方 true | `binding_broken = true`（blockwise + SIS） |
| `L15-r32-a3` | 2 | 2 | 両方 true | `binding_broken = true`（blockwise + SIS） |
| `L15-r32-a3` | 3 | 2 | 両方 true | `binding_broken = true`（blockwise + SIS） |
| `L15-r32-a4` | 0 | 3 | 両方 true | `binding_broken = true`（blockwise + SIS） |
| `L15-r8-l4` | 0 | 4 | 両方 true | `binding_broken = true`（blockwise + SIS） |
| `L15-r16-k8` | 0 | 3 | 両方 true | 未実行（今回の PoC は `κ=τ=1` 前提） |
| `L9-r8-a3` | 0 | 4 | 両方 true | `binding_broken = true`（dense + SIS） |
| `L1024-r4-l4` | 0 | 17 | 両方 true | `binding_broken = true`（dense + SIS） |
| `L1024-r4-l4` | 1 | 16 | 両方 true | 未実行 |
| `L1024-r4-l4` | 2 | 20 | 両方 true | 未実行 |

`L15` は dense checker が作る密行列が上限 `DENSE_ENTRY_CAP = 4,000,000` 成分を超えるため、既定の `judge_binding` は `independent_check_too_large` を返す。これは opening の無効を意味しない。そこで `cmnw24_recovery/independent.py` に blockwise な独立検査を追加し、`judge_binding(..., checker="blockwise")` で full gate を通した。上の表の `L15-r32-a3` seed 0〜3、`L15-r32-a4` seed 0、`L15-r8-l4` seed 0 は、通常 `open_check` 2/2、blockwise 独立検査 2/2、SIS 成功、`f` 相異を満たした。`L15-r16-k8` は今回の PoC が `κ=τ=1` を前提にしており、full gate の対象外である。`L9-r8-a3` と `L1024-r4-l4` は従来の dense checker で full gate を通る。

### 4.3 評価 binding の確認

- `L15-r32-a3`, seed 0, `z = 0`: `u0 = [0]`、`u1 = [2199025352704]`。`run_interactive` による 2 回の対話（各 2 チャレンジ）は両方 `accepted`。
- `L1024-r4-l4`, seed 0, `z = 0`: `u0 = [0]`、`u1 = [18691695575044]`。`evaluation_binding_observation` は `observed_distinct_values_both_accepted` を返し、両方の対話（各 4 チャレンジ）が受理された。`judge_binding` の SIS は `layer_j = 4`、`delta_norm = 17`、`bound_2beta = 2^21`。

`L15` では `evaluation_binding_observation` が内部で `independent_open_check` を呼ぶため `unverified_too_large` になる。そのため、上記は `run_interactive` を直接使った確認である。

## 5. 論文 artifact との関係

論文 artifact の `compact_script.py` は `beta = delta / 2` とし、MSIS の検査に

```
findMSISdelta(8 * kappa * beta2 * d, ...)
findMSISdelta(8 * kappa * betap * d, ...)
```

などを使っている。これらは座標ごとの special soundness と relaxed binding 用の bound であり、コミットメント binding の `2β` より大きい。

**これは検査の欠落を意味しない。** 同じ `n`, `m`, `q` の SIS では、ノルム上限が小さいほど解は見つけにくい（上限 `β'` の解は、より大きい上限 `β'' ≥ β'` の解でもある）。したがって、`8κβd` などの大きい上限で SIS が困難と確認できていれば、同じ行列に対する `2β` の SIS も困難である。artifact の検査が binding に対して不十分になりうるのは、検査している行列の次元（`n`, `m`, `d`）や構造が binding 帰着で使うものと一致しない場合に限られる。この一致は本調査では確認していない。

また、本文書で攻撃に成功した `L15-r32-a3` などは `n = 1` の実験用設定であり、artifact が選ぶパラメータではない。この結果から artifact のパラメータ検査に欠陥があるとは結論できない。パラメータを新たに選ぶ場合は、binding 帰着で使う行列について `2β` の SIS が困難であること、少なくとも `λ1(ker A) > 2β` であることを確認すればよい。

## 6. 環方式・Table 4 への拡張（未検証）

環方式のコミットメントは、記号を省略すると次の形である。

```
s2 = G^{-1}(f)
s1 = G^{-1}((I ⊗ A2) s2)
t  = (I ⊗ A1) s1
```

基本方式と同じ発想で、`s1 = 0`、`s2 = Δ`、`A2Δ = 0`、`GΔ ≠ 0` とすれば、`t = 0` かつ `(I ⊗ A2)s2 = 0` なので、2 つの opening を作れる。問題は、`A2` の module-SIS カーネルからノルム `β` 以下の `Δ` を実際に見つけられるかである。

Table 4 の L=2^12 列では `r2 = 3`、`n = 76`、`α = 3`、`d = 32` なので、実効次元は

```
m = r2 · n · α · d = 3 · 76 · 3 · 32 = 21,888
```

である。Minkowski 上界は

```
λ1 ≤ √m · q^{nd/m} ≈ 2^13.9
```

で、実装上の正規 opening 上限 `β = δ − 1 = 2^20 − 1` より小さい。これは短いベクトルの**存在**を示唆するが、21,888 次元でそれを効率的に発見できるかは別問題である。本調査では環方式の短い module-SIS 解を構成しておらず、Table 4 を破ったとは主張しない。artifact の `findMSISdelta` はこの設定を困難側と報告しており、存在上界と攻撃コストの関係は未解決である。

### 6.1 完全 q-ary kernel 格子の試行（2026-12-04）

既存の K'=150〜400 の試行は、Gauss–Jordan の自由変数だけから作る RREF 部分格子（次元 `(K'−n)d`）を還元していた。完全な `A2` の q-ary kernel は、これに pivot 列の `q e_i` 行（`n·d = 2,432` 行）を加えた次元 `K'·d` を持つ。そこで L=2^12 の `A2` について、次の完全格子を生成した。

| K' | 完全次元 | 自由変数部分 | pivot q 行 | 入力サイズ | 生成時間 |
|---:|---:|---:|---:|---:|---:|
| 320 | 10,240 | 7,808 | 2,432 | 約 0.5 GB | 142 秒 |
| 400 | 12,800 | 10,368 | 2,432 | 約 0.7 GB | 104 秒 |
| 500 | 16,000 | 13,568 | 2,432 | 約 1.1 GB | 134 秒 |
| 684 | 21,888 | 19,456 | 2,432 | 約 1.7 GB | 280 秒 |

各格子を `flatter -rhf 1.01`、`ulimit -v 21,000,000`（約 21 GiB）で還元したが、K'=320/400/500 は `GNU MP: Cannot allocate memory (size=8 または 16)`、K'=684 は RSS 約 16.4 GiB で `std::bad_alloc` となり、還元済み格子は出力されなかった。K'=500 は 18 GiB 制限でも同じ `GNU MP` エラーだった。したがって、この 23 GiB ホストでは完全 kernel の flatter 還元は K'=320 でも実行できず、Table 4 の短い `Δ` はまだ構成できていない。K'=300 の完全格子は、先行の 9,601 次元 flatter が 23 GiB で OOM したことから今回は実行していない。

## 7. 改良版への含意

- hiding 用のランダム化を追加しても、`t = 0` を作れて `AΔ = 0`、`GΔ ≠ 0` となる `Δ` が残れば、この攻撃は成立しうる。hiding と binding は別に検査する必要がある。
- binding のパラメータ検査では、`2β` に対する SIS の困難性、または少なくとも `λ1(ker A) > 2β` を確認する。`q ≈ δ^α`、`β ≈ δ` で `m = rnα` が小さい設定は避ける。
- 具体的には、`m` を大きくする（`r`, `n`, `α` を増やす）、`δ` を小さくする（固定 `q` なら `α` を増やす）、または gadget とは別のバインディング用コミットメントを設計する、といった選択肢がある。ただし `α` の増加は証明サイズとのトレードオフになる。
- 非正規 opening を探索対象に含めること。既存の `binding.py` の `search_scope = "canonical_openings_only"` では、この攻撃は見つからない。

## 8. 制約と未確認点

- `A` は `random.Random` による再現用の乱数で生成した。暗号学的乱数ではない。
- 基本方式の LLL は純 Python の exact LLL で、`m ≤ 128` の範囲だけを確認した。環方式の完全 kernel は flatter で還元を試したが OOM し、BKZ や大次元の環方式は未検証。
- `L15-r32-a3` の seed 0〜3、`L15-r32-a4` seed 0、`L15-r8-l4` seed 0 は、`judge_binding(checker="blockwise")` で full gate を通した。`L15-r16-k8` は `κ=τ=1` を前提にした今回の PoC の対象外である。`L9` と `L1024` は dense checker で full gate を通した。
- 今回の変更後、全体テスト 292 件（1 skip）を実行して通過した。`tests.test_packed_p_layout.ExplicitPLayoutGPU` はこの環境で実行され通過したが、明示的な `--extra gpu` での再実行はしていない。
- 論文の Table 4・Table 5・環方式の具体的なパラメータに対する攻撃成功は主張しない。

## 9. 再現条件

基本方式のパラメータは `cmnw24_recovery.params.Params` で次のように作る。

```python
from cmnw24_recovery.experiments import q60
from cmnw24_recovery.params import Params

p = Params(q=q60(), n=1, r=32, kappa=1, tau=1, ell=2, delta=2**20)
```

`A` は `cmnw24_recovery.scheme.setup(p, random.Random(seed))` で生成する。第 3.2 節の q-ary 基底を作り、exact LLL（Lovász 条件 `3/4`）で縮約し、第 3.2 節の 4 条件を満たす行を探す。`Δ` を得たら、第 2.1 節の 2 つの opening を作り、`scheme.open_check`、必要なら `binding.judge_binding` で検査する。

`L15` の評価 binding は、`scheme.univariate_points(p, 0)` と `scheme.evaluate` で `f'` の値を確認し、`binding.HonestProver` と `binding.run_interactive` で両方の opening の対話証明を実行する。検証者のチャレンジは `run_interactive` が内部で生成する。コミットメント binding の full gate は `judge_binding(..., checker="blockwise")` で実行する。

## 10. MNO26 への適用（2026-12-11）

Varun Maram, Ngoc Khanh Nguyen, George O'Rourke, *Succinct Lattice-Based Polynomial Commitments with Straight-Line Extractability*, ASIACRYPT 2026（DOI `10.1007/978-3-032-45159-0_14`）を MNO26 と呼ぶ。MNO26 の §4.1 は CMNW24 の `Setup` / `Commit` / `Open` をそのまま使い、binding は CMNW24 Theorem 4 の SIS 帰着を継承すると述べている。したがって第 2 節のゼロコミットメント型攻撃は、MNO26 が使う commitment にもそのまま適用できる。

実装は [`cmnw24_recovery/kernel_attack.py`](../cmnw24_recovery/kernel_attack.py) にあり、結果は `results/binding_mno26_kernel_q*_n1_v1.json` に記録した。`n=1` の random Setup に対する toy 反例であり、MNO26 の論文パラメータ・実用パラメータを破ったものではない。

| 項目 | 結果 |
|---|---|
| パラメータ | `q=2,000,003`（素数）, `n=1`, `r=32`, `κ=τ=1`, `ℓ=2`, `δ=2`, `β=1`, `α=21`, `L=32768` |
| Setup | `random_setup(seed=0)` |
| 探索 | NumPy backend、`search_seed=12345`、`AΔ≡0` かつ `Δ∈{-1,0,1}^672`、`‖Δ‖∞=1` を 456,359 trials で発見 |
| 2 openings | `t=0` に対し `f=0` と `f'=GΔ≠0` |
| 検査 | `open_check` 2/2、blockwise 独立 checker 2/2、SIS `layer_j=2`, norm `1 ≤ 2β=2`、`binding_broken=true` |
| 評価 binding | `z=0` で `u=(0, 1030750)`、fresh challenge の base 対話証明 2/2 受理（各 2 チャレンジ） |

追試では NumPy 探索のスケーリングを確認した。いずれも `n=1`, `r=32`, `ℓ=2`, `δ=2`, `β=1`、setup seed 0、search seed 12345、batch 200,000 で、全ケースが `open_check` 2/2、blockwise 独立 checker 2/2、SIS norm 1、評価 binding 2/2 受理を満たした。

| q（素数） | α | m | trials | u |
|---:|---:|---:|---:|---|
| 4,194,301 | 22 | 704 | 1,998,028 | `(0, 463259)` |
| 16,777,213 | 24 | 768 | 3,228,921 | `(0, 6892685)` |
| 33,554,393 | 25 | 800 | 11,915,457 | `(0, 5430958)` |
| 67,108,859 | 26 | 832 | 13,805,004 | `(0, 11748407)` |

結果ファイルは [`binding_mno26_kernel_q4194301_n1_v1.json`](../results/binding_mno26_kernel_q4194301_n1_v1.json)、[`binding_mno26_kernel_q16777213_n1_v1.json`](../results/binding_mno26_kernel_q16777213_n1_v1.json)、[`binding_mno26_kernel_q33554393_n1_v1.json`](../results/binding_mno26_kernel_q33554393_n1_v1.json)、[`binding_mno26_kernel_q67108859_n1_v1.json`](../results/binding_mno26_kernel_q67108859_n1_v1.json) にある。

限界:

- `n=1` の toy であり、`q` は暗号学的パラメータよりはるかに小さい。攻撃は実際の SIS 解を構成するため、大きなパラメータでは SIS の困難性に帰着する。
- MNO26 の ZK 化と多ラウンド Fischlin transform は実装していない。評価 binding は CMNW の base interactive protocol での観測である。
- したがって「MNO26 の論文パラメータを破った」「MNO26 の安全性主張が誤りである」とは主張しない。

再現（結果ファイルを上書きしないよう、出力先はリポジトリ外の新規パスにする）:

```zsh
uv run --offline --extra gpu python -m cmnw24_recovery.kernel_attack \
  --q 2000003 --n 1 --r 32 --kappa 1 --tau 1 --ell 2 --delta 2 --beta 1 \
  --setup-seed 0 --search-seed 12345 --backend numpy \
  --out "${TMPDIR:-/tmp}/mno26_kernel_q2000003.json"
```

NumPy を使わない場合は `--backend python` を指定する。同じ探索を純 Python で行うため、`q=2,000,003` ではかなり遅くなる。
