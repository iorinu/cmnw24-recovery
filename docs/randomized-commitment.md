# G^{-1}_rand に置き換えた commitment の toy 監査

## 目的と範囲

CMNW24 §4 の決定的な commitment は `s_j = G^{-1}(...)` と桁分解を使うため、同じ `f` に対して常に同じ `t` を返す。ここでは `G^{-1}` を条件付き離散 Gaussian `G^{-1}_rand` に置き換え、commitment `t` が statistically hiding に近づく条件と、その witness を使った基本対話プロトコルの transcript から依然として witness を復元できるかを toy で確認する。

- `G^{-1}_rand(u)` は `ρ_σ(x) = exp(-π (x/σ)^2)` を各桁に独立に掛けた分布を `G y = u (mod q)` で条件付けたもの。
- `mode="all"`: 全層 `s_l, ..., s_0` を `G^{-1}_rand` でサンプルする。
- `mode="top_only"`: `s_l = G^{-1}_rand(f)` だけをランダム化し、下位層は決定的な `G^{-1}` のままにする比較用モデル。
- 実装は `cmnw24_recovery/randomized_commitment.py`。block layout の gadget は出力座標ごとに独立な `α` 桁ブロックへ分解できるため、小規模 `q` では条件付き分布を厳密列挙する。`q^α > 500,000` や `q^(κnτ) > 1,000,000` は拒否する。
- 乱数は再現用の `random.Random` であり、暗号用ではない。論文のパラメータ・安全性主張の検証ではない。

このモジュールは基本方式の commitment 自体を `G^{-1}_rand` に置き換えた比較であり、§1.2 の一様マスク `h`、`[BTT22]` の generalized rejection sampling、opening proof の ZK wrapper は扱わない。質問への要約回答は [`docs/mno26-randomized-commitment-answer.md`](mno26-randomized-commitment-answer.md) にある。

## 実行方法

```bash
uv run --offline python -m cmnw24_recovery.randomized_commitment \
  --preset toy31 --sigmas 2,4,5,6,8 --modes all,top_only --sessions 32 \
  --out results/randomized_commitment_toy31_v2.json
```

`--out` は `write_new_json` を使うため、既存ファイルは上書きしない。再実行する場合は新しい出力名を指定する。

binding 継承と shift 攻撃の検査も新しい名前で保存する:

```bash
uv run --offline python -m cmnw24_recovery.randomized_commitment \
  --preset toy31 --sigmas 4,6 --modes all,top_only --sessions 8 --no-recovery \
  --out results/randomized_commitment_toy31_binding_v2.json
```

v1 の結果は `results/randomized_commitment_toy31_v1.json` と
`results/randomized_commitment_binding_toy31_v1.json` に残している。
v2 は v1 の TV・復元に、複数メッセージ対の exact TV、t のみからの最適
2 メッセージ識別確率、決定的 commitment の baseline を追加した記録である
（下の「直接解読」節）。

テスト:

```bash
uv run --offline python -m unittest tests.test_randomized_commitment -v
```

## 結果: q=31, δ=4, ℓ=2

`results/randomized_commitment_toy31_v1.json` の記録。パラメータは `q=31, n=1, r=2, κ=1, τ=1, ℓ=2, δ=4, β=1`、`A` は `random_setup` seed 0、`f_0=0`, `f_1=e_0`、復元用 `f` は message seed 0、sessions 32。

| σ | mode | t の exact TV | 受理 (empirical β) | 元の β0=1 で受理 | 復元 |
|---:|---|---:|---:|---:|---|
| 2 | all | 7.092e-01 | 32/32 | 0/32 | recovered (`f`, 全 `s` 一致) |
| 2 | top_only | 8.865e-01 | 32/32 | 0/32 | recovered (`f`, 全 `s` 一致) |
| 4 | all | 8.137e-05 | 32/32 | 0/32 | recovered (`f`, 全 `s` 一致) |
| 4 | top_only | 1.321e-02 | 32/32 | 0/32 | recovered (`f`, 全 `s` 一致) |
| 5 | all | 2.585e-08 | 32/32 | 0/32 | recovered (`f`, 全 `s` 一致) |
| 5 | top_only | 2.080e-03 | 32/32 | 0/32 | recovered (`f`, 全 `s` 一致) |
| 6 | all | 3.153e-12 | 32/32 | 0/32 | recovered (`f`, 全 `s` 一致) |
| 6 | top_only | 5.206e-04 | 32/32 | 0/32 | recovered (`f`, 全 `s` 一致) |
| 8 | all | 0.000e+00 | 32/32 | 0/32 | recovered (`f`, 全 `s` 一致) |
| 8 | top_only | 3.412e-05 | 32/32 | 0/32 | recovered (`f`, 全 `s` 一致) |

- all-layer は `σ ≈ δ` で TV が `8e-5` 程度、`σ = 1.25δ` で `2.6e-8`、`σ = 1.5δ` で `3e-12` まで下がった。toy ではおおむね `σ ≈ 1–1.5δ` 以上が hiding の目安になる。
- 同じ `σ` では all-layer の方が top-only より TV が小さい。最上位層だけランダム化しても下位層の決定的な桁分解が残るため。
- 復元用 witness のノルムは層ごとに最大 2–8 程度で、元の `β0=1` では全セッションが拒否される。経験的なノルム上限 `β_used=max(1, max norms)` に置き換えると全セッションが受理され、`recover` は `status="recovered"`、`f_equal=true`、全層 `s_equal=true` を返した。
- したがって、commitment `t` の分布が hiding に近づいても、基本方式の対話プロトコルは `y_0=s_0` と折り畳み層を送るため、ノルム上限を広げて受理される設定では transcript から witness を復元できる。commitment の hiding と対話プロトコルの ZK は別問題である。
- 逆に、元の `β0=1` のままでは 0/32 しか受理されない。`G^{-1}_rand` の Gaussian witness は元の短いノルム関係に入らず、`β` を広げて初めて opening が受理される点に注意する。

### v2: t のみからの直接解読と複数メッセージ対

`results/randomized_commitment_toy31_v2.json`（パラメータと sessions は上と同じ）では、`f_0=0` と 12 個の `f_1`（`unit_0..unit_7` と乱数 4 個）について exact TV を計算し、t だけを見る等確率 2 メッセージ仮説の最適 Bayes 識別成功確率 `(1+TV)/2` を記録した。v1 の `f_1=e_0` の TV・復元結果は v2 でも同じ値である。

| σ | mode | 主対 `e_0` の TV | 12 対の最大 TV（最悪 pair） | 主対の最適識別成功確率 | 12 対の最大識別成功確率 |
|---:|---|---:|---:|---:|---:|
| 2 | all | 7.092e-01 | 7.504e-01 (`unit_4`) | 0.8546 | 0.8752 |
| 2 | top_only | 8.865e-01 | 9.004e-01 (`unit_6`) | 0.9433 | 0.9502 |
| 4 | all | 8.137e-05 | 1.180e-04 (`unit_4`) | 0.500041 | 0.500059 |
| 4 | top_only | 1.321e-02 | 4.881e-02 (`unit_7`) | 0.5066 | 0.5244 |
| 5 | all | 2.585e-08 | 6.017e-08 (`unit_4`) | 0.500000013 | 0.500000030 |
| 5 | top_only | 2.080e-03 | 9.679e-03 (`unit_7`) | 0.5010 | 0.5048 |
| 6 | all | 3.153e-12 | 1.040e-11 (`unit_4`) | 0.500000000002 | 0.500000000005 |
| 6 | top_only | 5.206e-04 | 3.318e-03 (`random_0`) | 0.50026 | 0.50166 |
| 8 | all | 0（浮動小数点では 0） | 1.08e-16 (`random_1`) | 0.5 | 0.5 |
| 8 | top_only | 3.412e-05 | 3.082e-04 (`random_0`) | 0.500017 | 0.500154 |

- 決定的 commitment baseline は `t_0=[0]`, `t_1=[8]`、TV=1、最適識別成功確率=1.0（ランダム推測 0.5 から advantage 0.5）。all-layer `G^{-1}_rand` は σ=4 で主対・最大対ともほぼ 0.5、σ=6 では 1e-11 程度まで下がる。これが「t のみから f_0/f_1 を解読できるか」に対する toy の直接的な答えである。
- top_only は σ を上げても最大 TV が all-layer より大きく、σ=4 の最大対は 0.0488（識別成功 0.524）で残る。最上位層だけのランダム化では下位の決定的な折り畳みが残るため、commitment を統計的に隠すには全層の `G^{-1}_rand` が必要という toy の結果である。
- σ=8 の all-layer の主対 TV は浮動小数点で 0 と表示されるが、これは数値的な桁落ち/裾打ち切りを含む観測値であり、解析的な完全 hiding の証明ではない。σ=4〜6 でも TV は非ゼロのまま減少している。
- transcript からの復元は、上と同じく `β_used`（3〜8）では 32/32 受理・`f` と全層 `s` が一致し、元の `β0=1` では 0/32 受理である。t の hiding と、base protocol transcript からの witness 復元は両立する。「解読」の対象を t のみ（ほぼ不能）と transcript（β を広げると可能）で区別する必要がある。

### binding 継承と mask-shift 攻撃の検査

`results/randomized_commitment_toy31_binding_v2.json`（`--preset toy31 --sigmas 4,6 --modes all,top_only --sessions 8 --no-recovery`）に、all-layer `G^{-1}_rand` が base relation の binding を継承することと、単一ベクトル mask 型の shift 攻撃が移植できないことを記録した。v1 の `results/randomized_commitment_binding_toy31_v1.json` と同じ検査結果である。

- **shift 攻撃**: 単一ベクトル型 `t' = (I⊗A)(s_0 + y)` では、`y' = y + s_0(f_0) - s_0(f_1)` で二重 opening が作れる。all-layer 版では最下層を f_0 の randomized witness にして上位層を f_1 の deterministic chain に差し替えた混合 witness を検査し、`mixed_witness_accepted=false`、`bottom_relation_matches_f1=false`、`shift_attack_blocked=true` を σ=4,6 の all/top_only 全行で確認した。all-layer 版は各層の関係 `G s_j = (I⊗A)s_{j+1}` も検証するため、単一ベクトル型の shift はずれない。
- **binding 継承**: randomized commitment の受理条件は、拡大した `β` の下での base relation `open_check` と同じである。したがって base の canonical collision が toy にあれば randomized 版も同じ 2 opening を受理する（`binding_inheritance.inherits_base_collision=true`）。`q=31, δ=4` の toy では `t=[8]`, `f_0=[1,0,...]`, `f_1=[4,0,...]`, `β_used=3` で base/randomized の両方が受理された。これは all-layer の hiding 化が新たに作った衝突ではなく、toy の base scheme が持つ衝突である。
- 実パラメータでは base relation の衝突探索が MSIS の困難性に帰着する。all-layer 版はその binding をそのまま継承するが、`β` を Gaussian witness に合わせて広げる必要があり、同じノルム上限の下での MSIS 安全性への影響は未評価である。

## q=7, δ=2 の小規模確認

同じモジュールの exact TV では、`q=7, n=1, r=2, κ=1, τ=1, ℓ=2, δ=2`、`A` seed 0、`f_0=0, f_1=e_0` に対して次を観測した。

- all-layer: `σ=1` で TV 約 `0.9935`、`σ=2` で約 `0.0235`、`σ=3` で約 `6.7e-7`、`σ=4` で約 `1.7e-12`。
- top-only: `σ=3` で約 `0.017`、`σ=4` で約 `0.0033`。

## 注意と限界

- exact TV は `mod q` の剰余分布を全列挙し、整数リフトの裾を `±12σ` 程度で打ち切った数値である。解析的な統計的距離の証明ではない。
- binding 監査は toy の base canonical collision の継承を確認したもので、実パラメータの binding や MSIS 安全性を評価したものではない。all-layer 版は base binding を継承するが、Gaussian witness 用に `β` を広げるコストが残る。
- shift 攻撃の検査は単一ベクトル mask 型を all-layer 版に移植したもので、他の二重 opening 攻撃や、§1.2 の ZK wrapper を付けた構成の安全性を網羅しない。
- 厳密監査は `n=1` かつ `q^α`, `q^(κnτ)` が列挙可能な toy に限る。`n>1` のサンプラは実装しているが、厳密 TV 監査は `n=1` のみ。
- 復元監査は、サンプルした witness の最大ノルムを経験的な `β` として使う。元の `β0` のままでは受理されないことがあり、受理されることは元の関係 `R_{ℓ,β0}` を満たすことを意味しない。
- commitment `t` の TV・12 対のペア TV・最適 2 メッセージ識別確率を測っており、transcript 全体の TV や §1.2 の masking/ZK wrapper の安全性は測っていない。
- `message_pair_hiding` は 12 対（unit 8 + random 4）の観測であり、全メッセージ・全パラメータの網羅ではない。最適識別確率は t のみを入力とする 2 仮説 Bayes 識別の理論値で、実際の解読器の実装・計算量評価ではない。
- 論文のパラメータ、MSIS 安全性、知識健全性、Fiat–Shamir 変換は検証していない。

## 参照

- [BTT22] Cecilia Boschini, Akira Takahashi, Mehdi Tibouchi.
  "MuSig-L: Lattice-Based Multi-Signature with Single-Round Online Phase."
  In *Advances in Cryptology – CRYPTO 2022, Part II*, LNCS 13508,
  pp. 276–305, Springer, Cham, 2022.
  （§1.2 の generalized rejection sampling の出典。本モジュールはこの rejection
  sampling を実装しておらず、commitment の分布だけを扱う。）
- [MP12] Daniele Micciancio, Chris Peikert. "Trapdoors for Lattices: Simpler,
  Tighter, Faster, Smaller." EUROCRYPT 2012.（`G^{-1}_rand` の離散 Gaussian の
  出典。）
- MNO26: Varun Maram, Ngoc Khanh Nguyen, George O'Rourke.
  "Succinct Lattice-Based Polynomial Commitments with Straight-Line Extractability."
  ASIACRYPT 2026, LNCS 17324, pp. 414–444, DOI `10.1007/978-3-032-45159-0_14`。
  本章は full version ではなく、§1.2 には ZK/masking のスケッチ、§4.1 には
  決定的 commitment がある。本モジュールの `G^{-1}_rand` commitment は、
  chapter の §1.2 の `G^{-1}_rand` を commitment 自体へ自然に流用した toy
  候補であり、full version の構成ではない。
