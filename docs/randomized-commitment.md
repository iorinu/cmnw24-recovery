# G^{-1}_rand に置き換えた commitment の toy 監査

## 目的と範囲

CMNW24 §4 の決定的な commitment は `s_j = G^{-1}(...)` と桁分解を使うため、同じ `f` に対して常に同じ `t` を返す。ここでは `G^{-1}` を条件付き離散 Gaussian `G^{-1}_rand` に置き換え、commitment `t` が statistically hiding に近づく条件と、その witness を使った基本対話プロトコルの transcript から依然として witness を復元できるかを toy で確認する。

- `G^{-1}_rand(u)` は `ρ_σ(x) = exp(-π (x/σ)^2)` を各桁に独立に掛けた分布を `G y = u (mod q)` で条件付けたもの。
- `mode="all"`: 全層 `s_l, ..., s_0` を `G^{-1}_rand` でサンプルする。
- `mode="top_only"`: `s_l = G^{-1}_rand(f)` だけをランダム化し、下位層は決定的な `G^{-1}` のままにする比較用モデル。
- 実装は `cmnw24_recovery/randomized_commitment.py`。block layout の gadget は出力座標ごとに独立な `α` 桁ブロックへ分解できるため、小規模 `q` では条件付き分布を厳密列挙する。`q^α > 500,000` や `q^(κnτ) > 1,000,000` は拒否する。
- 乱数は再現用の `random.Random` であり、暗号用ではない。論文のパラメータ・安全性主張の検証ではない。

§1.2 の一様マスク `h`、`[BTT22]` の rejection sampling、opening proof の ZK wrapper は実装していない。基本方式の commitment 自体を `G^{-1}_rand` に置き換えた場合の比較である。

## 実行方法

```bash
uv run --offline python -m cmnw24_recovery.randomized_commitment \
  --preset toy31 --sigmas 2,4,5,6,8 --modes all,top_only --sessions 32 \
  --out results/randomized_commitment_toy31_v1.json
```

`--out` は `write_new_json` を使うため、既存ファイルは上書きしない。再実行する場合は新しい出力名を指定する。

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

## q=7, δ=2 の小規模確認

同じモジュールの exact TV では、`q=7, n=1, r=2, κ=1, τ=1, ℓ=2, δ=2`、`A` seed 0、`f_0=0, f_1=e_0` に対して次を観測した。

- all-layer: `σ=1` で TV 約 `0.9935`、`σ=2` で約 `0.0235`、`σ=3` で約 `6.7e-7`、`σ=4` で約 `1.7e-12`。
- top-only: `σ=3` で約 `0.017`、`σ=4` で約 `0.0033`。

## 注意と限界

- exact TV は `mod q` の剰余分布を全列挙し、整数リフトの裾を `±12σ` 程度で打ち切った数値である。解析的な統計的距離の証明ではない。
- 厳密監査は `n=1` かつ `q^α`, `q^(κnτ)` が列挙可能な toy に限る。`n>1` のサンプラは実装しているが、厳密 TV 監査は `n=1` のみ。
- 復元監査は、サンプルした witness の最大ノルムを経験的な `β` として使う。元の `β0` のままでは受理されないことがあり、受理されることは元の関係 `R_{ℓ,β0}` を満たすことを意味しない。
- commitment `t` の TV だけを測っており、transcript 全体の分布や §1.2 の masking/ZK wrapper の安全性は測っていない。
- 論文のパラメータ、MSIS 安全性、知識健全性、Fiat–Shamir 変換は検証していない。
