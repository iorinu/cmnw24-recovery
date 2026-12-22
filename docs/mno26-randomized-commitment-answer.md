# MNO26 commitment を `G^{-1}_rand` に置き換える案への回答

## 質問

MNO26 §4 の決定的な commitment `G^{-1}(f)` を、§1.2 で使われている
条件付き離散 Gaussian `G^{-1}_rand` に置き換えて commitment 自体を
ランダム化した場合、

1. statistically hiding になるか、
2. hiding された内容を `t` や transcript から解読できるか、
3. §1.2 の Zero-Knowledge 化（一様マスク `h`、[BTT22] の一般化 rejection
   sampling、CMNW24 opening proof）とどう関係するか

を toy 実装で確認した。本ドキュメントはその回答である。

## 結論（要約）

- **実装した置換**: 全層を `s_l <- G^{-1}_rand(f)`、
  `s_{j-1} <- G^{-1}_rand((I \otimes A) s_j)`、`t := (I_{\kappa\tau}\otimes A)s_0`
  に置き換えた。この全層版（`mode="all"`）は、toy `q=31, n=1, r=2, κ=1, τ=1,
  ℓ=2, δ=4` で 2 メッセージ間の exact TV が σ=4 で `8.14e-5`、σ=5 で
  `2.59e-8`、σ=6 で `3.15e-12` まで下がり、**toy の範囲では statistically
  hiding として振る舞う**。
- **t のみからの解読**: 等確率の `f_0, f_1` を t だけから識別する最適 Bayes
  成功確率は `(1+TV)/2`。all-layer σ=6 では `0.500000000002`（ランダム推測 0.5）
  で、12 メッセージ対の最大でも `0.500000000005`。一方、決定的 commitment は
  TV=1・成功確率 1.0 である。σ=4 でも主対 `0.500041`、最大対 `0.500059` で、
  t のみからは実質的に解読できない。
- **全層が必要**: 最上位層だけをランダム化する `top_only` では下位層の決定的な
  折り畳みが残るため、σ=4 で主対 TV `1.32e-2`、12 対の最大 TV `4.88e-2`
  （最適識別成功確率 `0.5244`）と漏れが残る。
- **transcript は別問題**: `G^{-1}_rand` witness は元のノルム上限 `β0=1` を
  超えるため、元の β のままでは 0/32 受理。 witness の経験的最大ノルムまで
  β を広げると 32/32 受理され、base protocol transcript から `f` と全層 `s` を
  復元できた（32/32）。**commitment の hiding と、対話型評価証明の transcript
  が witness を漏らすことは両立する**。
- **限界**: これは full version の randomized commitment の再現ではなく、
  1 つの toy パラメータ・n=1・12 メッセージ対の exact 数値観測である。解析的な
  統計的距離の上界・論文パラメータ・[ BTT22 ] の generalized rejection sampling
  や CMNW24 opening proof との結合は未検証である。また β を広げることによる
  binding/MSIS への影響は未評価である。

## 1. 置換した commitment の定義

基本方式（`cmnw24_recovery/scheme.py`）の決定的 commitment は次である。

```text
s_ℓ = G^{-1}(f)
s_{j-1} = G^{-1}((I ⊗ A) s_j)    (j = ℓ, ..., 1)
t = (I_{κτ} ⊗ A) s_0
```

`G^{-1}` は gadget 行列の右逆元（決定的な桁分解）であり、乱数を含まない。
このため同じ `f` には常に同じ `t` が付き、異なる `f_0, f_1` で t が異なれば
TV=1 となる。

今回の候補（`cmnw24_recovery/randomized_commitment.py`）は、各 `G^{-1}` を
条件付き離散 Gaussian

```text
G^{-1}_rand(u) : G y = u (mod q) を条件とする y の分布
                 ρ_σ(x) = exp(-π (x/σ)^2)
```

に置き換える。

```text
s_ℓ     <- G^{-1}_rand(f)
s_{j-1} <- G^{-1}_rand((I ⊗ A) s_j)    (j = ℓ, ..., 1)
t       := (I_{κτ} ⊗ A) s_0
```

- `mode="all"`: 全層を `G^{-1}_rand` でサンプルする。
- `mode="top_only"`: `s_ℓ` だけを `G^{-1}_rand` にし、下位層は決定的な
  `G^{-1}` のままにする比較用モデル。
- toy では `τ=1` なので `t = (I_κ ⊗ A) s_0` と同義である。

これは §1.2 の mask chain とは異なる。§1.2 では一様マスク `h` を先に取り、
`y_ℓ <- G^{-1}_rand(h)` から `w := (I_κ ⊗ A) y_0` を作る。今回の置換では
`h` を追加せず、commitment の各層の `s_j` 自体を `G^{-1}_rand` にする。
どちらも「`G^{-1}` を `G^{-1}_rand` に置き換える」アイデアに基づくが、
同じ構成ではない。

### 1.1 関係とノルム上限

置換後も各層の関係 `G s_j ≡ (I ⊗ A) s_{j+1}` と `G s_ℓ ≡ f`、および
`t ≡ (I_{κτ} ⊗ A) s_0` は満たされる。ただし `G^{-1}_rand` の witness は
決定的な桁分解よりノルムが大きくなり得る。

toy の復元監査でサンプルした witness の層別最大ノルムは 2〜8 で、元の
`β0=1` では 0/32 しか受理されなかった。サンプルした最大ノルムを経験的な
上限として `β_used`（3〜8）に広げると 32/32 受理された。

したがって `G^{-1}_rand` への置換は、関係式を保つだけでは元の PCS に
そのまま収まらず、**ノルム上限 β を変更する（または Gaussian witness を
許容する関係へ変更する）必要がある**。β を広げたときの binding/MSIS 安全性は
別途評価が必要である。

## 2. statistically hiding の確認方法

`t` の分布 `D_f` を、固定した `A` とメッセージ `f` に対して厳密に計算し、
2 メッセージ `f_0, f_1` の全変動距離

```text
TV(D_{f_0}, D_{f_1}) = 1/2 · Σ_t |Pr[t | f_0] - Pr[t | f_1]|
```

を求めた。toy では `n=1, κ=1, τ=1` なので `t` は 1 座標であり、各層の
条件付き離散 Gaussian の遷移カーネルを `mod q` 上で厳密列挙できる。
`q^α > 500,000` と `q^(κnτ) > 1,000,000` は toy 列挙の上限として拒否する。

等確率の 2 メッセージ仮説では、t だけを見る最適 Bayes 識別器の成功確率は

```text
Pr[success] = (1 + TV) / 2
```

である。したがって TV が 0 に近いほど、t から `f` を解読できないことを
意味する。このほか `f_0=0` と 12 個の `f_1`（`unit_0..unit_7` と乱数 4 個）に
ついて、主対 `f_1=e_0` の TV と 12 対の最大 TV を計測した。

パラメータは `q=31, n=1, r=2, κ=1, τ=1, ℓ=2, δ=4, β=1`、`A` は
`random_setup` seed 0、sessions 32。結果は
`results/randomized_commitment_toy31_v2.json` に保存した（v1 は
`results/randomized_commitment_toy31_v1.json`）。

## 3. 結果: t の hiding と解読可能性

### 3.1 決定的 baseline と all-layer / top_only の比較

| σ | mode | 主対 `e_0` の exact TV | 12 対の最大 TV | 主対の最適識別成功確率 | 12 対の最大識別成功確率 |
|---:|---|---:|---:|---:|---:|
| 2 | all | 7.092e-01 | 7.504e-01 | 0.8546 | 0.8752 |
| 2 | top_only | 8.865e-01 | 9.004e-01 | 0.9433 | 0.9502 |
| 4 | all | 8.137e-05 | 1.180e-04 | 0.500041 | 0.500059 |
| 4 | top_only | 1.321e-02 | 4.881e-02 | 0.5066 | 0.5244 |
| 5 | all | 2.585e-08 | 6.017e-08 | 0.500000013 | 0.500000030 |
| 5 | top_only | 2.080e-03 | 9.679e-03 | 0.5010 | 0.5048 |
| 6 | all | 3.153e-12 | 1.040e-11 | 0.500000000002 | 0.500000000005 |
| 6 | top_only | 5.206e-04 | 3.318e-03 | 0.50026 | 0.50166 |
| 8 | all | 0（浮動小数点表示） | 1.08e-16 | 0.5 | 0.5 |
| 8 | top_only | 3.412e-05 | 3.082e-04 | 0.500017 | 0.500154 |

決定的 commitment の baseline は `t_0=[0]`、`t_1=[8]`、TV=1、最適識別成功
確率=1.0（adv 0.5）である。

- all-layer は σ=4（δ と同じ）で TV が約 `8e-5`、σ=6（1.5δ）で約 `3e-12`
  まで下がった。12 対の最大でも σ=4 で `1.18e-4`、σ=6 で `1.04e-11` に
  収まっている。
- top_only は同じ σ でも all-layer より 2〜4 桁程度大きい TV が残る。
  最上位層だけランダム化しても、下位層の決定的な桁分解が `t` に影響するため、
  **commitment を統計的に隠すには全層の `G^{-1}_rand` が必要**という toy の
  結果である。
- σ=2 では all-layer でも TV が 0.709 と大きく、最適識別成功確率は 0.855 に
  なる。σ の選び方が不十分なら hiding は成立しない。
- σ=8 の all-layer 主対 TV の `0` は数値的な桁落ち・裾打ち切りを含む表示で
  あり、解析的な完全 hiding を意味しない。σ=4〜6 の TV も非ゼロである。

### 3.2 「hiding property が解読できるか」への答え

**t だけを見る場合**: all-layer かつ σ≥4 の toy では、t から `f_0/f_1` を
当てる最適成功確率はほぼ 0.5 で、実質的に解読できない。σ=2 や top_only では
TV が大きく、解読可能な方向に傾く。決定的 commitment は t を見るだけで
メッセージを完全に識別できる（TV=1）。

**base protocol の transcript を見る場合**: commitment の t が hiding でも、
基本方式の対話プロトコルは最初のメッセージ `y_0=s_0` や折り畳み層を送る。
witness を許容するよう β を広げると 32 セッションすべてで受理され、
`recover` は `status="recovered"`、`f_equal=true`、全層 `s_equal=true` を
返した。元の `β0=1` では 0/32 受理である。したがって解読対象が
「t のみ」か「対話 transcript」かで答えが異なる。

この区別は、commitment の hiding を導入するだけでは transcript 全体の
Zero-Knowledge にはならないことを示す。§1.2 の [BTT22] 一般化 rejection
sampling や Fiat–Shamir with aborts は transcript 側の漏洩を抑えるための
別の仕組みであり、今回の置換 experiment には含まれていない。

## 4. binding・shift 攻撃の確認

`results/randomized_commitment_toy31_binding_v2.json`
（`sigmas=4,6`, `modes=all,top_only`, `sessions=8`, `--no-recovery`）で、
置換候補の binding と従来型 shift 攻撃を調べた。

- **shift 攻撃**: 単一ベクトル mask 型 `t' = (I⊗A)(s_0+y)` では
  `y' = y + s_0(f_0) - s_0(f_1)` により二重 opening が作れる。今回の
  all-layer 置換では、最下層を `f_0` の randomized witness、上位層を `f_1` の
  決定的 chain に差し替えた混合 witness を検査し、`mixed_witness_accepted=false`、
  `bottom_relation_matches_f1=false`、`shift_attack_blocked=true` を σ=4,6 の
  all/top_only 全行で確認した。各層の関係 `G s_j = (I⊗A)s_{j+1}` も検証される
  ため、単純な単一ベクトル型 shift は成立しない。
- **binding 継承**: randomized opening の受理条件は、拡大した β の下での
  基本 relation `open_check` と同じである。toy の base canonical collision
  `t=[8]`, `f_0=[1,0,...]`, `f_1=[4,0,...]`, `β_used=3` は base/randomized の
  両方で受理された（`inherits_base_collision=true`）。これは `G^{-1}_rand` が
  新たに作った衝突ではなく、toy の基本 relation が持つ衝突の継承である。
- 実パラメータでの衝突困難性は MSIS に依存する。今回の toy 結果は実パラメータの
  binding や MSIS 安全性を評価したものではない。

## 5. §1.2 と [BTT22] との関係

章の §1.2 は、次のような Zero-Knowledge/masking のスケッチを示す。

1. 一様ランダムマスク `h <- Z_q^L` を取る。
2. `G^{-1}_rand` で `y_l <- G^{-1}_rand(h)`、`y_{j-1} <- G^{-1}_rand((I⊗A)y_j)`
   と折り畳み、`w := (I_κ⊗A)y_0` を作る。
3. `w` を送り、短いチャレンジ `c` に対して `z_j := y_j + c·s_j` を返す。
4. [BTT22] の一般化 rejection sampling を適用し、Fiat–Shamir with aborts とする。
5. `z_j` は送らず、CMNW24 の opening proof で `w+c·t` を満たす値を知っている
   ことを示して succinctness を保つ。

§4 の commitment は決定的な `G^{-1}` のままであり、章は「protocol は CMNW から
変更していない」と述べている。一方で今回の質問は、その commitment 自体を
`G^{-1}_rand` に置き換えた場合を確認するものだった。今回の実装が確認したのは
**commitment 置換部分の分布と解読可能性だけ**であり、次の部分は未実装・未検証:

- 一様マスク `h` を含む §1.2 の mask chain と `w` の Zero-Knowledge
- [BTT22] の generalized rejection sampling の受理確率・abort 処理
- CMNW24 opening proof による `w+c·t` の知識証明と succinctness
- full version の randomized commitment の具体的構成・パラメータ・証明

したがって本ドキュメントの結論は、**full version の statistically hiding PCS
を再現・証明したものではなく、公開 chapter の §4 commitment を
`G^{-1}_rand` に置き換える自然な toy 候補が、toy パラメータで hiding として
振る舞い、t のみからは解読しにくい一方、β を広げた base transcript からは
witness を復元できることを確認したもの**である。

## 6. 限界と未確認事項

- exact TV は `n=1` かつ列挙可能な toy に限る。整数リフトの Gaussian 裾は
  `±12σ` 程度で打ち切っており、解析的な統計的距離の証明ではない。
- 結果は 1 つの toy パラメータ（`q=31, δ=4, ℓ=2`）と 12 個のメッセージ対に
  限る。すべてのメッセージ・パラメータを網羅したものではない。
- 最適識別成功確率は等確率 2 メッセージ仮説の Bayes 理論値であり、計算量的な
  解読器の実装・評価ではない。
- `G^{-1}_rand` witness は元の `β0=1` に入らない。β を広げた場合の
  completeness・binding・MSIS 安全性・パラメータ選択は未評価である。
- 乱数は再現用の `random.Random` であり、暗号学的乱数ではない。
- MNO26 full version、[BTT22] rejection sampling、CMNW24 compressed opening
  proof、Fiat–Shamir 変換、統計的距離の解析的証明は未検証である。

## 7. 再現方法と成果物

```bash
uv run --offline python -m unittest tests.test_randomized_commitment -v

uv run --offline python -m cmnw24_recovery.randomized_commitment \
  --preset toy31 --sigmas 2,4,5,6,8 --modes all,top_only --sessions 32 \
  --out results/randomized_commitment_toy31_v2.json

uv run --offline python -m cmnw24_recovery.randomized_commitment \
  --preset toy31 --sigmas 4,6 --modes all,top_only --sessions 8 --no-recovery \
  --out results/randomized_commitment_toy31_binding_v2.json
```

`--out` は既存ファイルを上書きしないため、再実行時は新しい出力名を指定する。

主な成果物:

- 実装: `cmnw24_recovery/randomized_commitment.py`
- テスト: `tests/test_randomized_commitment.py`
- 詳細監査: `docs/randomized-commitment.md`
- 結果: `results/randomized_commitment_toy31_v2.json`、
  `results/randomized_commitment_toy31_binding_v2.json`、
  `results/randomized_commitment_toy31_v1.json`、
  `results/randomized_commitment_binding_toy31_v1.json`

## 参照

- [BTT22] Cecilia Boschini, Akira Takahashi, Mehdi Tibouchi.
  "MuSig-L: Lattice-Based Multi-Signature with Single-Round Online Phase."
  In Yevgeniy Dodis and Thomas Shrimpton (eds.), *CRYPTO 2022, Part II*,
  LNCS 13508, pp. 276–305, Springer, Cham, 2022.
  （§1.2 の generalized rejection sampling の出典。本回答の commitment 置換実験
  では rejection sampling 自体は実装・評価していない。）
- [MP12] Daniele Micciancio, Chris Peikert. "Trapdoors for Lattices: Simpler,
  Tighter, Faster, Smaller." In *EUROCRYPT 2012*, LNCS 7237, pp. 700–718,
  Springer, 2012.（`G^{-1}_rand` の離散 Gaussian の出典。）
- MNO26: Varun Maram, Ngoc Khanh Nguyen, George O'Rourke.
  "Succinct Lattice-Based Polynomial Commitments with Straight-Line Extractability."
  *ASIACRYPT 2026*, LNCS 17324, pp. 414–444,
  DOI `10.1007/978-3-032-45159-0_14`。
