# MNO26 §1.2 mask chain の toy 候補監査

## 目的と範囲

公開 chapter §1.2 の Zero-Knowledge 段落は、CMNW24 commitment の opening 知識を
示すための mask/rejection-sampling の main idea だけを説明する。full version の
challenge 空間、[BTT22] generalized rejection sampling の詳細、CMNW24 compressed
opening proof との結合は未公開である。

最初の toy 候補モデルでは、公開 chapter の式(2)だけを根拠に次を実装・監査した:

- challenge はスカラー bit `c ∈ {0,1}`（chapter は challenge 空間を明記しない）。
- 応答 `z_j := y_j + c s_j` を明示的に送る（この最初の監査では opening proof による簡潔化は未実装）。
- rejection sampling は比較用に「全層の `max |z_j| ≤ B` なら受理」という
  単純な norm-bound abort だけを実装する。厳密な [BTT22] 方式ではない。
- 乱数は再現用の `random.Random`。暗号用ではない。

したがってこれは MNO26 の ZK/HVZK 証明の検証ではなく、公開 sketch から自然に
作れる toy 候補モデルの性質確認である。

> 追記: 前半の `mno26_zk_mask.py` は explicit `z_j`・単純 norm-bound abort の
> toy 監査の記録である。その後、[BTT22] Lemma 6 と同じ形の受理確率、FSwA、
> `z_j` を送らない toy proof を `cmnw24_recovery/mno26_zk_fs.py` に追加した。
> 結果は下の「BTT22 generalized rejection + FSwA toy 候補」節と
> `results/mno26_zk_fs_tiny0_v3.json` / `results/mno26_zk_fs_tiny_alpha1_v3.json`。
> ただし CMNW24 compressed opening proof そのものではなく、full version の
> 検証でもない。

## 実装

toy 監査:
- `cmnw24_recovery/mno26_zk_mask.py`
- テスト: `tests/test_mno26_zk_mask.py`
- 結果: `results/mno26_zk_mask_toy31_v1.json`

非 toy sampled 監査:
- `cmnw24_recovery/coset_gaussian.py`（gadget 剰余類の厳密列挙 sampler）
- `cmnw24_recovery/mno26_zk_mask_sampled.py`（基本方式）
- `cmnw24_ring/mno26_zk_mask_sampled.py`（環方式の対応候補）
- テスト: `tests/test_coset_gaussian.py`, `tests/test_mno26_zk_mask_sampled.py`,
  `tests/test_ring_mno26_zk_mask_sampled.py`
- 結果: `results/mno26_zk_mask_non_toy_L9_v1.json`,
  `results/mno26_zk_mask_non_toy_L9_norm2_v1.json`,
  `results/mno26_zk_mask_non_toy_ring_mid_d32_v1.json`,
  `results/mno26_zk_mask_non_toy_ring_mid_d32_norm2_v1.json`

toy の主な関数:

- `sample_mask_chain`: 一様 `h` から式(2)の `y_ℓ, …, y_0, w` をサンプル。
- `masked_openings`: `z_j = y_j + c s_j` を整数のまま計算。
- `verify_masked_opening`: `w + c t` に対する toy 検証式を確認。
- `simulate_masked_transcript`: witness を使わず、新しい mask chain `z` から
  `w = (I⊗A)z_0 - c t` を作る simulator。
- `mask_chain_log_density`: block layout `n=1` の条件付き離散 Gaussian 密度。
- `transcript_tv_audit`: honest と simulator の全 transcript 分布の TV を
  Monte Carlo 推定（train で threshold、test で TPR-FPR）。
- `exact_top_block_shift_tv`: 最上位層 1 ブロックの分布 TV を box 内で全列挙。

## 代数関係

式(2)より `G y_ℓ = h`、`G y_j = (I⊗A)y_{j+1}`、`w = (I⊗A)y_0`。
`z_j = y_j + c s_j` と `G s_ℓ = f` から

```
(I⊗A) z_0 = w + c t
G z_j     = (I⊗A) z_{j+1}   (0 ≤ j < ℓ)
G z_ℓ     = h + c f
```

が成り立つ。検証者は `w, c, z` だけから最初の 2 式を確認できるので、`h` は
送る必要がない。simulator は witness なしで mask chain `z` をサンプルし、
`w = (I⊗A)z_0 - c t` と置けば受理される transcript を作れる。

ただし `h` を公開した場合、`z_ℓ` が分かると `G z_ℓ - h = c f` となり、
`c=1` では `f` が直接復元される。base protocol を `z` に適用して `z_ℓ` が
漏れる構成と `h` の公開を組み合わせてはいけない。§1.2 の sketch は `h` を
送らないと読めるが、opening proof との正確な結合は full version 未確認である。

## 結果: q=31, δ=4, ℓ=2

`results/mno26_zk_mask_toy31_v1.json` の記録。パラメータは
`q=31, n=1, r=2, κ=1, τ=1, ℓ=2, δ=4, α=3, β=1`、`A` は `random_setup` seed 0、
message は `message_seed=0` の
`f = [27, 12, 24, 28, 13, 1, 8, 30]`。sessions ではなく samples は
train=500, test=1000, seed=0。

### 関係式と simulator

`c=0,1` の両方で honest transcript と simulator transcript が受理された
(`transcript_checks` の `honest_accepted` / `simulator_accepted` がすべて true)。

### 最上位層 1 ブロックの exact TV

top layer `s_2` の block 0 は `vec = [3, 2, 1]`。`B = ceil(3σ)` の box 内で
`y` の分布と `y+vec` の分布を全列挙した。box mass は両方とも約 1。

| σ | exact block TV | target box mass | shifted box mass |
|---:|---:|---:|---:|
| 4 | 0.75514 | 1.00000 | 1.00000 |
| 6 | 0.56506 | 1.00000 | 1.00000 |
| 8 | 0.44202 | 1.00000 | 1.00000 |

単一の最上位ブロックだけでも大きな分布差があり、全 transcript の leak は
これより小さいとは言えない。TV は σ を上げると下がるが、toy 領域では
まだ大きい。

### 全 transcript の Monte Carlo TV 推定

`max_norm=None` は rejection なし。`max_norm=σ` は単純な norm-bound abort。
TV は train/test 分割の分類器による Monte Carlo 推定であり、標準誤差付き。

| σ | c | max_norm | TV 推定 (SE) | honest 受理率 | simulator 受理率 |
|---:|---:|---:|---:|---:|---:|
| 4 | 0 | なし | 0.000 (0.000) | 1.000 | 1.000 |
| 4 | 1 | なし | 1.000 (0.000) | 1.000 | 1.000 |
| 4 | 1 | 4 | 1.000 (0.000) | 0.090 | 0.840 |
| 6 | 0 | なし | 0.000 (0.000) | 1.000 | 1.000 |
| 6 | 1 | なし | 0.975 (0.005) | 1.000 | 1.000 |
| 6 | 1 | 6 | 0.976 (0.005) | 0.320 | 0.771 |
| 8 | 0 | なし | 0.000 (0.000) | 1.000 | 1.000 |
| 8 | 1 | なし | 0.903 (0.010) | 1.000 | 1.000 |
| 8 | 1 | 8 | 0.898 (0.010) | 0.452 | 0.726 |

- `c=0` は無条件に simulator と同じ分布なので TV=0 になる（control）。
- `c=1` では witness の shift `s_j` が応答分布に残り、全 transcript で
  ほぼ完全に識別できる。
- 単純な norm-bound abort は leak を減らさず、むしろ honest と simulator の
  受理率が大きく異なる（例: σ=4 で 0.090 対 0.840）。
- これは [BTT22] generalized rejection sampling そのものの反例ではない。
  公開 chapter には厳密な受理確率・パラメータ・support がないため、正しい
  方式がこれらの toy の漏洩を消せるかは未確認である。

## 既存の randomized commitment 監査との関係

- `randomized_commitment.py` は §4 commitment の `G^{-1}` を `G^{-1}_rand` に
  置き換え、commitment `t` の hiding を toy で確認したもの。v2 では複数
  メッセージ対の exact TV と t のみからの最適識別確率も記録している
  （`results/randomized_commitment_toy31_v2.json`、詳細
  `docs/randomized-commitment.md`）。
- このモジュールは §1.2 の mask chain による opening transcript 側の候補モデルで、
  commitment `t` 自体は決定的なまま。commitment hiding と transcript hiding は
  別問題である。
- この最初の監査では `z_j` の明示送信をやめて CMNW24 opening proof に置き換える
  簡潔化は未実装。chapter の記述だけでは proof のメッセージ列・検証式・ZK の
  組合せが確定しない。後に下の節で `z_j` を送らない toy proof を追加したが、
  CMNW24 opening proof そのものではない。

## 実行方法

```bash
uv run --offline python -m cmnw24_recovery.mno26_zk_mask \
  --preset toy31 --sigmas 4,6,8 --c-values 0,1 --norm-factors 1.0 \
  --samples-train 500 --samples-test 1000 --seed 0 \
  --block-index 0 --exact-bound-factor 3.0 \
  --out results/mno26_zk_mask_toy31_v1.json
```

テスト:

```bash
uv run --offline python -m unittest tests.test_mno26_zk_mask -v
```

## 非 toy 基本方式と環方式への拡張（sampled 監査）

toy の exact density/TV は `q^α ≤ 500,000` かつ block layout `n=1` の
`BlockGaussianSampler` に依存するため、非 toy の `q≈2^60` ではそのまま計算できない。
そこで `CosetGaussianSampler` を追加し、gadget `g=(1,δ,…,δ^{α-1})` の核格子

```
L = { y ∈ Z^α : g·y ≡ 0 (mod q) }
```

の coset を Gram–Schmidt 基底で列挙して、半径
`max(3.5σ, ||nearest|| + 3.5σ)` 内の点から重み
`exp(-π||y||²/σ²)` で正確にサンプルする実装にした。これは列挙打ち切りの
厳密候補 sampler であり、非 toy の exact 密度・exact TV は計算しない。

基本方式の非 toy パイロットは `L9-r8-a3`
（`q≈2^60, n=1, r=8, κ=1, τ=1, ℓ=2, δ=2^20, α=3, L=512`）で、
`results/mno26_zk_mask_non_toy_L9_v1.json` に記録した。σ=δ、setup/message seed 0、
sessions=2、leak は c=0,1 の各層平均・最大絶対値を比較した。c=0,1 の honest と
simulator transcript はすべて関係式を満たして受理され、c=1 の honest 層平均は
`[438257.56, 522889.88, 550817.64]` に対し simulator は
`[-14016.23, 4912.10, -45.25]` だった。c=1 の honest max 絶対値平均も
`[1.49e6, 1.79e6, 2.03e6]` で simulator の `[1.03e6, 1.46e6, 1.41e6]` より
大きい。c=0 の両者は層平均・max とも同程度の揺らぎに収まった。

環方式はコミットメントの形が異なるため、同じ式を貼るのではなく
`y2 ← G^{-1}_rand(h)`, `y1 ← G^{-1}_rand((I⊗A2)y2)`, `w=(I⊗A1)y1`,
`z1=y1+c s1, z2=y2+c s2` の2層候補を実装した。`R_q=Z_q[X]/(X^d+1)` の
各係数に同じ scalar coset sampler を適用する。パイロットは `mid-d32`
（`q≈2^60, d=32, n=2, δ=2^20, κ=8, r0=3, r1=2, r2=2, L=capacity=24, α=3`）で、
結果は `results/mno26_zk_mask_non_toy_ring_mid_d32_v1.json`。c=0,1 の全
関係式・受理は true で、c=1 の honest 層平均は z1,z2 が
`[497391.43, 517306.07]`、simulator が `[-7294.82, 272.99]`、honest max
絶対値平均が `[2.03e6, 2.26e6]`、simulator が `[1.32e6, 1.63e6]` だった。
c=0 の両者は同程度だった。

単純な norm-bound abort 候補 `B=2σ` も別結果として保存した。
`results/mno26_zk_mask_non_toy_L9_norm2_v1.json` では c=1 の honest 試行数が
checks で 2（simulator 1）、leak の2セッションで `[6,1]`（simulator `[1,1]`）、
環方式の `..._ring_mid_d32_norm2_v1.json` では checks が 4（simulator 1）、
leak が `[2,4]`（simulator `[1,1]`）となり、観測範囲では honest の受理率が
低下した。標本数が少ないため確率推定ではなく、[BTT22] の実装でもない。

### 非 toy 実行コマンド

```bash
uv run --offline python -m cmnw24_recovery.mno26_zk_mask_sampled \
  --preset L9-r8-a3 --sigma-factors 1.0 --sessions 2 \
  --out results/mno26_zk_mask_non_toy_L9_v1.json

uv run --offline python -m cmnw24_recovery.mno26_zk_mask_sampled \
  --preset L9-r8-a3 --sigma-factors 1.0 --sessions 2 --max-norm-factor 2.0 \
  --out results/mno26_zk_mask_non_toy_L9_norm2_v1.json

uv run --offline python -m cmnw24_ring.mno26_zk_mask_sampled \
  --preset mid-d32 --sigma-factors 1.0 --sessions 2 \
  --out results/mno26_zk_mask_non_toy_ring_mid_d32_v1.json

uv run --offline python -m cmnw24_ring.mno26_zk_mask_sampled \
  --preset mid-d32 --sigma-factors 1.0 --sessions 2 --max-norm-factor 2.0 \
  --out results/mno26_zk_mask_non_toy_ring_mid_d32_norm2_v1.json
```

非 toy テスト:

```bash
uv run --offline python -m unittest \
  tests.test_coset_gaussian tests.test_mno26_zk_mask_sampled \
  tests.test_ring_mno26_zk_mask_sampled -v
```

### 非 toy の限界

- exact TV・exact 密度は計算していない。層平均・max 絶対値の差は leak の
  診断であり、TV 推定ではない。
- 非 toy パイロットは 1 つの preset・固定 seed・少数 sessions の観測であり、
  受理率や統計的距離の推定ではない。CPU のみで GPU テストは実行していない。
- 環方式の2層 mask chain は MNO26 §1.2 の直接の同型ではなく、環方式の
  commitment 形に合わせた候補モデルである。capacity/padding は `mid-d32` で
  一致するが、Table 4 全列・full version のパラメータではない。
- 上の非 toy 監査は challenge は scalar bit、`z` は明示送信、rejection は単純な
  max-norm abort 候補のままで、[BTT22] generalized rejection sampling・CMNW24
  opening proof の簡潔化・HVZK 証明・full version は未実装/未確認である。
  [BTT22] 形の受理確率・FSwA・toy proof は下の節に追加したが、依然として
  full version の検証ではない。

## BTT22 generalized rejection + FSwA toy 候補（mno26_zk_fs.py）

実装: `cmnw24_recovery/mno26_zk_fs.py`
テスト: `tests/test_mno26_zk_fs.py`
結果: `results/mno26_zk_fs_tiny0_v3.json`, `results/mno26_zk_fs_tiny_alpha1_v3.json`

追加した toy 候補:

- `btt22_M_from_alpha`: 論文 Lemma 6 の `M = exp(π/α² + πt/α)` を計算する helper。
- `btt22_accept_probability_from_y` / `_layers`: RejSamp と同じ形の受理確率
  `min(1, ρ_σ(z)/(M·ρ_σ(y)))`、`z = y + shift`。`shift=0` では `1/M` になる。
- `sample_masked_chain_btt22`: 式(2)の mask chain に上の受理確率を適用する。
  `mode="bottom"` は `z_0` のみ、`mode="all"` は全層。`M` は論文パラメータでは
  なく toy の調整値。
- `fs_abort_prove_linear` / `fs_abort_verify_linear`: `(I⊗A)z = t'` の短い
  preimage の知識を Fiat–Shamir-with-aborts の Sigma protocol で示す toy。
  proof は `(W, u)`、verifier は `c' = H(t', W)` を再計算して
  `(I⊗A)u = W + c' t'` を確認する。
- `compressed_prove` / `compressed_verify` / `compressed_simulate`:
  proof は `(w, W, u)`。verifier は `c = H(stmt, w)`、`t' = w + c t`、
  `c' = H(t', W)` を再計算し、`(I⊗A)u = W + c' t'` を確認する。`z_j` は
  公開 proof に含めない（監査用に `z_layers_audit_only` を proof dict に残すが、
  verifier は読まない）。`ProgrammableOracle` で witness なし simulator を実行。
- `compressed_proof_bits` / `explicit_proof_bits`: `w, W, u` と `w + z_j` の
  素朴なビット数。`exact_block_acceptance_tv` は 1 block の shifted coset
  Gaussian に対する exact TV（lift truncation 付き、`sampler.totals` で coset
  正規化）。`decoding_audit` / `decoding_f_audit` は `t` から短い `s_0` / `f`
  を toy 列挙で復号する診断。

### 結果: tiny0（q=7, ℓ=0, α=1, L=2）

`results/mno26_zk_fs_tiny0_v3.json`。`seed=0, a_seed=0, message_seed=0`、
sessions=300、`σ_outer=10, σ_inner=100, M_outer=10, M_inner=2`、
decoding norm bound=15。

- 300 session の全 proof が `compressed_verify` で受理、simulator も全件受理。
- compressed proof bits 平均 19.55、explicit z bits 11。ℓ=0 では `w,W,u` の
  overhead の方が大きい（簡潔化は層数が増えたときの傾向）。
- 1 block exact TV（`u=1, shift=[6], σ=10`、shift 後 coset が target）:

| M | 受理率 | TV (accepted vs target) |
|---:|---:|---:|
| 1 | 0.3800 | 0.2466 |
| 2 | 0.3045 | 0.1398 |
| 10 | 0.0883 | 0.1120 |
| 25 | 0.0374 | 0.0587 |
| 100 | 0.0100 | 0.0012 |

- decoding 診断: 決定的 `f` 全列挙は `t` に対して 7 個の `f` 候補
  （toy の rank 不足による非一意。`true_f_found=true`, `unique=false`）。
  randomized `t` の `f` posterior も 7 候補、top probability 0.1436、
  true f probability 0.1427。短い `s_0` 候補は 138 個、top 0.0678、
  true witness probability 0.041。toy では `t` から一意復号できないが、
  これは full version の解読不能性の証明ではない。
- honest vs simulator feature TV（300 標本、整数座標は経験 TV、mean 方向は
  histogram TV、pool permutation 50 回の帰無分布付き）: f0 は observed 0.417、
  null mean 0.419、p=0.588（excess -0.002）。f1 は 0.417、null 0.429、p=0.706。
  有限標本の帰無分布と同程度であり、TV の小ささを証明するものではない。
  `f0 vs f1` は statement が違うので参考値（observed 0.427、null 0.426、p=0.471）。

### 結果: tiny_alpha1（q=7, ℓ=2, α=1, L=8）

`results/mno26_zk_fs_tiny_alpha1_v3.json`。同じ seed/パラメータで sessions=300。

- 全 proof と simulator が受理。
- compressed proof bits 平均 19.61、explicit z bits 61、比 3.11。
  ただし compressed は `z_0` の preimage 知識を FSwA で示す toy であり、
  CMNW24 の compressed opening proof ではない。
- exact block TV は layer 0 と layer 2 の 1 block で上の tiny0 と同じ値
  （`shift=[6]` の block、σ=10、M は toy 調整値）。全層 joint の exact TV ではない。
- 決定的 `f` 全列挙は `q^L = 5,764,801 > 2,000,000` のため未実行（error 記録）。
  短い `s_0` 候補は 137 個、top 0.0700、true witness probability 0.0199
  （randomized witness では 0.0103、true_witness_found=true）。
  `f_posterior` は ℓ=0 のみ対応のため skip。
- honest vs simulator feature TV: f0 observed 0.420、null 0.421、p=0.549；
  f1 observed 0.440、null 0.420、p=0.176。やはり有限標本の帰無分布程度。

### 注意と限界（mno26_zk_fs.py）

- challenge は scalar bit（既定 `challenge_bits=1`）。Fiat–Shamir の
  soundness は 1 bit しかなく、1 回の証明は約 1/2 の確率で証人なし偽造が
  試せる（`challenge_bits>1` の scalar challenge は論文の ring challenge
  空間の代替ではない）。κ 回の並列反復は未実装。
- `M_outer=10, M_inner=2` は toy の調整値であり、論文 Lemma 6 のパラメータ
  導出ではない。`btt22_M_from_alpha` は式の helper にすぎない。
- exact block TV は 1 block の shifted-coset target に対する lift truncation
  付き数値で、BTT22 Lemma 6 の全仮定・全層 joint TV・smoothing 条件の検証では
  ない。`sampler.totals` を含む coset 正規化 ratio を使っている。
- inner proof は `(I⊗A)z_0 = t'` の短い preimage の知識のみを示す toy で、
  全層の chain 関係・CMNW24 compressed opening proof・Fiat–Shamir 圧縮・
  HNF・抽出器・MSIS 安全性は実装/検証していない。
- `z_layers_audit_only` は監査用に proof dict に残している。公開 proof から
  除く処理と proof の canonical encoding は未実装。
- feature TV は Monte Carlo であり、有限標本の帰無分布と同程度でも証明では
  ない。worst-case の TV や統計的距離の上界ではない。
- decoding 監査は toy の全列挙（上限 2,000,000 状態）に依存し、full version
  のパラメータや攻撃の評価ではない。乱数は `random.Random` で暗号用ではない。
- 以上は [BTT22] の generalized rejection sampling と FSwA の toy 実装確認で
  あり、MNO26 full version の ZK/HVZK 証明・opening proof の再現ではない。

## 注意と限界

- 公開 chapter §1.2 の main idea から作った toy 候補モデルであり、full version の
  ZK/HVZK protocol ではない。
- challenge をスカラー bit `c∈{0,1}` と仮定している。chapter は challenge 空間を
  明記していない。
- norm-bound abort は比較用の単純な候補であり、[BTT22] の generalized rejection
  sampling ではない。
- exact TV は最上位層 1 ブロックの box 条件付き。box mass は約 1 だが、
  全 transcript・全層の exact TV ではない。
- 全 transcript TV は密度の対数比を使った Monte Carlo 推定で、±12σ 程度の
  sampler lift 打ち切りに依存する。
- 論文パラメータ、安全性証明、MSIS 困難性、HVZK の証明を検証したものではない。
