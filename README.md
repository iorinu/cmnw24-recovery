# CMNW24 反復対話トランスクリプトからの witness 復元実験

CMNW24（Cini–Malavolta–Nguyen–Wee, CRYPTO 2024。論文情報は[下の「論文の参照先」](#論文の参照先)）の格子ベース多項式コミットメントを Python で実装した。同じ witness・同じ評価点に対し、**検証者のチャレンジだけを独立に変えた対話セッション**を繰り返し観測する。そのうえで、**公開情報だけから witness を復元できるか**を調べた。

基本方式・Appendix A の2方式と、Appendix A を基盤にした Table5-inspired 研究バリアントを扱う。

| 方式 | 実装 | 詳細ドキュメント |
|---|---|---|
| §4 コミットメント＋§5.1 Fig. 6 の**基本方式**（Z_q 上、単一の r） | `cmnw24_recovery/`（標準ライブラリのみ） | [`docs/experiment-report.md`](docs/experiment-report.md) |
| **Appendix A** の環 R_q 上の方式（Eq.(18)、Fig. 7。Table 4 のパラメータ） | `cmnw24_ring/`（CPU は標準ライブラリのみ。optional で CuPy/CUDA） | [`docs/table4-experiment.md`](docs/table4-experiment.md) |
| **Table 5-inspired** sparse CUDA 研究バリアント（scalar Z_q 係数） | `cmnw24_ring/` の専用 runner | [`docs/table5-inspired-experiment.md`](docs/table5-inspired-experiment.md)、[`docs/specs/table5-inspired-l25.md`](docs/specs/table5-inspired-l25.md) |
| §4 基本コミットメントの **binding 小規模調査**（Def. 3 / Appendix D。正規 opening 探索とゼロコミットメント型 kernel 攻撃） | `cmnw24_recovery/binding.py`, `independent.py`, `binding_cli.py`, `kernel_attack.py`（標準ライブラリのみ。NumPy は任意） | [`docs/binding-investigation.md`](docs/binding-investigation.md) |

作業全体の到達点（復元・binding の成功と未達）は [`docs/work-status-2026-12-04.md`](docs/work-status-2026-12-04.md) に、binding 破りに向けた試行と現時点の結論は [`docs/binding-attack-summary.md`](docs/binding-attack-summary.md) にまとめた。MNO26（ASIACRYPT 2026）は §4.1 で同じ CMNW24 commitment を使うため、その toy binding 反例も [`docs/binding-kernel-attack.md`](docs/binding-kernel-attack.md) §10 に記録した。MNO26 の論文パラメータを破ったものではない。

Table5-inspired の CUDA runner は Table 4 経路とは別の実験用設定で、Table 5 の完全再現・安全性評価ではない。`table5-params` / `table5-plan` は CUDA import なしで実行できる。`table5-small` / `table5-pilot` / `table5-scale` は CUDA backend、資源予算、新しい `--out` 先を明示して実行する。実寸の記録では scalar `L=2^25`, `d=256`, weight 39 を用いたが、552件の生成・受理と550件 exact-K recovery までで、次の tampered-inclusive case は CuPy pool の5 GiB上限に達し中断、全体 gate 未完了である。最新コードは gate・CLI・provenance の修正であり、この先行 trial は再実行されていない。

> **最初に断っておくこと**
> - **論文の安全性主張を破ったことは示さない。** 小規模な基本方式の toy 設定では binding の反例を確認したが、論文パラメータ（Table 4 の環方式）や実用パラメータでは未達である。本実験には、論文が主張する安全性（binding、知識健全性など）が破れていることを示す証拠はない。これとは別の点として、CMNW24 は hiding をそもそも要求していない（§2.1 "we do not require hiding"、PDF p.4）。基本方式では最初のメッセージ y_0 が秘密の一部 s_0 そのものである。本実験は、反復した対話型証明が公開評価値のほかにどれだけ情報を与えるかを測ったものである。hiding・知識健全性・MSIS の安全性は評価していない。なお MNO26 は abstract で statistically hiding PCS を主張するが、chapter の §4.1 は決定的で、hiding variant の具体的な構成は full version にしかない。chapter §1.2 には ZK/masking のスケッチがあるが、そこから素直に作れる単一ベクトル型 commitment は mask ずらしで binding が破れ、ペア型は hiding でないことを toy で確認した（[`docs/mno26-attack-plan.md`](docs/mno26-attack-plan.md) §8.4）。
> - **Table 4 / Table 5 の厳密な再現ではない。** Table 4 は Appendix A の環上の方式の対話型パラメータである。Table 5 はそれを Z_q 上の多項式向けに変換し、Fiat–Shamir 損失を含めたものである。基本方式の実験は、どちらとも別のプロトコルを扱っている（[詳しくは下](#基本方式と-table-4--5-の違い)）。Appendix A の実験も、HNF 最適化・確率的ノルム上限・Fiat–Shamir は実装していない。
> - **研究用の試作で、実運用には使えない。** 乱数は再現用の `random.Random` / NumPy PCG64 で暗号用ではなく、定数時間実装でもない。
> - **大規模の結果は各設定 1 シード（seed 0）だけ**である。必要件数の分布は測っていない（複数シードを使ったのは基本方式の小規模実験などに限られる）。
> - **実験結果 JSON の seed から witness を再生成できる。** `run_scale` は instance と全 challenge を `random.Random(seed)` で作り、結果 JSON に seed を記録する。L9/L12 では公開 JSON とコードだけで復元まで再現した。これは実験ハーネスの漏洩で、MNO26 の statistically hiding 主張の破りではない（[`docs/mno26-attack-plan.md`](docs/mno26-attack-plan.md) §14）。

## 用語：ω（witness）と観測モデル

**witness の定義は方式によって異なる。**

- 基本方式（§4, §5.1）：ω = ((s_j)_{j=0..ℓ}, f)。s_ℓ = G^{-1}(f)、s_j = G^{-1}((I⊗A)·s_{j+1})、t = (I⊗A)·s_0 と作る。各成分は δ 進の桁なので 0 ≤ s < δ。
- Appendix A（Eq.(18)、PDF p.29）：witness は (s1, s2)。t = (I_{r0}⊗A1)s1、G s1 = (I_{r0r1}⊗A2)s2、評価値 u は G s2 から決まる。本実装ではこれに加えて f（G s2 にあたる係数列）も比較する。

**観測モデル**（両方式で共通）

- 公開行列・コミットメント t・評価点・評価値 u・witness をすべて固定する。各セッションは最初から実行し、検証者のチャレンジだけを毎回独立に引く。
- 復元関数 `recover` が受け取るのは、パラメータ・公開ステートメント・トランスクリプトだけである。トランスクリプトはまず検証にかけ、拒否されたものは使わない。正解との比較は、復元が終わってから実験側で行う。
- Fiat–Shamir 版では、入力（statement と証明者のメッセージ）を固定し、証明生成も決定的（証明者側に新しい乱数を使わない）なら、繰り返しても同じチャレンジになり新しい情報は出ない。実際にどうなるかはプロトコル・乱数の扱い・実装に依存する。本実験はこの状況を扱っていない。

**L の単位も方式によって異なる。**

| | L の意味 |
|---|---|
| 基本方式 | f ∈ Z_q^L の**有限体 Z_q の成分数**。L = r^{ℓ+1}κnτ。n=κ=τ=1 なら一変数多項式の係数の個数（次数 < L） |
| Table 4 | **環 R_q（d=32）の元の個数**。L = r0·r1·r2·n（Appendix A "Relation"、A.3 "r0 r1 r2 = L/n"） |
| Table 5 | 原文 A.4 は Z_q 上の "degree L polynomials"。L が係数の個数か次数そのものかは書かれていない |
| Table5-inspired variant | 実装上の scalar `L` は Z_q 係数数。対応する `L_ring` は R_q 元数で、Table 4 の `L` とは別 |

## 代表結果

数値はすべて Git 管理下の結果 JSON から取った。

| 実験 | 規模 | 観測 | 結果 | 結果 JSON |
|---|---|---:|---|---|
| 基本方式 L15-r32-a3（r=32, ℓ=2, α=3） | L=2^15 個の Z_q 成分 | 1,088 件 | **1,024 件目**で s_2 の設計行列がフルランクになり、f・s_0・s_1・s_2 が正解と一致した。1,023 件ではランク不足 | [`scale_L15-r32-a3.json`](results/scale_L15-r32-a3.json) |
| 基本方式 L9 / L12 / L15-r32-a4 | 2^9〜2^15 | 128〜1,088 件（各 seed 0） | r^ℓ 件目でフルランクになり、全一致した | [`L9`](results/scale_L9-r8-a3.json), [`L12`](results/scale_L12-r16-a3.json), [`L15-a4`](results/scale_L15-r32-a4.json) |
| Appendix A、Table 4 L=2^12 列の値（CPU） | 4,096 個の R_q 元 | 20 件 | 18 件（=r0·r1）で s1・s2・f が全一致し、自己検査 7 項目も成功。17 件では s2 がランク不足 | [`table4_scale_L12_seed0.json`](results/table4_scale_L12_seed0.json) |
| **Appendix A、Table 4 L=2^20 列の値（CUDA）** | **1,048,576 個の R_q 元** | **814 件** | **812 件**（=r0·r1）で s1・s2・f が全一致し、自己検査 7 項目も成功。811 件では s1 だけが決まった | [`table4_cuda_L20_seed0_full_v1.json`](results/table4_cuda_L20_seed0_full_v1.json) |
| **Table5-inspired scalar L=2^25（CUDA）** | **2^25 個の Z_q 係数** | **552 生成・受理** | **550 観測 exact-K ケースで f/s1/s2 全一致、9 checks 成功。改ざん込み次ケースは5 GiB pool上限で中断し、全体 gate 未完了** | [`table5_inspired_L25_seed0_full_v1.json`](results/table5_inspired_L25_seed0_full_v1.json)、[記録](docs/table5-inspired-experiment.md) |

- 基本方式の 1,088 件は「観測して検証した件数」、1,024 件は「s_2 の連立方程式がフルランクになった件数」である。Table 4 L=2^12 の 20 件と 18 件、L=2^20 の 814 件と 812 件も同じ関係にある。
- **ここに出てくる件数（r^ℓ、r0·r1）は、y だけを使う本実装の構造化解法にとっての計数下界**である。秘密の復元一般に必要な件数の下界ではない。v_i などほかの公開情報や、桁・ノルムの非線形条件も使えば、より少ない件数で決まる可能性は否定できない。実際、小規模の密モデルでは、より少ない件数で f が一意に決まった（Appendix A の小規模実験）。また、「r^ℓ 件あれば常に足りる」ことも示していない。
- L=2^20 の実行は、**バグ修正コミット `68df170` より前のコード（`8d91496` と同一）**で行った。修正が対象とする経路と、再実行していないことは [`docs/table4-experiment.md` §6](docs/table4-experiment.md#6-table-4-l220-の-cuda-全規模実験seed-0) に書いた。
- Table5-inspired L=2^25 は別の sparse CUDA 研究バリアントであり、Table 4 の L=2^20（R_q 元）や Table 5 の厳密再現ではない。550件の exact-K ケースは完了したが、改ざん込みケースを含む全runnerは完了していない（[`詳細`](docs/table5-inspired-experiment.md)）。
- Table 4 の L=2^16 列は、表の値（n=69）のままだと容量が 952 個足りず、実行を拒否する。n=71 の調整プリセット（論文の値ではない）は**見積もりだけで、実規模では実行していない**。

MNO26 chapter の Fischlin transform については、独立 challenge モデルに加え、Fig. 2 の `F_m`/`H` を SHA-256 で置き換えた toy の実 transform を実装した。`t=16` の valid proof から `s_0,s_1,s_2,f` を復元したが、対象は非 ZK base protocol で、full version の ZK/hiding variant ではない。結果は [`mno26_fischlin_transform_v2.json`](results/mno26_fischlin_transform_v2.json)、詳細は [`docs/mno26-attack-plan.md`](docs/mno26-attack-plan.md) §10。

chapter §1.2 の ZK/masking スケッチから自然に作れる commitment の監査も行った。単一ベクトル型 `t' = (I⊗A)(s_0+y)` は一様 mask で完全 hiding になるが、`y' = y + s_0(f_0) - s_0(f_1)` の二重 opening が成立する。ペア型 `(t,w)` はこの攻撃に耐えるが `t` が決定的なので hiding でない。toy の結果は [`mno26_hiding_variant_v1.json`](results/mno26_hiding_variant_v1.json)、詳細は [`docs/mno26-attack-plan.md`](docs/mno26-attack-plan.md) §8.4。full version の構成は未入手で、この tradeoff が full version に当てはまるかは不明。

また、§4 commitment の決定的な `G^{-1}` を全層 `G^{-1}_rand` に置き換える toy 候補も実装した。`toy31`（q=31, δ=4, ℓ=2）では exact TV が all-layer σ=4 で 8.14e-5、σ=6 で 3.15e-12 となる一方、決定的 commitment は TV=1、top-only は σ=4 で主対 1.32e-2（12 対の最大 4.88e-2）だった。t のみから `f_0`/`f_1` を識別する最適 Bayes 成功確率は all-layer σ=6 で 0.500000000002（ランダム推測 0.5）だが、base protocol transcript からは `β` を 3〜8 に広げると 32/32 受理・全 witness 復元で、元の `β0=1` では 0/32 受理だった。これは commitment の hiding と transcript の非 ZK が別問題であり、full version の randomized commitment ではない。結果は [`randomized_commitment_toy31_v2.json`](results/randomized_commitment_toy31_v2.json)、[`randomized_commitment_toy31_binding_v2.json`](results/randomized_commitment_toy31_binding_v2.json)、詳細は [`docs/randomized-commitment.md`](docs/randomized-commitment.md)。

§1.2 の mask chain 自体を explicit `z_j`・scalar bit challenge・単純 norm-bound abort の toy 候補としても監査した。`c=0` は TV=0 だが、`c=1` の全 transcript TV は σ=4,6,8 で 1.000, 0.975, 0.903、σ=8 の最上位 1 block の exact TV は 0.442 だった。`B=σ` の単純な abort は leak を減らさず、honest と simulator の受理率を非対称にした。これは [BTT22] や opening proof の実装ではなく toy 候補の監査である。結果は [`mno26_zk_mask_toy31_v1.json`](results/mno26_zk_mask_toy31_v1.json)、詳細は [`docs/mno26-zk-mask.md`](docs/mno26-zk-mask.md) と [`docs/mno26-attack-plan.md`](docs/mno26-attack-plan.md) §8.5。

同じ mask chain の非 toy sampled 監査も基本方式 `L9-r8-a3`（q≈2^60, L=512）と環方式 `mid-d32`（q≈2^60, d=32, L=24）で行った。exact TV は非 toy では列挙不能なので、gadget 剰余類の厳密列挙 sampler を使い、関係式・受理と生の z の層平均/max を比較した。全関係式は受理され、`c=1` では基本方式・環方式とも honest の層平均が simulator より約 0.5δ 正にずれ、`B=2σ` の単純 abort では honest の試行数が増えた（少数 sessions の観測）。これは exact TV でも [BTT22] の実装でもない。結果は [`mno26_zk_mask_non_toy_L9_v1.json`](results/mno26_zk_mask_non_toy_L9_v1.json)、[`mno26_zk_mask_non_toy_L9_norm2_v1.json`](results/mno26_zk_mask_non_toy_L9_norm2_v1.json)、[`mno26_zk_mask_non_toy_ring_mid_d32_v1.json`](results/mno26_zk_mask_non_toy_ring_mid_d32_v1.json)、[`mno26_zk_mask_non_toy_ring_mid_d32_norm2_v1.json`](results/mno26_zk_mask_non_toy_ring_mid_d32_norm2_v1.json)、詳細は [`docs/mno26-zk-mask.md`](docs/mno26-zk-mask.md)。

その後の toy 候補として、[BTT22] Lemma 6 と同じ形の受理確率、Fiat–Shamir-with-aborts、`z_j` を送らず `(w,W,u)` を送る compressed proof、decoding 診断を `cmnw24_recovery/mno26_zk_fs.py` に実装した。`tiny0`（300 sessions）は全 proof と simulator が受理され、1 block exact TV は `M=10` で 0.1120、`M=100` で 0.0012（受理率 0.0883 / 0.0100）、`tiny_alpha1` では compressed 19.61 bits 対 explicit 61 bits（比 3.11）。honest vs simulator の feature TV は 300 標本の permutation 帰無分布と同程度だった。ただし 1-bit scalar challenge の soundness は弱く、`M` は toy 調整値、inner proof は `z_0` の preimage 知識のみで CMNW24 の compressed opening proof ではなく、toy の randomized `t` から `f` は一意復号できなかった。結果は [`mno26_zk_fs_tiny0_v3.json`](results/mno26_zk_fs_tiny0_v3.json)、[`mno26_zk_fs_tiny_alpha1_v3.json`](results/mno26_zk_fs_tiny_alpha1_v3.json)、詳細は [`docs/mno26-zk-mask.md`](docs/mno26-zk-mask.md) と [`docs/mno26-attack-plan.md`](docs/mno26-attack-plan.md) §8.6。

### 基本方式と Table 4 / 5 の違い

| 観点 | 基本方式（§5.1 Fig. 6） | Table 4（Appendix A） | Table 5（A.4） |
|---|---|---|---|
| 代数 | Z_q | R_q = Z_q[X]/(X^d+1)、d=32 | 内部は R_q（d=256）。Z_q 上の評価を [AFLN23] で帰着する |
| 折り畳み | 同じ r で ℓ 回 | r0, r1, r2 を別々に設定。A1, A2 を分ける | Table 4 の方式を使う |
| κ の意味 | チャレンジ行列 {0,1}^{rκ×κ} の列数 | チャレンジ係数の上限 ‖c‖∞ ≤ κ | 三値係数で Hamming 重み 39 |
| 非対話化 | なし | 対話型として見積もる | Fiat–Shamir 損失（Q=2^64）を含む |

基本方式のプリセットで Table 4 から借りたのは、log q = 60 と α = 3 / 4 の値だけである。d・n・r0/r1/r2 は基本方式に当てはまらない。κ=8 は記号が同じだけで意味が違う。

## 基本的な利用方法

前提は macOS / Linux、[uv](https://docs.astral.sh/uv/)、Python 3.11 以上である。時間上限に SIGALRM を使うので Unix 専用。既定の CPU 経路は外部依存なしで動く。以下のコマンドはすべてリポジトリのルートで実行する。

```zsh
# テスト（実行件数や skip 数は、環境と現行コードに応じて確認する）
uv run --offline python -m unittest discover -s tests -t .

# 基本方式：次元の照合・費用見積もり・大規模復元（--out なしなら標準出力だけ）
uv run --offline python -m cmnw24_recovery.cli dims --preset tiny
uv run --offline python -m cmnw24_recovery.cli estimate --preset L15-r32-a3
uv run --offline python -m cmnw24_recovery.cli scale --preset L15-r32-a3 --budget 540

# Appendix A：パラメータ・サイズ式・見積もり
uv run --offline python -m cmnw24_ring.cli params --preset table4-12
uv run --offline python -m cmnw24_ring.cli estimate --preset table4-12
```

**結果の保存についての注意**

- `cmnw24_recovery.cli` の `--out` は、**既存ファイルでも確認せずに上書きする**。保存したいときは、`--out "$TMPDIR/scale_L15.json"` のようにリポジトリ外の新しいパスを指定する。`results/` の既存ファイル名は指定しない。
- `cmnw24_ring.cli` の `--out` は、リポジトリ内の新しいファイルにしか書かない（既存ファイルやリポジトリ外のパスは拒否する）。

方式ごとの詳しい再現コマンドは、各ドキュメントの「再現方法」にある。

## 論文の参照先

- Valerio Cini, Giulio Malavolta, Ngoc Khanh Nguyen, Hoeteck Wee. *Polynomial Commitments from Lattices: Post-Quantum Security, Fast Verification and Transparent Setup.* CRYPTO 2024. IACR ePrint 2024/281：<https://eprint.iacr.org/2024/281>（PDF：<https://eprint.iacr.org/2024/281.pdf>）
- 以前のドキュメントは `paper-reference.txt`（論文 PDF のテキスト抽出）の行番号で論文を参照していた。**このファイルは Git 管理外（`.gitignore` 対象）で、clone した初期状態のリポジトリには含まれない。** 現在のドキュメントでは、節・図表の番号と PDF の印刷ページで参照する。

ページ番号は、作業環境にある 2024-02-20 作成の 52 ページ PDF で確かめた（印刷ページ番号と PDF のページ番号は一致する）。ePrint の最新版と同じファイルかどうかは照合していない。

| 内容 | 場所 |
|---|---|
| "we do not require hiding" | §2.1、p.4 |
| §4 基本コミットメント / Theorem 3（Completeness, β ≥ δ） | p.14–15 |
| §5.1 と Fig. 6（基本対話型評価証明） | p.16–17 |
| Lemma 2（§5.2） | p.18 |
| Theorem 3（Univariate Polynomials, "degree < N"。§6 の同番号の定理） | p.24 |
| Appendix A / Eq.(18) / Fig. 7 | p.27 / p.29 / p.30 |
| A.2 と Lemma 5（ノルム上限） | p.32 |
| A.3 と Table 4 | p.38 |
| A.4 と Table 5 | p.39 |

## ファイル構成

```
cmnw24_recovery/   基本方式（field, kron, params, scheme, recovery, oracle, cost, experiments, cli）
cmnw24_ring/       Appendix A 方式（ring, params, scheme, recovery, oracle, experiments, cli）
                   ＋ optional CUDA（cuda_backend, packed, packed_kernels, cuda_experiments）
tests/             unittest
results/           結果 JSON、進捗 JSONL、provenance、RED 記録
docs/              実験レポート
pyproject.toml, uv.lock   既定依存なし。optional extra `gpu`（cupy-cuda12x, numpy）
```
