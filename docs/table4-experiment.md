# CMNW24 Appendix A（Table 4）方式：反復対話からの witness 復元実験

Appendix A の環 R_q = Z_q[X]/(X^d+1) 上の方式（Eq.(18) の関係、Fig. 7 の対話型証明）を `cmnw24_ring/` に実装した。同じ witness に対して独立なチャレンジで対話を繰り返し、公開情報だけから witness を復元できるかを調べた。§5.1 基本方式の実験（[`experiment-report.md`](experiment-report.md)）とは別のプロトコルを扱っている。概要と論文の参照先は [`../README.md`](../README.md) にある。

論文の場所は節・図表番号と ePrint 2024/281 の PDF ページで示す。以前の版が参照していた `paper-reference.txt` は Git 管理外で、clone した初期状態のリポジトリには含まれない。

## 0. 結論

| 設定 | 実行 | 結果 | 結果 JSON |
|---|---|---|---|
| Table 4 **L=2^12** 列の値（CPU、seed 0） | 20 セッション | 18 件（= r0·r1）で s1・s2・f が正解と全一致し、自己検査 7 項目も成功。17 件では s2 がランク不足（s1 は一致） | [`table4_scale_L12_seed0.json`](../results/table4_scale_L12_seed0.json) |
| Table 4 **L=2^20** 列の値（CUDA、seed 0） | 814 セッション | **812 件**（= r0·r1）で s1・s2・f が全一致し、自己検査 7 項目も成功。811 件では s1 だけが決まった | [`table4_cuda_L20_seed0_full_v1.json`](../results/table4_cuda_L20_seed0_full_v1.json) |
| Table 4 **L=2^16** 列の値 | 実行を拒否 | 容量 64,584 が L=65,536 に **952 個足りない** | — |
| L=2^16 の調整版 `table4-16-adjusted-n71`（論文の値ではない） | **見積もりのみ** | 容量 66,456、ゼロ詰め 920 個。約 3.6 時間・約 3.2 GiB と見積もった。**実規模では実行していない** | [`estimate_…n71.json`](../results/estimate_table4-16-adjusted-n71.json) |

- **これは Table 4 の厳密な再現ではない。** q・δ・β は表にないので自分で選んだ。パディングを入れた。HNF 最適化・確率的ノルム上限・Fiat–Shamir は実装していない（§2.3）。
- **安全性については何も主張しない。** 本実験は論文の安全性主張を破ったことを示さない（そのような証拠はない）。これとは別に、論文は hiding を要求していない（§2.1、p.4）。本実験は、同じ秘密に対して独立チャレンジの対話を繰り返すと何が漏れるかを測ったものである。hiding・知識健全性・MSIS の困難性は検証していない。
- **件数の意味**：構造化解法では、s1 を y1 だけの設計行列で全成分復元するには r0 件以上、s2 を y2 だけの設計行列で全成分復元するには r0·r1 件以上が必要である（フルランクが必要で、それより少ないと計数上かならずランク不足になる）。これは**この解法で s1・s2 の全成分を決めるための必要条件**であり、漏洩の下界ではない。f は s2 から計算するが、f のほうが s2 より少ない件数で一意に決まる可能性はあり、f について同じ件数が必要だとは主張しない。小規模では、すべての公開線形関係を使う密モデルが、r0·r1 より少ない件数で f を一意に決めた（§4.1）。今回、tiny では実際に連立方程式を解いて s1・s2・f の一致まで確認した。逆に「r0·r1 件あれば常に決まる」ことも示していない。
- **単一 seed**：L=2^12 と L=2^20 はそれぞれ seed 0 の 1 回だけである。CPU 版と CUDA 版は疑似乱数系列が異なる。

---

## 1. 論文で確認した内容（Appendix A、PDF p.27–39）

### 1.1 方式

- **環**：R_q = Z_q[X]/(X^d+1)。d は 2 のべき、q ≡ 5 (mod 8) の素数。チャレンジ空間は C = {c : ‖c‖∞ ≤ κ}（κ < √(q/8)）。
- **関係 Eq.(18)**（p.29）：L = r0 r1 r2 n。witness は **(s1, s2)** で、max‖s_i‖ ≤ β のもとで次が成り立つ。
  - t = (I_{r0}⊗A1)s1
  - G_{r0r1n} s1 = (I_{r0r1}⊗A2) s2
  - x0^T (I⊗x1^T)(I⊗x2^T) G s2 = u
  - ここで G_n = I_n ⊗ g^T、g = (1, δ, …, δ^{α-1})。

  基本方式の ω = ((s_j)_{j=0..ℓ}, f) とは witness の形が違う。本実装では s1・s2 に加えて、係数列 f も正解と比べる。
- **Fig. 7**（p.30）：次の順にメッセージをやり取りし、検証者は 8 種類の検査を行う。l = ⌈λ/log q⌉。
  - v0 → c1 ∈ C^{r0} → (y1, v1) → P ← χ^{λ×r2nαd} → p⃗ → B ← Z_q^{l×λ} → γ → c2 ∈ C^{r1} → y2
- **Lemma 5**（p.32）：β1 ≥ β r0 κ d、βp ≥ β1 r2 nαd、β2 ≥ β1 r1 κ d。

### 1.2 Table 4（p.38、λ = 128）

| L | log q | d | n | α | κ | l | r0 | r1 | r2 | commitment | proof |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 2^12 | 60 | 32 | 76 | 3 | 8 | 3 | 6 | 3 | 3 | 106KB | 185KB |
| 2^16 | 60 | 32 | 69 | 4 | 8 | 3 | 13 | 9 | 8 | 242KB | 602KB |
| 2^20 | 64 | 32 | 76 | 4 | 8 | 2 | 29 | 28 | 17 | 542KB | 1.77MB |

**L は R_q の元の個数**である（A.3 "r0 r1 r2 = L/n"）。基本方式の L（Z_q 成分数）とも、Table 5 の L（A.4 の "degree L polynomials" over Z_q）とも単位が違う。Table 5（p.39）は d=256・重み 39 のチャレンジ・Fiat–Shamir 損失を含む別の設定である。本書の Table 4 経路では Table 5 / A.4 の変換を扱わない。別途実装された Table5-inspired sparse CUDA 研究バリアント（scalar `L` は Z_q 係数数）は [`table5-inspired-experiment.md`](table5-inspired-experiment.md) を参照。これは Table 5 の厳密再現ではない。

### 1.3 記法で気づいた不整合と、実装での扱い

| 箇所 | 内容 | 扱い |
|---|---|---|
| A.1 本文 | n_i, e_j ∈ R_q^{r2 n}、N ∈ R_q^{l×r2n} と書かれているが、係数ベクトルの長さ r2nαd と合わない | R_q^{r2 n α} として実装 |
| Fig. 7 検証 | `V·y2` の V は本文の N と同じもの（Fig. 8 は v_i 表記） | N として実装 |
| A.1 本文末 | `x2^T G y2 = c2^T · n1` | Fig. 7 の `c2^T · v1` の誤植と判断 |
| γ の並び | `[γ_{1,1} … γ_{l,r1}]` の並び順が書かれていない | (c2^T⊗I_l)γ = N y2 が成り立つ、j（r1 側）が外側の並び |
| x0, x1, x2 | Eq.(18) は具体形を与えていない | 一変数多項式 F(Y)=Σ f_k Y^k として x2[i]=z^i, x1[i]=z^{r2n i}, x0[i]=z^{r1r2n i}（z ∈ R_q） |

---

## 2. 実験方法

### 2.1 観測モデル

- statement（A1, A2, t, 評価点, u）と witness を固定し、検証者のチャレンジ（c1, P, B, c2）だけをセッションごとに独立に引く。
- `recover(p, stmt, transcripts)`（CPU は `recovery.py`、CUDA は `PackedProtocol.recover`）は公開情報だけを受け取る。各トランスクリプトを独立に検証し、受理されたものだけを使う。真の witness との比較は、復元後に実験側だけが行う。
- `scale` 系の実験（CPU の `scale`、CUDA の `scale --backend cuda`）では、次の 4 ケースで `recover` を呼ぶ。`small` は別の手順で、件数 m ごとに復元と密モデルのランクを調べる（§4.1）。

| ケース | 入力 |
|---|---|
| `below_r0` | 最初の r0 − 1 件 |
| `below_r0r1` | 最初の r0·r1 − 1 件 |
| `exactly_r0r1` | 最初の r0·r1 件 |
| `all_plus_tampered` | 改ざんした 1 件（index 0）＋ 正直な全件。改ざんの対象は CPU 版が y2、CUDA 版が γ |

### 2.2 構造化解法と自己検査

- 方程式：y1^{(k)} = Σ_i c1_i s1_i、y2^{(k)} = Σ_{i,j} c1_i c2_j s2_{i,j}。y1, y2 だけを使う。
- 解き方：R_q 上で単元をピボットにして Gauss–Jordan 消去を行い、左逆 T を求めて S = T·Y とする。
- ランク不足の判定：m < K（s1 なら K = r0、s2 なら K = r0r1）のときは、Z_q に展開すると方程式が m·d 本・未知数が K·d 個なので、**計数だけで不足と判定**する。単元ピボットが見つからないときは、CPU 版・CUDA 版とも K·d ≤ 2048 の場合に限り Z_q 展開のランクを測り、K·d より小さければ `rank_deficient` とする。K·d > 2048 でランクを測れない場合と、測ったランクが K·d に達した場合は `undecided` を返す。
- 公開情報だけで行う**自己検査 7 項目**：s1 の桁 ∈ [0,δ)、t の再計算、s2 の桁 ∈ [0,δ)、u の再計算、パディングが 0、G s1 = (I⊗A2)s2、受理した全観測でトランスクリプトを完全に再現できること。

Table 5-inspired variant は別 namespace の研究経路であり、Table 4 の式・パラメータ・L（R_q 元数）には含めない。詳細と実験状態は [`table5-inspired-experiment.md`](table5-inspired-experiment.md) および [`specs/table5-inspired-l25.md`](specs/table5-inspired-l25.md) に記録する。

### 2.3 論文と異なる点（厳密な再現ではない点）

- **q**：表は log q しか与えない。q ≡ 5 (mod 8) を満たす最大の素数を選んだ（log q=60 で 2^60−107 = 1152921504606846869、log q=64 で 2^64−59 = 18446744073709551557）。
- **δ と β**：表にない。δ は表の α = ⌈log_δ q⌉ を満たす最小の 2 のべき（L=2^12 で 2^20、L=2^16 で 2^15、L=2^20 で 2^16）、β = δ−1 とした。β1, β2, βp は Lemma 5 の最小値で、ノルム検査はこの最悪上限で行う。
- **パディング**：容量 r0r1r2n が L より大きいときは、f の末尾を 0 で詰める。論文がどう扱うかは書かれていない。
- **未実装**：HNF 最適化（A_i = [A'_i | I_n]、y の一部を省略）、A.3 の確率的ノルム上限、Fiat–Shamir、Table 5 / A.4 の変換、抽出器（Lemma 7）。
- **評価点**：z ∈ R_q を一様に選んだ。λ=128 は表題から取った。
- **乱数**：CPU 版は `random.Random(seed)`、CUDA 版は NumPy PCG64。どちらも暗号用ではなく、定数時間実装でもない。

---

## 3. パラメータ

| | L=2^12（`table4-12`） | L=2^16（`table4-16`） | L=2^20（`table4-20`） |
|---|---:|---:|---:|
| q | 2^60−107 | 2^60−107 | 2^64−59 |
| δ / α | 2^20 / 3 | 2^15 / 4 | 2^16 / 4 |
| r0, r1, r2, n | 6, 3, 3, 76 | 13, 9, 8, 69 | 29, 28, 17, 76 |
| L（R_q 元の個数） | 4,096 | 65,536 | 1,048,576 |
| 容量 r0r1r2n | 4,104 | 64,584 | 1,049,104 |
| パディング | 8 | **−952（不足）** | 528 |
| 構造化解法の件数 K = r0·r1 | 18 | 117 | 812 |

値は結果 JSON の `params` と `cli params` の出力から取った。

### 3.1 サイズ式（A.3）と Table 4 の比較

| | 本実装の式の値 | Table 4 | 一致するか |
|---|---|---|---|
| L=2^12 コミットメント r0·n·d·⌈log q⌉ | 109,440 B ≈ 106.9 KiB | 106KB | 一致 |
| L=2^12 証明（Lemma 5 の最悪上限を代入） | 209,040 B ≈ 204.1 KiB | 185KB | **不一致**。論文は HNF 最適化と確率的上限を使っているとみられるが、具体値が書かれていないので再現していない |
| L=2^16 コミットメント | 210.2 KiB | 242KB | **不一致**（原因は未調査） |
| L=2^20 コミットメント / 証明 | 564,224 B / 1,960,768 B | 542KB / 1.77MB | 参考値（L20 の JSON の `params`） |

A.2 の健全性誤差式は L=2^12 で ≈ 2^-112.6、L=2^20 で ≈ 2^-109.7 になった。

### 3.2 L=2^16 列の容量不足と調整プリセット

- 表の値のままでは容量 64584 で、L=65536 に **952 個足りない**。`make_instance`・`commit`・`recover`・`run_small` / `run_scale`、CLI の `small` / `scale` は `RingParams.require_capacity()` で検査し、実行を拒否する。`params` と `estimate` は観察用に引き続き動く。
- 実験用に **n だけを 69 → 71 にした** `table4-16-adjusted-n71` を追加した（**論文の値ではない**。[`params_table4-16-adjusted-n71.json`](../results/params_table4-16-adjusted-n71.json)）。容量は 66456、ゼロ詰めは **920 個**である。
- 1 つの値だけを増やして L を満たす最小値は、r0=14（ゼロ詰め 4,016）、r1=10（6,224）、r2=9（7,121）、n=71（920）である。n を選んだのは、ゼロ詰めが最も少なく、r0, r1, r2（チャレンジの個数と K=117）が論文の列のまま残るからである。
- n を変えたので、A1, A2 の行数（MSIS の次元）・βp・サイズ式の値はすべて変わる。**Table 4 の 242KB / 602KB や安全性がこの設定に当てはまるとは主張しない。** 論文の n=69 が誤植なのか、別の定義によるものなのかは確認できていない。
- **見積もり**（[`estimate_table4-16-adjusted-n71.json`](../results/estimate_table4-16-adjusted-n71.json)。作業用 Mac での実測単価 × 演算回数）：119 セッション（117 + 2）、commit 239 s、1 セッション 14.1 s、recover 1 回 2,754 s、合計 12,928 s（約 3.6 時間）、メモリ 3,328 MiB（約 3.2 GiB）。L=2^12 では実測 peak RSS が見積もりの約 1.45 倍だったので、実行するなら `--mem-gb` を 4 GiB（既定）より大きくする必要がありそうである。**実規模の実行はしていない。**
- この見積もり JSON は、出自情報（`preset`・`params`・`provenance`）を記録する機能を入れる前に保存したもので、それらのキーを含まない（上書きはしていない）。現在の `estimate --out` は `provenance` を付ける。`is_table4_value: true` が意味するのは「Table 4 の列に載っているパラメータと値が一致するプリセット」であることだけで、方式の再現は意味しない。

---

## 4. 小規模・中間規模の結果

### 4.1 小規模（密モデルとの比較）

- tiny-d4：q ≈ 2^20、d=4, n=1, δ=16 (α=5), κ=1, λ=8, r0=r1=r2=2, L=7（パディング 1）。[`table4_small_tiny-d4.json`](../results/table4_small_tiny-d4.json)
- tiny-d8-n2：q ≈ 2^24、d=8, n=2, δ=64 (α=4), κ=2, λ=8, r0=3, r1=2, r2=1, L=12。[`table4_small_tiny-d8-n2.json`](../results/table4_small_tiny-d8-n2.json)

| 設定 | m | 構造化で復元 | s1 決定 | 密モデルで f 一意 | y2 のみで f 一意 |
|---|---|---|---|---|---|
| tiny-d4（10 シード, r0r1=4） | 2 | 0/10 | 10/10 | 0/10 | 0/10 |
| | 3 | 0/10 | 10/10 | **10/10** | 0/10 |
| | 4 | 10/10 | 10/10 | 10/10 | 10/10 |
| tiny-d8-n2（5 シード, r0r1=6） | 3 | 0/5 | 5/5 | 0/5 | 0/5 |
| | 4–5 | 0/5 | 5/5 | **5/5** | 0/5 |
| | 6 | 5/5 | 5/5 | 5/5 | 5/5 |

- 密モデルは r0r1 より少ない件数で f を一意に決めた。今回、tiny-d4 の m=3 と tiny-d8-n2 の m=4 について、密モデルの連立方程式を実際に Z_q 上で解き、s1・s2・f が真値と完全一致することを確認した（seed 0）。測ったのは線形ランクと、その連立方程式の解だけであり、非線形条件（桁・ノルム）は使っていない。結果は [`full_transcript_tiny_seed0_v1.json`](../results/full_transcript_tiny_seed0_v1.json) に保存した（CPU、`PYTHONPATH=. uv run --offline python /tmp/opencode/full_transcript_solve.py`）。
- 追加の公開式のうち、効いているのは主に range proof の `p` と `gamma` である。m=3（tiny-d4）と m=4（tiny-d8-n2）で `y1,A2,t,v0,v1,y2` だけを使うと f の曖昧さはそれぞれ 4/28、16/96 残るが、`p,gamma` を加えると 0 になる。`y1,A2,t` だけでは足りない。
- これは「y2 だけを使う構造化解法の r0·r1 が情報理論的な下界ではない」ことの小規模確認である。Table 4 実規模の密モデル・求解は未実行で、結合次数や rank の一般式も未証明である。
- 基本方式（Z_q、§5.1）では、full モデルは f の決定次元を増やすが、f が一意になる最初の m は y-only と同じだった（[`experiment-report.md`](experiment-report.md) §5）。環方式との違いは、range proof の `p,gamma` が独立な線形式を追加するかどうかにある、という作業仮説を置いている。

Table 4 の各列について、full モデルで使う式をすべて独立と仮定した**スカラー計数の必要条件**を置くと次のようになる。`N=(s1+s2)·d`、`R0` は 1 回だけ使う `t,A2,v0` の式数、`S` は 1 セッションあたりの `y1,v1,p,gamma,y2` の式数で、`ceil((N−R0)/S)` を出した。実際の rank はこれより小さくなり得るので、**下界でも実現値でもない**。

| Table 4 | K=r0·r1 | N | R0 | S | ceil((N−R0)/S) |
|---|---:|---:|---:|---:|---:|
| L=2^12 | 18 | 525,312 | 58,560 | 44,544 | 10.5 |
| L=2^16 | 117 | 6,975,072 | 287,456 | 114,912 | 58.2 |
| L=2^20 | 812 | 142,184,448 | 2,046,240 | 444,032 | 315.6 |

- この計数は `p,gamma` を含む full モデルの式をすべて独立とみなした楽観値である。Table 4 の実 rank を測ったものではなく、`p,gamma` を使う構造化 solver も未実装である。
- 正直な証明が拒否された例はなかった。復元できた全ケースで f・s1・s2 が正解と一致し、自己検査も成功した。

### 4.2 中間規模 mid-d32

q・δ=2^20・α=3・d=32・κ=8・λ=128・l=3 は Table 4 の L=2^12 列と同じで、n=2, r0=3, r1=2, r2=2, L=24 だけを小さくした。

| 実行 | 入力件数 | 状態 | 正解との一致 |
|---|---|---|---|
| `below_r0` | 2 | rank_deficient（s1・s2 とも） | — |
| `below_r0r1` | 5 | rank_deficient（s1 は決定） | s1 一致 |
| `exactly_r0r1` | 6 | recovered、自己検査すべて成功 | f, s1, s2 一致 |
| `all_plus_tampered` | 9 | recovered、改ざん分（index 0）だけを除外 | f, s1, s2 一致 |

CPU 版（[`table4_scale_mid-d32_seed0.json`](../results/table4_scale_mid-d32_seed0.json)）は合計 0.53 s・peak RSS 約 24 MiB だった。CUDA 版（[`table4_cuda_mid_d32_seed0_v1.json`](../results/table4_cuda_mid_d32_seed0_v1.json)）でも、4 ケースの状態と一致判定は同じだった。

---

## 5. Table 4 L=2^12 列の値での結果（CPU、seed 0）

[`table4_scale_L12_seed0.json`](../results/table4_scale_L12_seed0.json)。パラメータは §3 のとおり。

**実行条件**：seed 0、20 セッション（r0r1=18 ＋ 追加 2）。上限は時間 500 s・メモリ 2 GiB（ru_maxrss をポーリングするソフト上限）で、どちらにも達せずに `completed: true` で終了した。

**正直な証明と改ざん**

- 正直な証明は 20/20 件が受理された。
- y2[0] に定数 1 を足すと `eval_y2, A2, N` で拒否され、γ[0] に定数 1 を足すと `gamma_const, N` で拒否された。
- 観測した最大ノルムは ‖y1‖=1.71e8（β1=1.61e9）、‖y2‖=1.26e10（β2=1.24e12）、‖p⃗‖=2.22e10（βp=3.53e13）で、すべて Lemma 5 の上限を下回った。

**復元**

| ケース | 入力件数 | 状態 | s1 層 | s2 層 | 正解との一致 | 経過時間 |
|---|---|---|---|---|---|---|
| `below_r0` | 5 | rank_deficient | 計数で不足（m·d=160 < K·d=192） | 計数で不足（160 < 576） | — | 7.16 s |
| `below_r0r1` | 17 | rank_deficient | recovered | 計数で不足（544 < 576） | s1 一致 | 31.30 s |
| `exactly_r0r1` | 18 | recovered | recovered | recovered | f, s1, s2 一致 | 78.39 s |
| `all_plus_tampered` | 21（y2 改ざん 1 ＋ 全 20） | recovered | 20 件使用 | 20 件使用 | f, s1, s2 一致 | 91.40 s |

- 18 件と 21 件では自己検査 7 項目がすべて成功した。17 件では s1 の 2 項目（桁、t の再計算）が成功した。
- 18 件で一意に決まったのは、seed 0 のこのチャレンジ列での結果である。

**時間とメモリ**：run_scale 内の経過時間は合計 266.77 s（インスタンス生成 13.08 s、20 セッション 42.50 s、recover 4 回 208.25 s）。recover の時間の大半は検証と自己検査で、連立の解法自体は 18 件で 8.88 s だった。peak RSS は 541,622,272 B ≈ 516.5 MiB で、見積もりの 355.5 MiB を上回った。

**基本方式の L15 との違い**：基本方式の L15-r32-a3 は、Z_q 上の 32,768 成分を 1,088 件観測し、1,024 件目（r^ℓ）で s_2 がフルランクになった。こちらは R_q 上の 4,096 元を 20 件観測し、18 件（r0·r1）で決まった。方式・L の単位・件数の数え方がすべて違うので、件数や時間を直接比べることはできない。

**前回の試行**：上限 1800 s / 3 GiB の前回の実行は、途中でプロセスが外部から強制終了され（exit 137）、JSON は残らなかった。原因は特定していない。上の JSON は、その後に独立に再実行した 1 回の結果である。CPU 経路は JSON を最後に一括で保存するので、強制終了されると途中経過が残らない。

---

## 6. Table 4 L=2^20 の CUDA 全規模実験（seed 0）

### 6.1 結果ファイルとコードの版

| ファイル | 内容 |
|---|---|
| [`table4_cuda_L20_seed0_full_v1.json`](../results/table4_cuda_L20_seed0_full_v1.json) | 結果のまとめ（69,764 B） |
| [`table4_cuda_L20_seed0_full_v1.json.progress.jsonl`](../results/table4_cuda_L20_seed0_full_v1.json.progress.jsonl) | 段階ごとの進捗（2,317 行、450,307 B） |
| [`table4_cuda_L20_seed0_full_v1.provenance.json`](../results/table4_cuda_L20_seed0_full_v1.provenance.json) | 実行コマンド、環境、ソース 15 ファイルの SHA-256 |

**どのコードで実行したか**（後から追えるよう記録しておく）

- provenance の記録：branch `feat/table4-l20-cuda`、base commit `4ca51c8`、`uncommitted_implementation: true`。ハッシュは observation generation 中に取得し、実装は launch 前に凍結した（launch 前のソース取得や網羅的な証明ではない）。
- 記録された 15 ファイルの SHA-256 は、実装をコミットした **`8d91496`**（feat: add exact CUDA backend）と、結果を記録した `e7dba9d` のファイルに**すべて一致する**。
- その後のコミット **`68df170`**（Fix CUDA projection layout handling）で `cmnw24_ring/packed.py` が変わったため、**現在の HEAD のコードはこの実行と同じではない**。HEAD とは `packed.py`・`cli.py`・`experiments.py`・`params.py` の 4 ファイルでハッシュが異なる（後の 3 つは main の `d168751` を merge した分）。
- `68df170` が直したのは、**明示的に渡した P** が C 連続でない配列だった場合の読み違いである（`tests/test_packed_p_layout.py`）。L=2^20 の runner は P を保持せず、公開 `p_seed` から P を再生成する。コードを読む限り、この経路は修正前から C 連続の配列を作っている。ただし、**修正後のコードで L=2^20 を再実行してはいない。**
- 当該コミットを見るには `git show 8d91496`、修正内容は `git show 68df170`、ハッシュの照合には provenance JSON の `source_sha256` を使う。

### 6.2 実行環境と条件

- GPU：NVIDIA GeForce RTX 5060（total 8,546,484,224 B）、CUDA runtime 12090、CuPy 14.2.0。
- WSL2（Linux 6.18.58.1-microsoft-standard-WSL2）、Python 3.11.15、NumPy 2.4.6。
- 上限：時間 7,200 s、ホスト RSS 16 GiB（ソフト上限）、CuPy pool 5 GiB。
- コマンド（provenance に記録されたもの）：

```zsh
uv run --offline --extra gpu python -m cmnw24_ring.cli scale --preset table4-20 --backend cuda --extra 2 --seed 0 --budget 7200 --mem-gb 16 --gpu-gb 5 --out results/table4_cuda_L20_seed0_full_v1.json
```

（これは記録用のコマンドである。この出力先はすでにあるので、今実行しても拒否される。再現するときは §8 のコマンドを使う。）

### 6.3 パラメータ・生成・検証

- q = 2^64−59 = 18,446,744,073,709,551,557、d=32、n=76、α=4（δ=2^16）、κ=8、λ=128、l=2、r0=29、r1=28、r2=17。
- L = 1,048,576 個の R_q 元、容量 1,049,104、**パディング 528**、K = r0·r1 = **812**。
- seed 0 で **814 セッション**（812 ＋ `--extra 2`）を生成し、**814/814 件が独立検証で受理**された。
- 改ざん検査：y2 の改ざんは `eval_y2, A2, N` で、γ の改ざんは `gamma_const, N` で拒否された。
- RNG は NumPy PCG64（session seed = seed + 1 + session_index）で、CPU 版の `random.Random(seed)` とは系列が異なる（`rng.sequence_matches_cpu = false`）。

### 6.4 公開情報だけによる復元

| ケース | 入力 | 結果 | 正解との一致・検査 |
|---|---:|---|---|
| `below_r0` | 28 | rank_deficient（s1・s2 とも計数で不足） | — |
| `below_r0r1` | 811 | rank_deficient（s1 は決定、s2 は計数で不足） | s1 一致、桁・t の検査は成功 |
| `exactly_r0r1` | **812** | **recovered** | **s1・s2・f が完全一致、自己検査 7 項目すべて成功** |
| `all_plus_tampered` | 815（γ 改ざん 1 ＋ 正直 814） | recovered | index 0 の改ざんだけを拒否し、残り 814 件を使用。s1・s2・f が完全一致、自己検査 7 項目すべて成功 |

`exactly_r0r1` と `all_plus_tampered` では、両層で `consistent = true`（全行で M·S = Y）も記録した。

### 6.5 時間と資源（実測）

| 項目 | 実測 |
|---|---:|
| インスタンス生成 | 6.15 s |
| 1 セッションの証明 / 検証 | 0.22–0.29 s / 平均 0.29 s |
| `exactly_r0r1` の recover | 653.98 s（検証 240.22 s、解法 138.11 s、自己検査・replay 275.27 s） |
| `all_plus_tampered` の recover | 634.86 s |
| **全体 `seconds_total`** | **2,006.76 s（約 33 分 27 秒）** |
| **peak RSS** | **8,126,406,656 B ≈ 7.57 GiB** |
| 進捗地点で sampled した GPU 使用量 / CuPy pool の最大値 | 2,812,092,416 B ≈ 2.62 GiB / 3,727,967,232 B ≈ 3.47 GiB |

- GPU の値は進捗イベントの地点でのサンプルで、連続的に測ったデバイス全体の peak ではない。
- 事前のメモリモデル（ホスト 8.49 GiB、GPU 4.56 GiB）は保守的な見積もりで、実測を保証するものではない。

### 6.6 解釈

- 812 件は、y だけを使う構造化解法の計数条件である。公開情報全体を使った復元に必要な最小件数を示すものではない。
- seed 0 の 1 試行だけの結果である。
- Table 4 の厳密な再現でも安全性評価でもない（§2.3）。

### 6.7 先行 pilot（全規模実験とは別の実行）

[`table4_cuda_L20_pilot_seed0_v4.json`](../results/table4_cuda_L20_pilot_seed0_v4.json)（v1〜v3 も同じフォルダに残している）。実寸パラメータで 3 セッションだけを実行し、消去の一部を測った。

- インスタンス生成 6.02 s。3 件すべてが受理され、改ざんは拒否された。3 件からの公開復元は、両層で正しく計数不足を返した。
- K=812, m=814 の拡大行列で 3 ピボットを処理するのに 0.0746 s かかった。これは公開ランダム行列のサンプルであり、実観測行列で 812 ピボットすべてを処理したものではない。
- pilot 全体 10.08 s、peak RSS ≈ 1.29 GiB。
- 8×32 と 32×8（d=32）の厳密な環行列積で CPU と GPU の結果が一致した。所要時間は CPU 0.0450 s、GPU（転送込み）0.00043 s。workload 限定の比較で、backend 全体の速度比ではない。

### 6.8 L=2^12 の CUDA 版

[`table4_cuda_L12_seed0_v1.json`](../results/table4_cuda_L12_seed0_v1.json)：20 件すべてを受理し、4 ケースの状態と一致判定は CPU 版（§5）と同じだった。全体 15.13 s、peak RSS ≈ 675 MiB。ただし、CPU 版とは実行機も乱数系列も違うので、時間の比を backend の純粋な速度比とはみなさない。

---

## 7. CUDA 実装と最適化

`--backend cpu` が既定で、CPU 実装・パラメータ・過去の結果は変わらない。`scale --backend cuda` と `pilot` は次の packed 実装を使う。CUDA を要求して使えない場合はエラーになり、CPU に自動で切り替えることはない。

| ファイル | 役割 |
|---|---|
| `cuda_backend.py` | CuPy の初期化、厳密な uint64 積。CuPy や GPU がない場合は明示的にエラー |
| `packed_kernels.py` | 環行列積、gadget、P·e、B·P、Gauss–Jordan 消去の RawKernel |
| `packed.py` | packed 形式の statement / transcript / witness、Eq.(18)、Fig. 7 の証明・独立検証・公開復元・自己検査 |
| `cuda_experiments.py` | 容量・資源の事前検査、warmup と CPU 比較、実験・pilot、JSONL 進捗 |

**厳密な整数演算**

- 係数は NumPy / CuPy の uint64 で持ち、浮動小数点や FFT は使わない。
- q64 = 2^64−59 と q60 = 2^60−107 の積は、`__umul64hi` で 128 ビット積の上位を取り、`2^k ≡ c (mod q)` を使って折り畳む。carry も明示的に還元する。それ以外の法では、遅いが厳密な double-and-add を使う（小規模の照合用）。
- P·center(e) と B·P は、int64 で合計すると溢れうるので、mod q で逐次加減算する。

**メモリ設計**

- witness と計算中の行列タイルは GPU に置き、全観測の右辺（y1, y2）はホスト RAM に置く。内積方向は 128 要素ずつ、復元の右辺は 32 列ずつ GPU に転送するので、全右辺を VRAM に複製しない。
- 各トランスクリプトは P の代わりに公開 uint64 の `p_seed` を持つ。P（χ = −1:1/4, 0:1/2, 1:1/4）は検証や replay のたびに seed から再生成するので、814 個の P 行列を RAM に溜めない。seed と明示 P の二重指定や不正な seed は拒否する。
- 814 観測でのサイズの目安：ホストの全 y1+y2 ≈ 2.655 GiB、GPU の witness s1+s2+f ≈ 1.310 GiB、P 1 件 ≈ 20.19 MiB、814×(812+814)×32 の拡大行列 ≈ 0.316 GiB。
- 単元ピボットの逆元だけは、公開の 32 係数から CPU の `Ring.inv` で求める。行の正規化と消去は GPU で並列に行う。T·M = I と、全行の M·S = Y を検算する。

**資源制限と出力**

- `--gpu-gb` は CuPy の memory pool のハード上限（ドライバや他プロセスの使用分は別）、`--mem-gb` は RSS ポーリングのソフト上限、`--budget` は SIGALRM による時間上限である。
- CUDA では `--out` が必須である。結果 JSON と `<out>.progress.jsonl` を排他的に新規作成し、段階ごとに flush / fsync する。SIGKILL されても、最後の JSONL 行で到達段階が分かる。**進捗は checkpoint ではなく、再開機能はない。**
- 保存するのは summary・時間・真値比較の bool だけで、witness・モデル配列・右辺・P はディスクに書かない。CuPy / NVRTC のキャッシュはリポジトリ内の `.cuda-cache/`（Git 管理外）に置く。

**テストでの照合**：tiny では、CPU と同じ statement・チャレンジから GPU の証明が全メッセージで一致することを確かめる。mid-d32 の q60 / q64 では、GPU が作った statement と witness をテスト内で CPU 形式に変換し、CPU の検証器と replay で独立に確かめる。q60 / q64 の積は Python の多倍長整数と照合する。CUDA テストは GPU がない環境では skip される。

---

## 8. 再現方法

プロジェクトのルートで実行する。時間上限に SIGALRM を使うので Unix 専用。`cmnw24_ring.cli` の `--out` は、**リポジトリ内の新しいファイル**にしか書かない（既存ファイルやリポジトリ外は拒否）。下の例の `results/rerun_*.json` は、まだ存在しない名前である。

**CPU（標準ライブラリのみ）**

```zsh
# テスト（GPU・NumPy がなければ CUDA 関連は skip）
uv run --offline python -m unittest discover -s tests -t .

# パラメータ・サイズ式・見積もり
uv run --offline python -m cmnw24_ring.cli params --preset table4-12
uv run --offline python -m cmnw24_ring.cli estimate --preset table4-12
uv run --offline python -m cmnw24_ring.cli params --preset table4-16-adjusted-n71
uv run --offline python -m cmnw24_ring.cli estimate --preset table4-16-adjusted-n71

# 小規模・中間規模
uv run --offline python -m cmnw24_ring.cli small --preset tiny-d4 --seeds 10 --out results/rerun_table4_small_tiny-d4.json
uv run --offline python -m cmnw24_ring.cli scale --preset mid-d32 --budget 300 --mem-gb 2 --out results/rerun_table4_scale_mid-d32_seed0.json

# Table 4 L=2^12（前回は約 4.5 分・peak RSS 約 517 MiB）
uv run --offline python -m cmnw24_ring.cli scale --preset table4-12 --budget 500 --mem-gb 2 --out results/rerun_table4_scale_L12_seed0.json
```

`small --preset table4-16` と `scale --preset table4-16` は容量不足で exit 1 になる（意図した動作）。調整版の実規模 `scale --preset table4-16-adjusted-n71` は数時間かかる見込みで、まだ実行していない。

**CUDA（optional。CUDA 12 系の NVIDIA GPU が必要）**

```zsh
# リポジトリの .venv に optional 依存（cupy-cuda12x, numpy）を入れる
uv sync --python 3.11 --extra gpu

# CPU+GPU テスト
uv run --extra gpu --python 3.11 python -m unittest discover -s tests -t .

# 中間規模の完全経路
uv run --extra gpu --python 3.11 python -m cmnw24_ring.cli scale --preset mid-d32 --backend cuda --budget 120 --mem-gb 2 --gpu-gb 1 --out results/rerun_cuda_mid_d32_seed0.json

# 実寸 L=2^20 の pilot（3 セッションのみ。全 814 件は実行しない）
uv run --extra gpu --python 3.11 python -m cmnw24_ring.cli pilot --preset table4-20 --backend cuda --sessions 3 --seed 0 --budget 600 --mem-gb 16 --gpu-gb 5 --out results/rerun_cuda_L20_pilot_seed0.json

# L=2^20 の全規模（§6 と同じ条件。前回は約 33 分・peak RSS 約 7.6 GiB）
uv run --offline --extra gpu python -m cmnw24_ring.cli scale --preset table4-20 --backend cuda --extra 2 --seed 0 --budget 7200 --mem-gb 16 --gpu-gb 5 --out results/rerun_cuda_L20_seed0_full.json
```

- §6 の結果と同じコードで再現したい場合は、`8d91496` を checkout した別の作業ツリーで実行する。HEAD は `68df170` などの変更を含む（§6.1）。
- CPU の `estimate` は CPU 実装専用の見積もりで、CUDA の性能予測には使えない。

---

## 9. 限界・未解決点

- **単一 seed**：L=2^12（CPU）と L=2^20（CUDA）はどちらも seed 0 の 1 回だけである。「r0·r1 − 1 件で不足、r0·r1 件で復元」という境界もこの 1 シードでしか確かめていない。中間規模も 1 シード、小規模もシード数は少ない。
- **L=2^16**：表の値（n=69）では容量が 952 個足りない。調整版（n=71、パディング 920）は見積もりだけで、実規模では実行していない。論文の値が誤植なのか別の定義なのかは確認できていない。
- **論文との不一致**：L=2^12 の証明サイズ（204.1 KiB と 185KB）、L=2^16 のコミットメントサイズ（210.2 KiB と 242KB）が表と合わない。
- **線形モデルの範囲**：tiny では full 密モデルを実際に解いて復元まで確認した（§4.1）。Table 4 規模では未知数が多すぎて密モデルを作れず、ほかの公開情報（v0, v1, p⃗, γ, t, u）を使うと実際に何件で決まるかは測っていない。full-transcript の構造化 solver と、非線形条件（桁・ノルム）を使った復元も未実装である。
- **安全性**：hiding・知識健全性・MSIS の困難性は、表の値でも調整版でも評価していない。
- **コードの版**：L=2^20 の結果は修正前のコード（`8d91496`）によるもので、修正後のコードでは再実行していない（§6.1）。
- **メモリ上限**：ホストのメモリ上限はポーリングによるソフト上限である（macOS では `setrlimit(RLIMIT_AS)` を設定できなかった）。
