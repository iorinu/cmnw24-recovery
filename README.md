# CMNW24 §5.1 基本対話型方式：反復トランスクリプトからの witness 復元実験

CMNW24（Cini–Malavolta–Nguyen–Wee, CRYPTO 2024）の §4 のコミットメントと §5.1 Fig. 6 の基本対話型評価証明を Python（標準ライブラリのみ）で実装した。同じ witness ω・同じ評価点について、検証者のチャレンジだけを独立に変えたセッションを繰り返し観測する。そのうえで、**公開情報だけから ω = ((s_j)_{j=0..ℓ}, f) を復元する**実験を行った。

> **注意**
> - これは論文の Table 4・Table 5 の再現ではない。Table 4 は Appendix A の環上の最適化方式、Table 5 はそれを有限体向けに変換し Fiat–Shamir 損失を含めたもので、どちらも Fig. 6 の基本方式とは別のプロトコルである。
> - 実装は研究用の試作で、安全なパラメータ選択・定数時間実装・暗号学的乱数を使っていない。**実運用には使えない**。
> - 論文は hiding を要求していない（§2.1「we do not require hiding」）。また y_0 = s_0 は平文で送られる。したがって本実験は「論文が主張した安全性の破り」ではない。反復した対話型証明が公開評価値の他にどれだけの情報を与えるかを測ったものである。

Appendix A / Table 4 の別実装は [`docs/table4-experiment.md`](docs/table4-experiment.md) を参照。optional CuPy/CUDA backend で packed 配列による証明・独立検証・公開復元を行い、**実寸 L=2^20 の seed 0、全814セッションの復元実験が完了**した（同ドキュメント §9）。既定の CPU 経路は標準ライブラリだけで動く。

Table5-inspired 専用 CUDA runner の tiny complete recovery、scalar `L=2^25` pilot、および seed 0 scale trial は [`docs/table5-inspired-experiment.md`](docs/table5-inspired-experiment.md) に記録した。scale trial では550観測の `exactly_r0r1` ケースで完全復元を確認したが、次の改ざん入力ケース中に CUDA pool の5 GiB上限で中断し、全runner gateは完了していない。従って L25 の全実験成功とは扱わない。承認仕様・実装状況・実験状態は [`docs/specs/table5-inspired-l25.md`](docs/specs/table5-inspired-l25.md)。

パラメータ/資源計画は `table5-params` / `table5-plan` で CUDA import なしに確認できる。CUDA 専用の tiny 完全復元入口は `uv run --offline --extra gpu python -m cmnw24_ring.cli table5-small --preset table5-inspired-tiny --backend cuda --seed 0 --budget 300 --mem-gb 4 --gpu-gb 2 --out results/<new-name>.json`。実寸 `table5-pilot` / `table5-scale` も明示的な CUDA backend・予算・新規出力先が必須である。これは実験用設定で、Table 5 の完全再現・安全性評価ではない。

---

## 1. 結論（現存の結果 JSON に基づく）

| 実験 | L | 観測セッション数 | 結果 | 正解との一致 | 出典 |
|---|---:|---:|---|---|---|
| 小規模 tiny（20 シード） | 8 | 1〜32 | 4〜15 件で復元（シードによる） | 復元できた全ケースで一致 | `results/small_tiny.json` |
| 小規模 small-k2（10 シード） | 32 | 1〜12 | 4〜8 件で復元 | 一致 | `results/small_k2.json` |
| L9-r8-a3 | 2^9 | 128 | 64 件目でフルランク・復元 | f, s_0, s_1, s_2 すべて一致 | `results/scale_L9-r8-a3.json` |
| L12-r16-a3 | 2^12 | 320 | 256 件目でフルランク・復元 | すべて一致 | `results/scale_L12-r16-a3.json` |
| **L15-r32-a3** | **2^15** | 1088 | **1024 件目でフルランク・復元** | **すべて一致** | `results/scale_L15-r32-a3.json` |
| L15-r32-a4 | 2^15 | 1088 | 1024 件目でフルランク・復元 | すべて一致 | `results/scale_L15-r32-a4.json` |
| L15-r16-k8 | 2^15 | — | **未達**（実行がプロセスごと強制終了され、JSON なし） | — | 見積もりのみ `results/estimate_L15-r16-k8.json` |
| L15-r8-l4 | 2^15 | — | **未実施**（見積もりのみ） | — | `results/estimate_L15-r8-l4.json` |
| **Table 4 L=2^20 CUDA seed 0** | **2^20 R_q 元** | **814** | **812 件で復元**（28件不足、811件はs1のみ） | **s1, s2, f が完全一致、自己検査7項目成功** | `results/table4_cuda_L20_seed0_full_v1.json` |
| **Table5-inspired scalar L=2^25 seed 0** | **2^25 Z_q 係数** | **552 planned、552生成・受理** | **550観測 exact-K ケースは完全復元。次の553入力ケースで中断** | **exact-K の f/s1/s2 と全9 checks は一致。全体gate未完了** | `results/table5_inspired_L25_seed0_full_v1.json` |

- 大規模の 4 実験すべてで、観測 1088 件（または 128・320 件）に検証で拒否されたものはなかった（`rejected = 0`）。復元後に次の 2 つの自己検査を行い、どちらも成功した。
  - 関係 R_{ℓ,β} が成り立つこと（`relation_holds`）
  - 観測した全チャレンジで正直な証明者を再実行すると、観測トランスクリプトと完全に一致すること（`transcripts_reproduced`）
- ランク不足の識別：構造化解法（y のみを使う方法、§4）に r^ℓ − 1 件だけを与えると、L9・L12・L15-r32-a3 のいずれも次のようになった。
  - `status = rank_deficient` を返し、witness は返さない。
  - s_ℓ のランクは r^ℓ − 1 / r^ℓ。
  - 決まった層（s_0, s_1）だけが正解と一致した。
  - L15-r32-a4 では時間短縮のためこの確認を省いた（`--no-deficient`）。
- L=2^15（r=32, α=3）の所要時間：セッション生成 2.8 s、掃き出し 31.3 s、自己検査 2.9 s、ランク不足確認を含めた合計 67.7 s。
- 構造化解法で観測された「最低何件必要か」は、下の計数下界 r^ℓ と一致した。この r^ℓ は、y のみを使う本手法の設計行列がフルランクになるための必要条件である。秘密の復元一般に必要な件数の下界ではない。v_i などほかの公開情報や非線形条件も使えば、より少ない件数で決まる可能性は否定できない（§4「線形モデルの限界」）。また、これは各シード 1 回ずつの観測で、一般に r^ℓ 件で必ず足りるという意味でもない。小規模ではシードによって r^ℓ より多く必要だった（tiny で 4〜15 件）。
- L=2^20 の結果は CUDA 版の**1シードのみ**。ここでの y のみの計数境界812件はこの構造化解法の必要条件であり、公開情報全体を使った復元の一般的な最小件数を示さない。
- CUDA 版は CPU 版と疑似乱数系列が異なる。論文 Table 4 の厳密再現・安全性評価（hiding、知識健全性、MSIS）は主張しない。HNF 最適化と Fiat–Shamir も対象外。

## 2. 対象方式とパラメータの定義（論文 §3–5 を照合済み）

### 2.1 記号と次元（Table 1, §4, §5）

| 記号 | 次元 | 意味 |
|---|---|---|
| L | r^{ℓ+1} κ n τ | コミットするベクトル f ∈ Z_q^L の長さ（§4 Setup, Table 1 "bound on the dimension of the committed vector"） |
| A | n × rnα | 公開行列 |
| s_j | r^{j+1} κ n τ α（j=0..ℓ） | opening の各層。正規の値は G^{-1} の桁なので 0 ≤ s < δ |
| t, u | κnτ | コミットメント、評価値 |
| X_j | τ × rτ | 評価点。τ=1 の一変数では X_j = x_j^T, x_j[m] = x^{r^j m}（§6, Lemma 13） |
| C_i | {0,1}^{rκ×κ} | 検証者のチャレンジ |
| y_i, v_i | rκnτα, rκnτ | 証明者の i 回目の応答（y_i = s_0^{(i)}、v_i は部分評価、v_ℓ = f^{(ℓ)}） |
| α | ⌈log_δ q⌉ | gadget の桁数 |
| β | δ（Theorem 3 の β ≥ δ に従う） | 正規 opening のノルム上限。y_i の上限は (rκ)^i β（Lemma 2） |

**L の扱い**
- 本実装の L は §4 の定義どおり L = r^{ℓ+1}κnτ（f の Z_q 成分数）。n=κ=τ=1 なら、一変数多項式の係数の個数（次数 < L）に等しい。
- κn > 1 のとき、Fig. 6 の u は κn 個のブロック評価になる。テストでは `u_0 + x^{r^{ℓ+1}} u_1` が多項式全体の値に一致することを確かめた。ただし、ブロック評価を 1 つに結合する手順は論文に明記されておらず、こちらの解釈である。
- Table 4 の L は L = r0·r1·r2·n で、**R_q（d=32）の元の個数**である（Appendix A "Relation"、A.3 "r0 r1 r2 = L/n"）。
- Table 5 の L は、A.4 の原文では「degree L polynomials」over Z_q と書かれており、[AFLN23] の変換で R_q（d=256）上の「degree L/d polynomials」の評価に帰着される。原文は L を「次数」と呼ぶだけで、係数の個数（次数 < L）なのか次数そのもの（係数 L+1 個）なのかは明記していない。Theorem 3 は「degree < N」と書き分けているが、Table 5 との対応は示されていない。
- 本実験の「L=2^15」は Z_q 上の係数数が 2^15（次数 < 2^15）という意味である。Table 5 の L=2^15 とは規模の目安として対応させたが、上の理由で厳密に一致するとは限らない（違うとしても 1 程度）。また方式自体も異なる。

### 2.2 論文の記法で確認した不整合（実装での扱い）

| 箇所 | 内容 | 実装での扱い | 根拠 |
|---|---|---|---|
| §4 Open | G s_j = (I_{r^{j+1}κ**n**τ} ⊗ A) s_{j+1} は、n>1 だと列数が s_{j+1} の長さと合わない | 関係 R_{ℓ,β} の (I_{r^{j+1}κτ} ⊗ A) を使用 | `test_paper_typo_findings` |
| G_{rκnτ} の並び | §3 は G_{n,α,q} = g ⊗ I_n と定義。G_{rκnτ} を字義どおり g ⊗ I_{rκnτ} と読むと折り畳みと可換にならず、正直な証明が拒否される | §5.2 の証明どおり I_{rκτ} ⊗ G_n（ブロック配置） | `test_literal_global_gadget_breaks_completeness` |
| ノルム上限の添字 | §5.1 冒頭の β_{ℓ-i-1} = (rκ)^i β と Lemma 2 の β_{ℓ-i} = (rκ)^i β が 1 ずれている | Lemma 2（ノルムの証明と整合する方） | `test_honest_sessions_accepted` |
| w_i の添字範囲 | Fig. 6 の w_i = (s_j^{(i)})_{j∈[0,ℓ-i-1]} は R_{ℓ-i}（j∈[0,ℓ-i]）と 1 ずれている | R_{ℓ-i} に合わせる | — |
| R_{ℓ-i} 中の t | (I⊗A) s_0^{(i)} = t は t^{(i)} の誤植とみなす | t^{(i)} | — |

## 3. Fig. 6 基本方式と Table 4 / Table 5 の違い

| 観点 | 本実験（§5.1 Fig. 6） | Table 4（Appendix A） | Table 5（A.4） |
|---|---|---|---|
| 代数 | Z_q（q は素数） | R_q = Z_q[X]/(X^d+1), d=32 | 内部は R_q, d=256。Z_q 上の評価を [AFLN23] で帰着 |
| ラウンド構造 | 同じ r で ℓ 回折り畳み、最後に witness を送る | r0, r1, r2 を別々に設定、A1, A2 を分ける。第 2 段は射影（approximate range proof）を使う exact proof（Fig. 7） | Table 4 の方式を利用 |
| チャレンジ | C ∈ {0,1}^{rκ×κ}、κ は列数（統計パラメータ） | c ∈ R_q, ‖c‖ ≤ κ。**κ は係数の上限で、意味が異なる** | 三値係数・Hamming 重み 39 の多項式 |
| 非対話化 | なし（独立な対話セッション） | 対話型で見積もり | Fiat–Shamir 損失（Q=2^64、λ=192）を含む |
| L の単位 | Z_q 成分数 | R_q 元の個数 | Z_q 係数数 |

### Table 4 由来の値を基本方式に当てはめられるか

| Table 4 の値 | 基本方式での扱い |
|---|---|
| log q = 60 / 64 | 当てはめた。q = 2^60 未満の最大素数（Table 5 の q ≈ 2^60 とも一致） |
| α = 3 / 4 | 当てはめた。α=3 → δ=2^20（L15-r32-a3）、α=4 → δ=2^15（L15-r32-a4）。基本方式では gadget の桁数として同じ役割をもつ |
| d = 32 | 当てはまらない。基本方式に環はない |
| n = 69〜76 | そのままでは不適。Module-SIS の n は R_q 上の行数で、Z_q 換算では n·d 行に相当する。本実験は n=1 で、SIS の安全性は考慮していない |
| κ = 8 | 記号だけ同じで意味が違う。L15-r16-k8 は「基本方式の κ=8」を試す設定で、Table 4 の κ の再現ではない（しかも未達） |
| r0, r1, r2 | 基本方式は単一の r。r0·r1·r2 の積の規模だけが参考になる |

**128 ビット相当について**：Table 2 では基本方式は n = O(λ), κ = O(λ) である。定数は示されていないので、漸近記法から具体的なパラメータは決まらない。基本方式で Table 5 と同程度の安全性を満たす具体的な設定は評価していない。本実験の κ=n=1 は安全性のない設定で、情報漏洩の構造を見るためだけのものである。

## 4. 観測条件と復元方法

### 観測条件
- A, t, X_j（評価点）, u, ω を固定する。各セッションは最初から実行し、検証者のチャレンジ C_1..C_ℓ だけを独立一様に選ぶ。
- 乱数は再現性のため `random.Random(seed)` を使う（暗号用ではない）。
- Fiat–Shamir 版で同じ入力を繰り返すと、同じチャレンジになり新しい情報は出ない。本実験はその状況を扱っていない。

### 公開データと秘密データの分離
- `recover(params, stmt, transcripts)` は公開情報（パラメータ, A, t, X_j, u, トランスクリプト）だけを受け取る。引数がこれだけであることもテストで確認している。
- 検証で拒否されたトランスクリプトは使わない。
- 真の witness との比較は、復元後に実験側（`experiments.py`）で行う。

### 線形モデル（構造化解法）
- y_j = (M_t ⊗ I_B)·s_j。ここで M_t = C_j^T (C_{j-1}^T ⊗ I_r)···(C_1^T ⊗ I_{r^{j-1}}) は κ × r^jκ、B = rnτα。
- 各セッションの M_t を積み上げた設計行列 D_j が列フルランク（r^jκ）なら、s_j は mod q で一意に決まる。正規 opening は 0 ≤ s < δ ≪ q なので、対称リフトで整数に戻せる。
- s_0 = y_0。f = G s_ℓ。
- 扱う行列は (r^jκ) × (r^jκ + B) だけで済む。L=2^15 では 1024 × 1120 になる。
- D_ℓ の行数は mκ なので、列フルランクには mκ ≥ r^ℓκ、つまり m ≥ r^ℓ が必要である（計数下界）。r^ℓ − 1 件以下では、チャレンジが何であっても D_ℓ はランク不足になる。これは y のみを使う本手法の必要条件であり、秘密の復元一般に必要な件数の下界ではない。

### 線形モデルの限界
1. 構造化解法は y の観測だけを使う。これでフルランクになることは一意復元の**十分条件**にすぎない。
   - 小規模では、v_i・公開関係・評価式も含む密な「完全線形モデル」（`oracle.py`）の対象ランク dim z − dim P_z(ker M) と比べた。完全モデルの方が対象ランクは高かった（例：tiny、m=4 で f の中央値 6/8 に対し y のみは 4/8）。
   - ただし今回のシードでは、完全モデルで f が一意になった割合と、構造化解法で復元できた割合は、すべての m で同じだった。これは観測にすぎず、一般には証明していない。
2. 二値の桁制約・ノルム条件などの非線形条件は使っていない。線形モデルでランクが不足するとき、桁制約まで満たす候補が 1 つに絞れるかは**未判定**である。
3. 完全線形モデルは未知数が L·α 程度になり、大規模では作れない（L=2^15 で約 5.7×10^10 成分、約 2 TB の見積もり）。そのため大規模で完全モデルの対象ランクは測っていない。
4. 小規模の集計列「復元値=正解」は、復元に成功したケースだけを判定している。ランク不足時に部分的に決まった層の一致は、各行の `truth_match.partial_s_equal` とテスト（`test_below_counting_bound_is_rank_deficient`, `test_partial_layers`）で確認している。

## 5. 小規模実験の結果（`results/small_tiny.json`, q=257, r=2, κ=n=τ=1, ℓ=2, δ=2, α=9, L=8, 20 シード）

対象ランク（最小 / 中央値 / 最大）

| m | 完全モデル f | 完全モデル s_2 | y のみ f | y のみ s_2 | 構造化で復元できた割合 |
|---:|---|---|---|---|---:|
| 1 | 2/4/4 of 8 | 2/21/21 of 72 | 0/2/2 | 0/18/18 | 0.00 |
| 4 | 5/6/8 | 24/40/72 | 2/4/8 | 18/36/72 | 0.05 |
| 8 | 7/8/8 | 56/72/72 | 6/8/8 | 54/72/72 | 0.55 |
| 16 | 8/8/8 | 72/72/72 | 8/8/8 | 72/72/72 | 1.00 |

- フルランクに達した件数（シード別）：4〜15。
- small-k2（q=7681, n=κ=2, δ=16, L=32, 10 シード）：4〜8 件で復元し、m=8 で全シード復元した。
- 進捗資料（progress-reference.md）と同じパラメータだが、資料の数値を再現したと主張するものではない。シードも実装も独立である。

## 6. 費用見積もり（`estimate` サブコマンド、`results/estimate_*.json`）

| プリセット | L | 構造化解法の下界 r^ℓ | 設計行列 s_ℓ | 掃き出し概算 | 実測 |
|---|---:|---:|---:|---:|---|
| L9-r8-a3 | 2^9 | 64 | 64 列 | 2.3e5 | 0.01 s |
| L12-r16-a3 | 2^12 | 256 | 256 列 | 1.2e7 | 0.5 s |
| L15-r32-a3 | 2^15 | 1024 | 1024 列 | 6.4e8 | 31.3 s |
| L15-r32-a4 | 2^15 | 1024 | 1024 列 | 6.7e8 | 36.4 s |
| L15-r16-k8 | 2^15 | 256 | 2048 列 | 4.5e9 | 未達（強制終了） |
| L15-r8-l4 | 2^15 | 4096 | 4096 列 | 3.5e10 | 未実施 |

- 事前ベンチマークでは、掃き出し時間はおおよそ N^2.7 で増えた（N=512 で 4 s）。これを外挿すると、N=2048 は数分、N=4096 は 30 分以上と見込まれる。
- 同じ L=2^15 でも、(r, ℓ, κ) によって構造化解法に必要なセッション数と計算量は大きく変わる。

## 7. 実行方法

前提：macOS/Linux、uv。Python 3.11 以上（作成時は uv 管理の CPython 3.12.13）。外部依存はない。`--offline` でネットワークを使わずに実行できる。時間制限には SIGALRM を使うため Unix 専用。

```zsh
# テスト（32 件）
uv run --offline python -m unittest discover -s tests -t . -v

# 次元・論文式の照合
uv run --offline python -m cmnw24_recovery.cli dims --preset tiny
# 費用見積もり
uv run --offline python -m cmnw24_recovery.cli estimate --preset L15-r32-a3
# 小規模（密な線形モデルと比較）
uv run --offline python -m cmnw24_recovery.cli small --preset tiny --seeds 20 --out results/small_tiny.json
uv run --offline python -m cmnw24_recovery.cli small --preset small-k2 --seeds 10 --ms 1,2,3,4,5,6,8,12 --out results/small_k2.json
# 大規模（構造化復元のみ。--budget 秒を超えると未達として記録）
uv run --offline python -m cmnw24_recovery.cli scale --preset L15-r32-a3 --budget 540 --out results/scale_L15-r32-a3.json
uv run --offline python -m cmnw24_recovery.cli scale --preset L15-r32-a4 --budget 300 --no-deficient --out results/scale_L15-r32-a4.json
```

個別パラメータも指定できる：`--q-bits 60 --r 32 --ell 2 --log-delta 20` など。

## 8. テスト（テストを先に書いてから実装）

- RED：実装前に実行し、3 モジュールとも `ModuleNotFoundError` になった（`results/red_run.txt`）。観測したのはこの import エラーだけで、個々のテストが期待どおりの理由で失敗することは確認していない。したがって各振る舞いについて RED を実証したとは主張しない。
- GREEN：現在 32 件すべて成功。

| ファイル | 内容（期待値の出どころ） |
|---|---|
| `tests/test_basics.py` | 素数判定、ランク（テスト内の素朴な掃き出しと比較）、gadget 分解（手計算）、Kronecker 積（テスト内の密な実装と比較）、一変数評価（手計算・Horner 法）、次元（論文の式）、Open の次元不整合 |
| `tests/test_protocol.py` | 6 種のパラメータで正直な証明が受理されること、y_0 = s_0、各 y_i・v_i・u・t の改ざんで拒否されること、チャレンジ改ざん（変更後のチャレンジに対する正直な応答と一致する場合だけ受理）、ノルム検査、形式不正、字義どおりの gadget 配置で完全性が崩れること |
| `tests/test_recovery.py` | 合成折り畳み行列と逐次折り畳みの一致、公開情報のみの引数、復元値と正解の一致、r^ℓ−1 件での構造化解法のランク不足（計数下界）、同一チャレンジ反復でのランク不足、改ざんトランスクリプトの除外、一部の層だけが決まる状況、y のみの密モデルのランクが構造化ランク×B に一致すること、完全モデル ≥ y のみモデル |

このほか、メモリ上の変異確認を行った。合成行列を壊すと 10 件、検証を常に受理にすると 26 件の subtest が失敗した（ファイルは変更していない）。

## 9. 未解決点・未検証事項

- L15-r16-k8（κ=8, 設計行列 2048 列）は実行中にプロセスが強制終了され（exit 137）、結果がない。原因（時間制限かメモリか）は特定していない。
- L15-r8-l4（設計行列 4096 列）は見積もりのみで、実行していない。
- 完全線形モデルが構造化解法より少ない件数で f を決める設定が存在するかは、未判定である（小規模の今回のシードでは見られなかった）。
- 非線形条件（桁制約・ノルム）を使った復元の可能性は未検討である。
- 本文の基本方式の結果を Appendix A・Table 4/5 に外挿する根拠はない。Appendix A の別実装と CUDA 実験は `docs/table4-experiment.md` を参照。Fiat–Shamir 版は実装していない。Table 5-inspired CUDA 経路は tiny complete recovery、実寸 pilot、および seed 0 scale trial を記録した。scale trial の単一 exact-K ケースは完了したが、tampered-inclusive の次ケースは中断し、全run gateは未完了である。
- 大規模は各設定 1 シードのみで、必要件数の分布は測っていない。
- 作業中に一度、作業ディレクトリ外の `/tmp/rec_backup.py` に一時ファイルを作ってしまった。すぐに削除し、存在しないことを確認している。

## 10. ファイル一覧

```
README.md                    このファイル
pyproject.toml, uv.lock      uv 用（既定依存なし、optional gpu extra あり）
cmnw24_recovery/field.py     F_q 演算、素数判定、逐次掃き出し
cmnw24_recovery/kron.py      Kronecker 型写像、gadget
cmnw24_recovery/params.py    パラメータ・次元・論文式の照合
cmnw24_recovery/scheme.py    §4 コミットメント、Fig. 6 の証明者・検証者
cmnw24_recovery/recovery.py  公開情報のみからの構造化復元
cmnw24_recovery/oracle.py    小規模用の密な線形モデル（対象ランク）
cmnw24_recovery/cost.py      費用見積もり
cmnw24_recovery/experiments.py 実験の本体とプリセット
cmnw24_recovery/cli.py       CLI
tests/                       unittest（32 件）
results/                     実行結果 JSON と RED 記録
```

参照ファイル（paper-reference.txt, progress-reference.md）と ../CMNW24.pdf は変更していない。
