# MNO26 攻撃・監査計画（2026-12-12）

対象論文: Varun Maram, Ngoc Khanh Nguyen, George O'Rourke,
"Succinct Lattice-Based Polynomial Commitments with Straight-Line Extractability",
ASIACRYPT 2026, DOI `10.1007/978-3-032-45159-0_14`。
手元の資料は `~/papers/MNO26-chapter.pdf`（31 ページ）と論文集全体
`~/papers/MNO26.pdf`。本章には MNO26 の RSS/RUR/Fischlin transform と
パラメータの漸近式が含まれる。abstract は statistically hiding PCS を主張するが、
hiding を実現する randomized commitment と ZK protocol の詳細は
「full version」にしかない。

> **主張しないこと**
> - 論文の Theorem 4（SIS 帰着）や RUR 定理が誤りであるとは主張しない。
> - MNO26 の論文パラメータ・実用パラメータを破ったとは主張しない。
> - `β_l*` の数値は Big-O の定数を 1 とした**ヒューリスティック**であり、
>   証明された上界でも、論文の具体的なパラメータでもない。
> - MNO26 の ZK、Fischlin transform、full version の randomized commitment は
>   まだ実装・検証していない。chapter の §4.1 は決定的であり、そのままでは
>   hiding でないことを toy で確認したが、full version の hiding variant の
>   反例ではない。
> - toy の $t=0$ 反例は commitment binding の反例であり、MNO26 の
>   knowledge soundness 全体の反例ではない。

## 1. なぜ MNO26 を見るか

MNO26 は §4.1 で CMNW24 の Setup/Commit/Open をそのまま再利用する。
したがって、既存の `cmnw24_recovery/kernel_attack.py` のゼロコミットメント型
binding 反例は、少なくとも MNO26 の commitment 部分に適用できる。既存実験は
`n=1`、`r=32`、`κ=1`、`ℓ=2`、`δ=2`、`β=1` の toy で、`q` は
2,000,003 から 67,108,859 まで。これは論文パラメータではない。

MNO26 で新しく見るべき点は次の 4 つ。

1. **RSS 抽出器**: 5r 個の binary challenge と整数右逆元 H で witness を抽出する。
   抽出 witness のノルム上限が `β_l* = 2^{O(l(rκ)^4 log(rκ))} β0`。
2. **RUR**: 同じ challenge に対する 2 つの response から witness を取り出す。
3. **Fischlin transform**: 1 つの proof が `t` 個の transcript を含む。
   非 ZK の base protocol では各 transcript の最初のメッセージが `y_0 = s_0`
   なので、proof から `s_0` が漏れる。toy では `t=1` で `s_0` だけが復元でき、
   `t=16` で全層が復元できた。論文の `t ∈ O(n)` での完全復元は主張しない。
4. **ZK/hiding**: abstract は statistically hiding PCS を主張する。
   しかし §4.1 の commitment は決定的で、そのままでは hiding ではない。
   full version で randomized commitment と ZK protocol が追加されるはずだが、
   手元の chapter では確認できない。

## 2. 攻撃仮説と優先度

| ID | 仮説 | 現状 | 論文パラメータへの主張 |
|---|---|---|---|
| A1 | `β_l*` が `q` や検証者の SIS ノルムより遥かに大きい | 実装・数値監査済み | しない（緩和の定量化） |
| A2a | 同じ `t`・同じ評価点・同じ `u` を開く 2 opening | toy で成功 | しない（toy、評価点を攻撃者が選ぶモデル） |
| A2b | 非ゼロ `t` に短い `Δ` を足して same-`u` collision | toy で成功（witness 選択） | しない（toy、witness 選択モデル） |
| A3 | RSS 抽出器の toy 実装で `β_l*` の実際のノルムを測る | HNF・抽出式を toy で実装（合成 witness） | しない（合成データ、toy） |
| B | Fischlin proof の `t` transcript から witness を復元 | toy で `s_0` 漏洩・限定的な完全復元 | しない（toy、独立 transcript モデル） |
| C | RUR game の toy 反例（同一 challenge・異なる response） | toy で成功 | しない（toy、RUR 全体の反例ではない） |
| D | 右逆元 H のノルム・HNF の頑健性 | random binary challenge の toy survey | しない（toy、random survey） |
| E | §4.1 の決定的 commitment は hiding でない | toy で識別成功・base protocol の漏洩確認 | full version の variant 次第 |
| F | パラメータ・prover runtime の監査 | 実装・数値監査済み | しない（式の数値監査、toy） |

優先順位は A1 → A2a → C → E → A2b → B → A3 → D → F。
A1・A2a・C・E・A2b・A3・D・F・B は toy で実装・監査済み。C は同じ seed の
`run_interactive` を 2 回走らせ、検証者が同じ challenge 列を出した状況で
first message と response を比較する。E は chapter の §4.1 と base protocol を
toy で監査済み。full version の hiding variant は未入手なので保留。B は
chapter §3 の transcript 構造だけを独立 challenge でモデル化した toy 監査で、
実際の Fiat-Shamir `F_m` と proof-of-work tree、full version の ZK variant は
未実装。A2b は Δ の support を避ける witness を選ぶため、ランダムな正直
witness 一般への攻撃ではない。A3 は HNF 右逆元と抽出式を実装したが、次層
witness は合成データであり、実際の CWSS tree からの抽出ではない。D は
random binary challenge の HNF 右逆元 survey で、最悪ケース構成ではない。
F は §5.3 の式と演算数の数値監査で、Fischlin proof 全体や実測ベンチマーク
ではない。

## 3. A1: 緩和ノルム `β_l*` の数値監査

実装: `cmnw24_recovery/mno26_audit.py`。
結果: `results/mno26_norm_audit_v1.json`。

計算式:

```
m = r n α,  α = ⌈log_δ q⌉
λ1(Λ) ≤ sqrt(m) · q^{n/m} = sqrt(m) · 2^{1/r}   （q ≤ 2^α）
β_l* ≈ 2^{ℓ · (log2(5rκ) + (5rκ)^4 log2(5rκ))} · β0
RUR の SIS ノルム = 2^{ℓ+1} β0
```

`(5rκ)^4 log2(5rκ)` は Lemma 13 の `m = 5rκ` に対する H の係数サイズ
`2^{O(m^4 log m)}` を、定数 1 で置いたもの。`5rκ` の線形因子も各層に足している。

| preset | q | n | r | κ | ℓ | log2 q | log2 β_l* | log2 λ1 上界 | q ≤ β_l* | q ≤ SIS ノルム |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|---|
| toy_q2000003 | 2,000,003 | 1 | 32 | 1 | 2 | 20.93 | 9.60e9 | 4.73 | yes | no |
| toy_q67108859 | 67,108,859 | 1 | 32 | 1 | 2 | 26.00 | 9.60e9 | 4.88 | yes | no |
| illustrative_64bit_n8 | 2^64 近傍 | 8 | 8 | 8 | 3 | 64.00 | 2.62e11 | 6.13 | yes | no |
| illustrative_64bit_r32_k4 | 2^64 近傍 | 4 | 32 | 4 | 2 | 64.00 | 3.13e12 | 6.53 | yes | no |

（`illustrative_*` は論文 Table 1 の値ではなく、`q ≈ 2^64` で式の挙動を見るための
例。`log2 β_l*` は H の定数を 1 としたヒューリスティック。定数を 0.25〜2 に
変えると、toy では `2.40e9`〜`1.92e10`、n8 では `6.54e10`〜`5.24e11` になる。
感度は JSON の `sensitivity` に保存した。）

### 3.1 読み方

- **`q e_i` は緩和関係の自明な解**である。`A(q e_i) = q A e_i = 0 mod q` なので
  kernel に入り、`‖q e_i‖∞ = q ≤ β_l*` なら緩和関係のノルム条件も満たす。
  しかし `G(q e_i) = q G(e_i) = 0 mod q` なので、`f = 0` と区別できない。
  **binding 反例ではない**。この区別を JSON の
  `q_e_i_is_binding_collision: false` に明示した。
- **RUR の SIS ノルム `2^{ℓ+1}β0` と `β_l*` は別物**。表の `q ≤ SIS ノルム` は
  RUR 定理が仮定する短い SIS 解のノルムとの比較で、すべて no。つまり
  `q e_i` は RUR の SIS 解としては短くない。
- **Minkowski 上界は `β0` 以下ではない**。toy では `λ1 ≤ 2^4.7` 程度で、
  `β0 = 1` より大きい。短い kernel ベクトルの存在は言えるが、`β0` 以下の
  opening 差分の存在は言えない。
- それでも **`β_l*` と検証者のノルムの差は非常に大きい**。抽出された witness の
  ノルムは `q` よりも遥かに大きく、RUR の SIS ノルムとは `10^9`〜`10^12` ビット
  規模で乖離する。これは「抽出 witness は短くない」という定量的な懸念であり、
  直ちに binding 破りではない。論文の RUR 定理がどのノルムで何を保証するかを
  full version の定義と照合する必要がある。

## 4. A2a: 同じ評価点・同じ評価値の 2 opening

実装: `cmnw24_recovery/mno26_eval_collision.py`。
結果: `results/mno26_same_u_eval_q67108859_n1_v1.json`。
入力 Δ は既存の
`results/binding_mno26_kernel_q67108859_n1_v1.json` の `claim.delta`
（ノルム 1、探索 trials は同ファイルの `search.trials`）。新しい探索はしていない。

`n=κ=τ=1` では `evaluate` は普通の多項式評価になる。差の多項式
`F'(x) = f_1(x) - f_0(x)` の根を有限体上で求め、その点を評価点にする。
q = 67,108,859 の Δ では

```
roots = [5183510, 56353942, 62849794]
```

が得られた。最初の根 `z = 5183510` を使うと、`t = 0`、`u_0 = u_1 = 0` で、
2 つの opening がどちらも受理される。

```
status: same_u_both_accepted
point: 5183510
u: [[0], [0]]
same_u: true
f_distinct_mod_q: true
judge.binding_broken: true
judge.open_check: [true, true]
judge.independent_check_ok: [true, true]
accepted: [true, true]
```

q=7 の回帰テストでも、Δ = `[-1,0,1,0,-1,0]`、差の多項式 `3 + 5x`、
根 `z=5` で同じ結果になる（`tests/test_mno26_eval_collision.py`）。

### 4.1 限界

- これは **toy の $t=0$ ゼロコミットメント攻撃の延長**。同じ `t` を開く 2 opening が
  既に存在するため、evaluation binding の破れは commitment binding の破れに
  従属する。単独の evaluation binding 反例ではない。
- **評価点を攻撃者が選べるモデル**である。MNO26 の PC では検証者が commit 後に
  `z` を選ぶので、この攻撃をそのまま適用できない。根の個数は 3 個 / q なので、
  検証者が一様に `z` を選ぶと成功率は約 `3/q`。
- したがって「same-`u` の構成が toy で可能」という構成的な結果であり、
  論文パラメータの evaluation binding を破った主張ではない。

### 4.2 C: RUR toy event

同じ根 `z = 5183510` では、部分評価 `v_0` も 0 になる。したがって 2 つの
opening の **first message が完全に一致**する。同じ `eval_seed` から
`random.Random` を作り直して `run_interactive` を 2 回走らせると、検証者の
challenge 列も一致する。結果:

```
same_first_message: true
same_challenges: true
responses_differ: true
rur_event: true
accepted: [true, true]
```

これは「同じ first message・同じ challenge 列に対して、異なる final response が
両方受理される」toy のイベントである。q=7 の回帰テストでは first message と
challenge は一致するが、最終 response まで一致してしまうため `rur_event` は
false になる（`tests/test_mno26_eval_collision.py`）。q=67M では `f_1` の
degree が高く、最終 response が異なる。

限界:

- これも **toy の `t=0` ゼロコミットメント攻撃の帰結**であり、MNO26 の
  RUR 定理全体の反例ではない。同じ `t` を開く 2 opening が存在する状況を
  再利用している。
- MNO26 の ZK/Fischlin wrapper を通した RUR game は実装していない。
  したがって論文の RUR 定義を満たすかは、full version の game 定義との照合が必要。
- challenge 列を同一にしたのは実験上の構成であり、現実の verifier が同じ
  challenge を出す確率を主張するものではない。

## 5. A2b: 非ゼロ `t` への短い Δ 追加

実装: `cmnw24_recovery/mno26_nonzero_collision.py`。
結果: `results/mno26_nonzero_collision_q67108859_n1_v2.json`。
v1 は same-`u` を確認する前の記録で、v2 が最終結果。

既存の Δ を正直な opening の最上層 `s_ℓ` に足す。`A Δ = 0` なので
下位層と `t` は変わらず、`f' = f + GΔ` が同じ `t` の別 opening になる。
same-`u` は差 `f' - f = GΔ` の評価多項式の根で確認する。この差は Δ だけで
決まるため、既存の A2a と同じ根 `[5183510, 56353942, 62849794]` を使える。

q=67,108,859、`n=κ=τ=1`、`r=32`、`ℓ=2`、`β0=1` の結果:

- `t = 53623612`（非ゼロ）
- `s_ℓ` の Δ support 上の値を 0 にした witness を使用
- `top_norm_before = 1`、`top_norm_after = 1`、`support_overlap = 0`
- 差の根 `z = 5183510` で `u0 = u1 = 8297770`
- 両 opening が `open_check` と独立 checker で受理
- `judge_binding` は `binding_broken=true, reason=distinct_f_both_open`
- SIS 検査は `layer_j=2, delta_norm=1, bound_2beta=2, kernel_ok=true, G_differs=true`

一方、ランダムな正直 `f` では 8 回中 0 回成功した。`s_ℓ` と Δ の support が
257〜290 座標で重なり、`s_ℓ + Δ` のノルムが 2 になって `β0=1` を超える。
つまり最終層のノルム検査は、ランダム witness に対する現実的な障害である。
今回の成功は「Δ の support 上で `s_ℓ` を 0 にできる witness を選ぶ」モデルに
依存する。ランダムな正直 witness 一般への攻撃や、論文パラメータへの攻撃ではない。

## 6. A3: RSS 抽出式と HNF 右逆元の toy 監査

実装: `cmnw24_recovery/mno26_rss_extract.py`。
結果: `results/mno26_rss_toy_v1.json`。

5r 個の binary challenge を横に並べた `C = [C_1 | ... | C_{5r}]` を作り、
HNF で整数右逆元 `H`（`5rκ × rκ`、`C H = I`）を計算する。次に Lemma 14 の
`s_j = (H ⊗ I_{r^j n α}) · [s_{j-1,1}; ...; s_{j-1,5r}]` を toy で実行し、
各層のノルム増幅を測る。次層 witness は各層のノルム上限で一様ランダムに
生成した合成データであり、実際の transcript から抽出したものではない。

結果（`β0 = 1`、5 trial の最大）:

| preset | `r,κ,ℓ` | `max |H|` | H bits | 実測 `log2` ノルム（層 1..ℓ） | heuristic `log2 β_l*` |
|---|---|---|---|---|---|
| `toy_r2_k1_l2` | 2,1,2 | 1 | 1 | 1.000, 2.000 | 33,222.603, 66,445.206 |
| `toy_r2_k1_l3` | 2,1,3 | 1 | 1 | 1.000, 2.000, 3.000 | 33,222.603, 66,445.206, 99,667.809 |
| `toy_r4_k2_l2` | 4,2,2 | 10 | 4 | 3.459, 6.687 | 13,624,141.245, 27,248,282.490 |

toy では H の係数が 1〜10、抽出ノルムも数ビット程度に収まり、A1 の
Big-O ヒューリスティック（数万〜数千万ビット）より遥かに小さい。
これは **ヒューリスティックが toy では非常に緩い**ことを示す。一方で、
H の最悪ケース係数は Lemma 13 の `2^{O(m^4 log m)}` まで大きくなり得るため、
「論文パラメータでも小さい」ことの根拠にはならない。実 transcript からの
抽出、CWSS tree の構成、RSS の成功確率は未検証である。

## 7. D: HNF 右逆元の toy survey

実装: `cmnw24_recovery/mno26_hnf_robustness.py`。
結果: `results/mno26_hnf_robustness_v1.json`。

`n = rκ` を 2〜16 に変え、random binary challenge `C ∈ {0,1}^{n×5n}` に対して
HNF 右逆元 `H` を計算した。各 `n` で 10 seed を試し、`C H = I` を満たすか、
`max |H_ij|` のビット長、右逆元が見つからない割合を記録した。

| `n` | `m=5n` | 成功率 | 最大 bits | 中央値 bits | Lemma 13 の naive `log2` |
|---|---|---|---|---|---|
| 2 | 10 | 10/10 | 1 | 1 | 43,219 |
| 4 | 20 | 10/10 | 2 | 1 | 851,508 |
| 6 | 30 | 10/10 | 3 | 2 | 4,784,581 |
| 8 | 40 | 10/10 | 5 | 3.5 | 16,184,136 |
| 10 | 50 | 10/10 | 9 | 4 | 41,524,101 |
| 12 | 60 | 10/10 | 15 | 8 | 89,513,302 |
| 16 | 80 | 10/10 | 48 | 28 | 299,906,175 |

random challenge では 10/10 で右逆元が見つかり、H の係数ビット長は `n` とともに
増えた。`n=16` では最大 48 bits、中央値 28 bits で、Lemma 13 の
`2^{O(m^4 log m)}` の naive 比較値（約 3×10^8 bits）より遥かに小さい。
ただし seed 依存の分散が大きく、この survey は最悪ケースを構成していない。
右逆元を持たない行列（例: `[[2,0],[0,1]]`）を `None` として拒否する回帰テストは
`tests/test_mno26_hnf_robustness.py` にある。失敗確率の推定や、論文パラメータでの
H ノルムの評価ではない。

## 8. E: hiding 監査

実装: `cmnw24_recovery/mno26_hiding.py`。
結果: `results/mno26_hiding_audit_q67108859_n1_v1.json`、
`results/mno26_hiding_audit_q67108859_n1_v2.json`（determinism_audit 追加）。

### 8.1 chapter の §4.1 commitment は決定的

MNO26 の abstract は statistically hiding PCS を主張している。一方、chapter で
具体的に定義されている §4.1 の commitment は

```
t = (I_κ ⊗ A) · s_0
```

で、乱数を含まない。同じ `f` には常に同じ `t` が付く。したがって、この実装を
そのまま hiding PCS として使うと、次の単純な識別者が advantage 1 で勝つ。

1. 攻撃者は `f_0 = 0` と `f_1 = e_0` を選ぶ（どちらも valid）。
2. challenger は `b ← {0,1}` を選び、`t_b = Commit(f_b)` を返す。
3. 攻撃者は `t = t_0` なら `b=0`、そうでなければ `b=1` と出力する。

q=67,108,859、`n=1, r=32, κ=1, ℓ=2` の toy では `t_0 = [0]`、
`t_1 = [62089604]` で、2 回とも正解する（`advantage = 1.0`）。これは
「commitment が決定的である」ことの直接の帰結であり、格子仮定を破るものではない。

v2 では `determinism_audit` を追加し、zero と 16 個の unit vector の
commitment を列挙した。`commit_repeatable = true`、`distinct_commitments = 17`、
`zero_collisions = []` で、異なる valid message が異なる `t` を持つことを確認した。
一般に、決定的な commitment で `t(f_0) ≠ t(f_1)` となる valid な `f_0, f_1` が
存在すれば、`t` を見る識別者は advantage 1 で勝つ。したがって §4.1 の
commitment は、そのままでは hiding PCS になり得ない。これは格子仮定の破りではなく、
構成の性質から直ちに従う。full version が `s_l` や `t` をランダム化している場合、
この議論はその variant には適用されない。

### 8.2 base protocol の first message 漏洩

`run_session` の最初のメッセージは `y_0 = s_0` である。toy では
`y_0 == s_0`、`recovered_s0 == y_0`、transcript は受理された。これは
MNO26 が ZK 化する前の base interactive protocol の漏洩であり、
chapter の ZK/masking variant の反例ではない。

### 8.3 full version の hiding variant

full version の randomized commitment / ZK protocol は未入手である。
ePrint、OpenAlex、Crossref、著者ページ、Google Scholar を確認したが、
full version の PDF は見つからなかった。Springer の chapter 本文は取得できたが、
内容は手元の 31 ページ chapter と同じで、hiding variant の構成・パラメータは
含まれていない。

ASIACRYPT 2026 の講演スライド
`https://iacr.org/submit/files/slides/2026/asiacrypt/asiacrypt2026/844/844_slides.pptx`
も確認した。スライド 9 は hiding を「commitment `t` が random と識別不能」と
説明し、スライド 19 は ZK evaluation protocol と合わせて「also hiding」と述べる。
ただし、スライドにも randomized commitment の具体的な構成はない。

現時点で言えるのは

- chapter の §4.1 をそのまま使う限り hiding ではない、
- base protocol は `s_0` を平文で送る、
- full version は `t` をランダム化する別構成を持つ可能性があるが、その分布・
  パラメータは公開 chapter からは決められない、

まで。MNO26 が主張する statistically hiding PCS 全体の反例ではない。
full version の randomized commitment の分布・パラメータを入手したら、
同じ hiding game をその variant に適用する。

## 9. F: proof size・prover/verifier 演算数の監査

実装: `cmnw24_recovery/mno26_runtime_audit.py`。
結果: `results/mno26_runtime_audit_v1.json`。

`β_l*` は §5.3 の proof size 式に直接現れない。論文の漸近選択
`q = poly(β_l*)` を通して `log q` と `α = ceil(log_δ q)` に効き、
proof size と commit/検証の演算数に影響する。ここでは実装式に数値を入れ、
実際の q と、q のビット長をヒューリスティック `log2 β_l*` に置いた
仮想ケースを比較した。論文の Table 1 は漸近選択であり、以下の
`toy_*` と `illustrative_*` は論文パラメータではない。

### 9.1 実際の q でのサイズと演算数

`proof bits` は §5.3 の base protocol の式、`ops` は行列・ベクトル演算の
要素数概算。`L` は `r^{ℓ+1}κnτ`。

| preset | L | log2 L | q bits | α | proof bits | proof/L | commit ops/L | session ops/L | verify ops/L |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| toy_r2_k1_l2 | 8 | 3 | 26 | 26 | 312 | 39.0 | 45.5 | 57.5 | 20.0 |
| toy_r2_k1_l10 | 2,048 | 11 | 26 | 26 | 3,432 | 1.676 | 51.975 | 125.389 | 0.289 |
| toy_r4_k2_l2 | 128 | 7 | 26 | 26 | 2,496 | 19.5 | 34.125 | 44.25 | 5.0 |
| toy_r8_k4_l2 | 2,048 | 11 | 26 | 26 | 14,976 | 7.313 | 29.656 | 37.625 | 1.25 |
| illustrative_64bit_n8_r8_k8_l3 | 262,144 | 18 | 64 | 64 | 1,310,720 | 5.0 | 585.0 | 90.141 | 4.006 |
| illustrative_64bit_n4_r32_k4_l2 | 524,288 | 19 | 64 | 64 | 786,432 | 1.5 | 264.25 | 73.031 | 0.752 |

読み方:

- `r=2, κ=1, ℓ=2 → 10` で `L` は 8 → 2,048（256 倍）だが、proof は
  312 → 3,432 bits（約 11 倍）にしか増えない。`proof/L` は 39 → 1.676 bits に
  下がり、proof size が `L` に対して polylog 的であることと整合する。
- commit の `A` 適用は `L` に対してほぼ線形で、ops/L は 45〜52 程度で安定する。
  session ops/L は `ℓ` とともに増える（57.5 → 125.4）。部分評価を毎ラウンド
  やり直す実装のためで、proof size の polylog 性とは別のコストである。
- `illustrative_*` は `n=8` の `n^2` 因子により commit ops/L が 585 まで上がる。
  パラメータ `n` が prover コストに強く効くことが分かる。
- `proof bits` は §5.3 の式をそのまま使うため、`β_y(i)=1` の層
  （特に `i=0`）を `ceil(log2 1)=0` bit と数える。符号付き要素の実際の
  エンコード長ではなく、絶対値は過小評価である。ここではスケーリングの
  比較にだけ使う。
- これは base protocol の proof であり、Fischlin transform 後の
  `t` 個の transcript を含む NIZK proof 全体ではない。

### 9.2 q を `β_l*` 程度にした場合の感度

A1 のヒューリスティック `log2 β_l*` を q のビット長に置くと、§5.3 の式は
次のようになる。`q = poly(β_l*)` の定数を 1 と読んだ仮想計算であり、
論文の具体的な選択でも、証明された上界でもない。

| preset | log2 β_l* | q bits 仮想 | α 仮想 | proof bits | proof/L | 実 q からの増加 |
|---|---:|---:|---:|---:|---:|---:|
| toy_r2_k1_l2 | 66,445.206 | 66,445 | 66,446 | 797,352 | 99,669 | 2,555.6x |
| toy_r4_k2_l2 | 27,248,282.490 | 27,248,282 | 27,248,283 | 2,615,835,168 | 20,436,212 | 1,048,010.9x |
| toy_r8_k4_l2 | 9,596,997,607.175 | 9,596,997,607 | 9,596,997,608 | 5,527,870,622,208 | 2,699,155,577 | 3.69e8 x |
| illustrative_64bit_n8_r8_k8_l3 | 261,785,222,245.704 | 261,785,222,245 | 261,785,222,246 | 5,361,361,351,598,080 | 20,451,970,488 | 4.09e9 x |

A1 のヒューリスティックをそのまま q の選択に使うと、toy の proof は
数千倍から数億倍に膨らむ。実際の toy の `q = 67,108,859` は
`log2 β_l*` より遥かに小さいため、この toy は `q = poly(β_l*)` の
漸近レジームを再現していない。F の実測 proof size はその前提を満たさない
参考値である。論文の漸近選択と toy の数値を混同しないこと。

### 9.3 小さい toy の実測 wall-clock

| preset | commit | 1 session | verify |
|---|---:|---:|---|
| toy_r2_k1_l2 | 約 0.06 ms | 約 0.07 ms | accepted |
| toy_r2_k1_l10 | 約 13.7 ms | 約 9.9 ms | accepted |
| illustrative_64bit_n8_r8_k8_l3 | 約 12.1 s | 約 2.0 s | accepted |
| illustrative_64bit_n4_r32_k4_l2 | 約 12.1 s | 約 2.3 s | accepted |

1 回だけの wall-clock で、ベンチマークではない。Python の整数演算と
リスト実装に依存し、CPU・メモリ・最適化を含む性能比較には使えない。

### 9.4 限界

- proof size は §5.3 の base protocol の式で、Fischlin transform の
  `t` 個の transcript を含む NIZK proof ではない。`t ∈ O(n)` の増幅は未計上。
- proof bits はノルム上界の log をそのまま使う論文式の再現で、
  `β_y(i)=1` の層を 0 bit と数える。実際の符号付きエンコード長ではない。
- ops は行列・ベクトル演算だけで、gadget 逆変換、乱数生成、ハッシュ、
  ノルム検査、メモリ、定数倍を含まない。
- `β_l*` の値は Big-O の定数を 1 としたヒューリスティックで、証明された
  上界ではない。q の仮想ケースは感度分析であり、論文パラメータの破りではない。
- 実測時間は小さい toy の 1 回だけで、スケーリングや実装性能を主張しない。

## 10. B: Fischlin proof の transcript leak 監査

実装: `cmnw24_recovery/mno26_fischlin_leak.py`。
結果: `results/mno26_fischlin_leak_v1.json`。

chapter §3 の transform は、base protocol の `t` 個の受理済み transcript を
final proof に含む。§5.3 では `t ∈ O(n)`。base protocol は ZK ではないので、
各 transcript の最初の prover message `y_0 = s_0` から `s_0` が読める。
ここでは実際の `F_m` や proof-of-work tree は作らず、同じ statement/witness の
受理済み transcript を独立な challenge で `t` 個生成し、`y_0, ..., y_ℓ` から
公開情報だけで `s_j` を逐次復元できるか測った。

toy: `q=67,108,859, n=1, r=2, κ=1, τ=1, ℓ=2, δ=2, β=1`。
`L=8`, `α=26`, `|y_i|=52`, `|s_0|=52`, `|s_1|=104`, `|s_2|=208`。
復元は `y_j` の `t` 本の線形方程式を mod q で解き、各層の方程式を
公開 challenge で再検査する。真の witness との比較は runner だけで行う。

| t | 復元できた層 | s1 rank | s2 rank | 状態 |
|---:|---|---:|---:|---|
| 1 | s0 | 0/104 | 0/208 | s0_leak_only |
| 5 | s0,s1 | 104/104 | 156/208 | partial_recovery |
| 16 | s0,s1,s2 | 104/104 | 208/208 | full_witness_recovered |

`t=16` では復元した全層から `f = G(s_2)` を作り、`open_check` と `evaluate` が
受理され、真の witness とも一致した。一方、`t=5` は次元だけの必要条件
`t ≥ r^ℓ = 4` を満たすが、challenge 行列の rank が足りず `s_2` は復元できなかった。
完全復元に必要な `t ≥ r^ℓ` は必要条件で、十分条件ではない。

論文の漸近選択は `t ∈ O(n)`、`r^ℓ = L/(rκn)`（τ=1）。toy の `n=1` では
`t=O(1)` に対して `r^ℓ=4`、実際の rank は `t=16` 必要だった。したがって
論文パラメータで `t` 個の transcript から全 witness が復元できるとは
主張しない。base protocol の `s_0` 漏洩と、その後の線形復元が多数の
transcript を要することを示した toy 監査である。

限界:
- `C_i` は独立一様に生成した。実際の transform は `F_m` の出力で、
  proof-of-work tree と final proof の検証を実装していない。
- 同じ witness の決定的 commitment なので、全 transcript で `y_0` が一致する。
  full version の randomized/ZK variant では `s_0` がマスクされ得る。
- `t ∈ O(n)` の定数、論文パラメータ、`F_m` の具体的な出力分布は未検証。
- 復元の成功は toy の rank に依存し、暗号学的な成功確率の評価ではない。

## 11. 残る作業

1. **E: full version の hiding variant**。chapter §4.1 の決定的 commitment が
   hiding でないことは、一般的な決定的 commitment の議論と v2 の再現性監査で
   確認済み。randomized commitment と ZK protocol は未入手なので、full version の
   統計的 hiding 主張はまだ検証・反証していない。
2. **B の実 transform**: `F_m`、proof-of-work tree、final proof の検証を実装し、
   実際の challenge 分布で rank と必要 `t` を測る。現状は独立 transcript モデル。
3. **論文パラメータの主張**: `β_l*` の定数、`t` の定数、q の具体的選択が
   未公開なので、論文パラメータでの binding/hiding/Fischlin 復元は主張しない。

## 12. 再現コマンド

```bash
uv run --offline python -m cmnw24_recovery.mno26_audit \
  --preset all --out results/mno26_norm_audit_v1.json

uv run --offline python -m cmnw24_recovery.mno26_eval_collision \
  --source-result results/binding_mno26_kernel_q67108859_n1_v1.json \
  --out results/mno26_same_u_eval_q67108859_n1_v1.json

uv run --offline python -m cmnw24_recovery.mno26_hiding \
  --out results/mno26_hiding_audit_q67108859_n1_v1.json

uv run --offline python -m cmnw24_recovery.mno26_hiding \
  --out results/mno26_hiding_audit_q67108859_n1_v2.json

uv run --offline python -m cmnw24_recovery.mno26_nonzero_collision \
  --source-result results/binding_mno26_kernel_q67108859_n1_v1.json \
  --out results/mno26_nonzero_collision_q67108859_n1_v2.json

uv run --offline python -m cmnw24_recovery.mno26_rss_extract \
  --out results/mno26_rss_toy_v1.json

uv run --offline python -m cmnw24_recovery.mno26_hnf_robustness \
  --out results/mno26_hnf_robustness_v1.json

uv run --offline python -m cmnw24_recovery.mno26_runtime_audit \
  --out results/mno26_runtime_audit_v1.json

uv run --offline python -m cmnw24_recovery.mno26_fischlin_leak \
  --preset toy_r2_k1_l2 --t-values 1,5,16 \
  --out results/mno26_fischlin_leak_v1.json

uv run --offline python -m unittest \
  tests.test_mno26_audit tests.test_mno26_eval_collision \
  tests.test_mno26_hiding tests.test_mno26_nonzero_collision \
  tests.test_mno26_rss_extract tests.test_mno26_hnf_robustness \
  tests.test_mno26_runtime_audit tests.test_mno26_fischlin_leak -v
```

`mno26_eval_collision` は既存結果の Δ を読むだけで、新しい kernel 探索は行わない。
q=67M の Δ の探索条件は source result の `search` と `run_info` に記録されている。

## 13. 現時点の結論

- A1: `β_l*` のヒューリスティックは `q` より遥かに大きく、RUR の SIS ノルムとは
  桁違いに離れる。これは緩和の定量的な懸念であり、binding 破りではない。
- A2a: toy の `t=0` で、同じ `t`・同じ評価点・同じ `u` を開く 2 opening が
  実際に受理される。ただし評価点を攻撃者が選ぶモデルで、論文パラメータの
  主張ではない。
- A2b: 非ゼロ `t=53623612` に対して、Δ の support を避けた witness を使い、
  同じ評価点 `z=5183510`・同じ `u=8297770` で 2 つの opening が受理される toy の
  same-`u` collision を確認した。ただしランダムな正直 witness ではノルム検査
  （`β0=1`）が障害になり、8 回中 0 回だった。witness 選択モデルに依存する。
- A3: toy の random binary challenge に対して HNF 右逆元を実際に計算し、
  Lemma 14 の抽出式でノルム増幅を測った。H は 1〜10、抽出ノルムは数ビットで、
  A1 の Big-O ヒューリスティックより遥かに小さい。ただし次層 witness は合成で、
  実際の transcript / CWSS tree からの抽出ではなく、論文パラメータの安全性や
  β_l* の妥当性を評価したものではない。
- D: random binary challenge の HNF 右逆元を `n=2..16` で survey した。
  10/10 で右逆元が見つかり、H の係数ビット長は `n=2` の 1 bit から
  `n=16` の最大 48 bits まで増えた。Lemma 13 の naive 上界より遥かに小さいが、
  最悪ケース構成ではなく、失敗確率の推定でもない。
- C: 同じ根では first message と challenge 列も一致し、異なる final response が
  両方受理される toy の RUR event が観測できる。これも `t=0` の binding 反例に
  従属し、MNO26 の RUR 定理全体の反例ではない。
- F: §5.3 の proof size 式と commit/session/verify の演算数を数値監査した。
  toy では `L` を 256 倍にしても proof/L は 39 → 1.676 bits に下がり、
  polylog 的だった。一方、q のビット長を A1 の `β_l*` ヒューリスティックに
  合わせると proof は 2.5×10^3〜4.1×10^9 倍に膨らむ。これは `q=poly(β_l*)`
  のコストを示す仮想計算で、論文パラメータの破りではない。実測は小さい toy の
  1 回だけで、Fischlin proof 全体やベンチマークではない。
- B: chapter §3 の `t` transcript 構造を独立 challenge でモデル化した。toy では
  `t=1` で `s_0` だけ、`t=5` で `s_1` まで、`t=16` で `s_2` まで復元でき、
  公開関係と真の witness に一致した。`t ≥ r^ℓ` は必要条件だが十分ではなく、
  この toy では rank のため `t=16` が必要だった。論文の `t ∈ O(n)` での
  完全復元は主張しない。
- E: chapter の §4.1 commitment は決定的で、toy の hiding game で advantage 1 の
  識別ができる。v2 では zero と 16 個の unit vector の commitment が 17 個とも
  異なることを確認した。一般に、決定的 commitment で `t(f_0) ≠ t(f_1)` なら
  その時点で hiding は成立しない。base protocol の first message は `y_0 = s_0` を
  漏らす。ただし full version の randomized hiding variant は未入手で、その反例
  ではない。
- 論文パラメータの破り、RUR 全体の反例、実際の Fiat-Shamir/Fischlin proof からの
  witness 復元、full version の statistically hiding PCS の破りはまだ主張しない。
