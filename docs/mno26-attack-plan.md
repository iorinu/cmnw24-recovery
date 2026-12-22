# MNO26 攻撃・監査計画（2026-12-12）

対象論文: Varun Maram, Ngoc Khanh Nguyen, George O'Rourke,
"Succinct Lattice-Based Polynomial Commitments with Straight-Line Extractability",
ASIACRYPT 2026, DOI `10.1007/978-3-032-45159-0_14`。
手元の資料は `~/papers/MNO26-chapter.pdf`（31 ページ）と論文集全体
`~/papers/MNO26.pdf`。本章には MNO26 の RSS/RUR/Fischlin transform と
パラメータの漸近式が含まれる。abstract は statistically hiding PCS を主張する。
chapter §1.2（p.419–420 付近）には ZK/masking のスケッチ（uniform な `h`、
`y_l ← G^{-1}_rand(h)`、`y_j ← G^{-1}_rand((I⊗A)y_{j+1})`、`w = (I⊗A)y_0`、
`z_j = y_j + c·s_j`、[BTT22] の rejection sampling）がある。ただし、
hiding を実現する randomized commitment の具体的な構成・分布・パラメータは
full version にしかない。

> **主張しないこと**
> - 論文の Theorem 4（SIS 帰着）や RUR 定理が誤りであるとは主張しない。
> - MNO26 の論文パラメータ・実用パラメータを破ったとは主張しない。
> - `β_l*` の数値は Big-O の定数を 1 とした**ヒューリスティック**であり、
>   証明された上界でも、論文の具体的なパラメータでもない。
> - MNO26 の ZK、Fischlin transform、full version の randomized commitment は
>   まだ実装・検証していない。chapter の §4.1 は決定的であり、そのままでは
>   hiding でないことを toy で確認した。chapter §1.2 の ZK mask から素直に
>   作れる commitment についても toy で hiding/binding tradeoff を確認したが、
>   これらは full version の hiding variant の反例ではない。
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
   なので、proof から `s_0` が漏れる。toy の実 transform では `t=16` で
   `s_0,s_1,s_2,f` まで復元できた。論文の `t ∈ O(n)` での完全復元は主張しない。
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
| B | Fischlin proof の `t` transcript から witness を復元 | toy の実 `F_m`/`H` で `t=16` の全層復元 | しない（toy、SHA-256 代用、非 ZK base） |
| C | RUR game の toy 反例（同一 challenge・異なる response） | toy で成功 | しない（toy、RUR 全体の反例ではない） |
| D | 右逆元 H のノルム・HNF の頑健性 | random binary challenge の toy survey | しない（toy、random survey） |
| E | §4.1 の決定的 commitment は hiding でない | toy で識別成功・base protocol の漏洩確認 | full version の variant 次第 |
| E2 | §1.2 の mask を自然に commitment へ使うと hiding と binding が両立しない | toy で単一ベクトル型の二重 opening・ペア型の非 hiding を確認 | しない（toy の自然な instantiation、full version は未入手） |
| E3 | §4 の決定的 `G^{-1}` を全層 `G^{-1}_rand` に置換した commitment の hiding と解読 | toy で exact TV・12 対の最適識別・transcript 復元を監査 | しない（toy の自然な候補、full version は未入手） |
| F | パラメータ・prover runtime の監査 | 実装・数値監査済み | しない（式の数値監査、toy） |

優先順位は A1 → A2a → C → E → E2 → A2b → B → A3 → D → F。
A1・A2a・C・E・E2・A2b・A3・D・F・B は toy で実装・監査済み。C は同じ seed の
`run_interactive` を 2 回走らせ、検証者が同じ challenge 列を出した状況で
first message と response を比較する。E は chapter の §4.1 と base protocol を
toy で監査済み。E2 は §1.2 の ZK mask から自然に作れる 2 種類の commitment を
toy で監査し、単一ベクトル型は mask ずらしで binding が破れ、ペア型は `t` が
決定的で hiding でないことを確認した。E3 は §4 の `G^{-1}` を全層
`G^{-1}_rand` に置き換えた候補を toy で監査し、all-layer σ=6 で exact TV
3.15e-12・t のみの最適識別確率 0.5 程度、一方 transcript は β を広げると
witness を復元できることを確認した。full version の hiding variant は未入手
なので保留。B は
chapter Fig. 2 の `F_m` 連鎖と `H` の `0^h_bits` 探索を SHA-256 代用で実装し、
toy の `t=16` で proof から全層を復元した。proof-of-work tree、論文の hash
構成、full version の ZK variant は未実装。A2b は Δ の support を避ける witness を選ぶため、ランダムな正直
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

### 8.3 chapter §1.2 の ZK/masking sketch

chapter §1.2（p.419–420 付近）には full version の詳細を省略したスケッチがある。
証明者は `h ← Z_q^L` を一様に選び、次の chain を作る。

```
y_l ← G^{-1}_rand(h)
y_{l-1} ← G^{-1}_rand((I_{r^l κ} ⊗ A) y_l)
...
y_0 ← G^{-1}_rand((I_{r κ} ⊗ A) y_1)
w := (I_κ ⊗ A) y_0
```

`w` を送り、challenge `c` を受けたら `z_j := y_j + c·s_j` を返す。検証式は
`w + c·t` に対する opening で、[BTT22] の generalized rejection sampling で
witness の漏洩を防ぐ。ここで `t = (I_κ⊗A)s_0` は §4.1 の決定的 commitment の
ままであり、このスケッチは evaluation proof の HVZK を与えるが、commitment
自体を randomized にする構成は書かれていない。

full version の randomized commitment / ZK protocol は未入手である。
ePrint、OpenAlex、Crossref、著者ページ、Google Scholar を確認したが、
full version の PDF は見つからなかった。2026-12-14 に ePrint を
`"Straight-Line Extractability"` と著者名で再検索したが、MNO26 の entry は
見つからなかった（同時期の Maltese, ePrint 2026/2067 は別論文）。Springer の
chapter 本文は取得できたが、内容は手元の 31 ページ chapter と同じで、
hiding variant の構成・パラメータは含まれていない。

2026-12-15 に再確認した範囲では、OpenAlex の chapter DOI は OA でなく
repository copy もない。KCL Pure の George O'Rourke のページは APKC 2025 の
1 件だけで、MNO26 の full version は登録されていない。ePrint の
`author:O'Rourke` は Hachi (2026/156) だけ、`author:Maram` にも MNO26 はない。
Springer の chapter ページは本文 HTML まで取得できたが（pp. 414–444、
First Online 01 December 2026 と表示）、Supplementary information・
external resource・full version へのリンクはなかった。Web 取得した本文も
手元の 31 ページ chapter と同一で、full version の構成は含まれていない。
KCL の暗号グループの publications ページ
（`https://cryptographers.kcl.ac.uk/publications`）にも MNO26 は載っておらず、
O'Rourke の項目は APKC 2025 のみだった。著者ページも確認し、Varun Maram の
publications ページ（`https://varun-maram.github.io/publications/`）の MNO26
項目は BibTeX リンクのみ、Ngoc Khanh Nguyen の publications ページ
（`https://khanhcrypto.github.io/publications/`）には MNO26 の掲載自体がない。
ePrint の `author:"George O'Rourke"` は Hachi 2026/156 の1件のみ、
`author:"Ngoc Khanh Nguyen" AND year:2026` は5件で MNO26 は含まれない。
Crossref は version of record のみ、Semantic Scholar は未登録、arXiv にも
該当なし。以上から 2026-12-15 時点で full version はオンライン非公開と判断する。
関連する APKC 2025 論文 "More Efficient Lattice-Based Zero-Knowledge Proofs
with Straight-Line Extractability" (DOI `10.1145/3709015.3728673`) の PDF は
KCL Pure から取得できた。内容は BDLOP/MLWE ベースの ZK proof system であり、
MNO26 の PCS full version ではない。APKC の commitment は MLWE の下で
computational hiding であり、chapter の `G^{-1}_rand` mask を使う
statistically hiding の構成とは異なる。

ASIACRYPT 2026 の講演スライド
`https://iacr.org/submit/files/slides/2026/asiacrypt/asiacrypt2026/844/844_slides.pptx`
も確認した。スライド 9 は hiding を「commitment `t` が random と識別不能」と
説明し、スライド 19 は ZK evaluation protocol と合わせて「also hiding」と述べる。
ただし、スライドにも randomized commitment の具体的な構成はない。

### 8.4 E2: 自然な mask commitment の hiding/binding tradeoff

実装: `cmnw24_recovery/mno26_hiding_variant.py`。
結果: `results/mno26_hiding_variant_v1.json`。

chapter の mask を commitment の hiding に流用する自然な候補は 2 つある。

1. 単一ベクトル型 `t' = (I⊗A)(s_0 + y)`
2. ペア型 `(t, w) = ((I⊗A)s_0, (I⊗A)y)`

単一ベクトル型では、任意の 2 つの valid message `f_0, f_1` に対して
`y_0 = 0`, `y_1 = s_0(f_0) - s_0(f_1)` と置くと

```
(I⊗A)(s_0(f_1) + y_1) = (I⊗A)s_0(f_0) = t'
```

が成り立つ。canonical opening の `s_0` は δ 進 digit なので
`||y_1||_∞ ≤ δ-1`。検証者が mask のノルム上限 `B ≥ δ-1` を許すなら、
`(f_0, s(f_0), y_0)` と `(f_1, s(f_1), y_1)` の両方が受理され、binding が破れる。
これは格子仮定ではなく、mask を opening に含めてノルム上限だけを課す構成の
性質である。ZK wrapper を付けても、証明者は witness `(s(f_1), y_1)` で正直に
証明できるため、この二重 opening は防げない。hash/CRS/lossy key などで mask を
commitment に bind する追加機構が必要になる。

ペア型は mask ずらし攻撃には耐える（`t` が一致しない）が、`t` が決定的なので
異なる `f` の `t` を攻撃者が計算して比較でき、hiding でない。toy では
`t(0) ≠ t(e_0)` を確認した。

toy (`q=7, n=1, r=2, κ=1, τ=1, ℓ=2, δ=2, β=1`, setup seed 0,
`f_0 = 0`, `f_1 = e_0`, mask bound 1) の結果:

- 一様 mask: TV=0（完全 hiding）。しかし単一ベクトル型の二重 opening は
  `y_0` norm 0、`y_1` norm 1、両方 accepted、`t'` 一致で
  `binding_broken=true`。
- box mask `[-1,1]`: TV=0.008230...（完全 hiding ではない）。二重 opening は
  `binding_broken=true`。
- zero mask: TV=1（完全に識別可能）。mask bound 0 では `y_1` norm 1 が拒否され、
  この攻撃は失敗する。ただし hiding は成立しない。
- ペア型: `t(0) ≠ t(e_0)` で `distinguishing=true`、mask ずらしは
  `t_equal=false`, `open1_accepted=false` で `binding_broken=false`。

全列挙なしの仮定パラメータ確認（`--mode assumed`、結果
`results/mno26_hiding_variant_assumed_q2p61m1_v1.json`）も行った。パラメータは
実験用の仮定値であり、full version の実際の値ではない:
`q = 2^61 - 1 = 2305843009213693951`, `n=2`, `r=2`, `κ=2`, `τ=1`, `ℓ=5`,
`δ=2`, `β=1`（`α=61`, `L=256`, `s_0` 長 488）。setup seed 0、mask bound 1024、
CPU（Python 3.11.15）、実行時間約 0.20 秒。mask の全列挙は行っていない。
- 単一ベクトル型 shift 攻撃: zero mask でも、乱数 mask（各成分 [-512,512]）でも
  `y_0`/`y_1` norm は 0/1 または 512/512、`δ_norm=1`、`t'` 一致、両 opening
  受理で `binding_broken=true`。
- 一様 mask の TV=0: mask 分布の平行移動不変性
  `t'(f_0,y) = t'(f_1, y + s_0(f_0) - s_0(f_1))` を 8 個の乱数 sample で確認
  （全列挙による厳密 TV 計算は不可能なため、構造的な平行移動不変性で記録）。
- ペア型: `t_0 ≠ t_1` で hiding せず、shift 攻撃は `binding_broken=false`。
- 制約: これは仮定パラメータでの自然な単一ベクトル型/ペア型モデルの確認であり、
  full version の構成・パラメータ・mask分布（例: Gaussian σ）・検証式を仮定した
  ものではない。full version が mask を hash/CRS/lossy key で bind する場合は
  攻撃の適用範囲が変わる。パラメータの大小は結論を変えず、本質的な不明点は
  full version の構成である。

限界:
- これは chapter の mask から素直に作れる toy モデルであり、full version の
  randomized commitment そのものではない。
- full version が mask を hash/CRS/lossy key などで bind している場合、
  単一ベクトル型の攻撃はそのまま適用できない。
- TV は toy の全列挙で厳密に計算したが、パラメータは論文の値ではない。
- ペア型の非 hiding は chapter の一様 `A` と決定的 `t` に依存する。lossy `A` を
  使う variant では再検討が必要。

現時点で言えるのは

- chapter の §4.1 をそのまま使う限り hiding ではない、
- base protocol は `s_0` を平文で送る、
- §1.2 の mask をそのまま commitment に使うと、単一ベクトル型は binding、
  ペア型は hiding が壊れる、
- full version は `t` をランダム化する別構成を持つ可能性があるが、その分布・
  パラメータは公開 chapter からは決められない、

まで。MNO26 が主張する statistically hiding PCS 全体の反例ではない。
full version の randomized commitment の分布・パラメータを入手したら、
同じ hiding game をその variant に適用する。

### 8.5 §1.2 mask chain transcript の toy 候補監査

実装: `cmnw24_recovery/mno26_zk_mask.py`。
テスト: `tests/test_mno26_zk_mask.py`。
結果: `results/mno26_zk_mask_toy31_v1.json`。
詳細: `docs/mno26-zk-mask.md`。

公開 chapter §1.2 の mask chain を、commitment ではなく evaluation transcript に
対して toy の候補モデルとして実装した。challenge はスカラー bit `c∈{0,1}`、
応答 `z_j = y_j + c s_j` は明示送信、rejection sampling は比較用の単純な
norm-bound abort `max |z_j| ≤ B` のみで、[BTT22] の generalized rejection
sampling ではない。検証式は `(I⊗A)z_0 = w + c t`、`G z_j = (I⊗A)z_{j+1}`。

- `q=31, n=1, r=2, κ=1, τ=1, ℓ=2, δ=4, β=1`、setup seed 0、
  `message_seed=0` の `f=[27,12,24,28,13,1,8,30]`。
- `c=0,1` の honest transcript と、witness を使わない simulator transcript は
  両方ともこの toy 検証式で受理された。
- `c=0` は simulator と同じ分布なので TV=0（control）。
- `c=1` の全 transcript Monte Carlo TV（train=500, test=1000, seed 0、
  simulator と honest の分類器）:
  - σ=4: TV `1.000`、σ=6: `0.975 ± 0.005`、σ=8: `0.903 ± 0.010`。
  - 最上位層 block 0（`s_2` の block は `[3,2,1]`）の box 内 exact TV は
    σ=4 `0.75514`、σ=6 `0.56506`、σ=8 `0.44202`（box mass は約 1）。
- `B=σ` の単純な norm-bound abort でも leak は減らなかった
  （σ=4: TV `1.000`、σ=6: `0.976 ± 0.005`、σ=8: `0.898 ± 0.010`）。
  一方で honest と simulator の受理率は大きく異なり、σ=4 で `0.090` 対
  `0.840`、σ=8 で `0.452` 対 `0.726` だった。単純な abort は分布を揃えず、
  非対称な受理率自体が追加の漏洩になる。
- これは [BTT22] を実装した検証ではなく、公開 chapter の式(2)から作った toy
  候補モデルの監査である。full version の opening proof による `z_j` の
  簡潔化、厳密な rejection sampling、パラメータ、HVZK 証明は未確認である。
- `h` は sketch では送らない。もし `h` を公開し、`z_ℓ` を漏らす base protocol
  と組み合わせると `G z_ℓ - h = c f` で `c=1` のとき `f` が直接漏れる。
- commitment hiding の §8.4 とは別問題。§1.2 の masking は opening transcript
  側の候補であり、`t` 自体の分布は変えない。

非 toy への拡張として、gadget 剰余類を Gram–Schmidt 基底で列挙する
`cmnw24_recovery/coset_gaussian.py` を追加し、基本方式 `L9-r8-a3`
（q≈2^60, L=512）と環方式 `mid-d32`（q≈2^60, d=32, L=24）で sampled 監査を
行った。実装は `cmnw24_recovery/mno26_zk_mask_sampled.py`、
`cmnw24_ring/mno26_zk_mask_sampled.py`、結果は
`results/mno26_zk_mask_non_toy_L9_v1.json` と
`results/mno26_zk_mask_non_toy_ring_mid_d32_v1.json`（norm-bound `B=2σ` 版は
`..._norm2_v1.json` の2ファイル）。非 toy では exact 密度/TV を計算していない。
`c=0,1` の honest/simulator 関係式はすべて受理され、`c=1` では honest の生の
層平均が simulator より約 0.5δ 正にずれた（基本方式の層平均 honest
`[438257.56, 522889.88, 550817.64]` 対 simulator ほぼ0、環方式は
`[497391.43, 517306.07]` 対ほぼ0）。`B=2σ` の単純 abort では honest の試行数が
simulator より増えたが、少数 sessions の観測であり確率推定ではない。環方式の
2層 chain は MNO26 §1.2 の直接の同型ではなく環 commitment 向けの候補モデルで、
[BTT22]・full version・exact TV は未実装/未確認のままである。

### 8.6 `[BTT22]` generalized rejection + FSwA + compressed proof の toy 候補

実装: `cmnw24_recovery/mno26_zk_fs.py`。
テスト: `tests/test_mno26_zk_fs.py`。
結果: `results/mno26_zk_fs_tiny0_v3.json`、
`results/mno26_zk_fs_tiny_alpha1_v3.json`。
詳細: `docs/mno26-zk-mask.md` の「BTT22 generalized rejection + FSwA toy 候補」節。

§8.5 の explicit `z_j`・単純 norm-bound abort の toy に対し、公開 chapter
§1.2 の式(2)から作れる次の toy 候補を追加した:

- `btt22_accept_probability_from_y` / `_layers`: `[BTT22]` Lemma 6 と同じ形の
  受理確率 `min(1, ρ_σ(z)/(M·ρ_σ(y)))`（`z = y + shift`）。`M` は helper
  `btt22_M_from_alpha` の式を用意したが、論文パラメータの導出ではない。
- `sample_masked_chain_btt22`: 式(2)の mask chain に上の受理確率を適用。
  `mode="bottom"` は `z_0` のみ、`mode="all"` は全層。
- `fs_abort_prove_linear` / `fs_abort_verify_linear`: `(I⊗A)z = t'` の短い
  preimage の知識を Fiat–Shamir-with-aborts で示す toy。proof は `(W,u)`。
- `compressed_prove` / `compressed_verify` / `compressed_simulate`:
  proof は `(w,W,u)`。`c=H(stmt,w)`、`t'=w+ct`、`c'=H(t',W)` を再計算し、
  `(I⊗A)u = W + c' t'` を確認する。`z_j` は送らず、監査用にのみ proof dict の
  `z_layers_audit_only` へ残す。`ProgrammableOracle` で witness なし simulator
  を実行する。
- `exact_block_acceptance_tv`: 1 block の shifted-coset Gaussian に対する
  lift truncation 付き exact TV（coset 正規化 `sampler.totals` を含む）。
- `decoding_audit` / `decoding_f_audit`: `t` から短い `s_0` / `f` を toy 列挙で
  復号する診断。

結果（`seed=0, a_seed=0, message_seed=0`、sessions=300、
`σ_outer=10, σ_inner=100, M_outer=10, M_inner=2`、decoding norm bound=15）:

- `tiny0`（`q=7, n=1, r=2, κ=1, τ=1, ℓ=0, δ=8, α=1, L=2`）:
  全 300 proof と simulator が受理。compressed proof bits 平均 19.55、
  explicit z bits 11（ℓ=0 では `w,W,u` の overhead の方が大きい）。
  1 block exact TV は `M=1,2,10,25,100` でそれぞれ
  `0.2466, 0.1398, 0.1120, 0.0587, 0.0012`、受理率は
  `0.3800, 0.3045, 0.0883, 0.0374, 0.0100`。decoding は決定的 `f` 全列挙が
  7 候補、randomized `t` の `f` posterior も 7 候補（top 0.1436、true 0.1427）、
  短い `s_0` 候補は 138 個（top 0.0678、true 0.041）。toy では `t` から一意
  復号できないが、full version の解読困難性の証明ではない。
- `tiny_alpha1`（同 `q=7` で `ℓ=2, δ=8, α=1, L=8`）:
  全 proof と simulator が受理。compressed bits 平均 19.61、explicit z bits 61、
  比 3.11。exact block は layer 0 と layer 2 の 1 block で `tiny0` と同じ値。
  決定的 `f` 全列挙は `q^L=5,764,801` が上限超過で未実行、短い `s_0` 候補は
  137 個（top 0.0700、true 0.0199、randomized 0.0103）。
- honest vs simulator の feature TV（300 標本、permutation 50 回の帰無分布付き）:
  `tiny0` f0 は observed 0.417 対 null mean 0.419（p=0.588）、f1 は 0.417 対
  0.429（p=0.706）。`tiny_alpha1` は f0 0.420 対 0.421（p=0.549）、f1 0.440 対
  0.420（p=0.176）。有限標本の帰無分布程度で、TV の小ささを証明するものではない。
- 制約: challenge は scalar bit（Fiat–Shamir soundness は 1 bit のみ、並列反復
  なし）、`M_outer/M_inner` は toy 調整値、inner proof は `z_0` の preimage
  知識のみで全層 chain・CMNW24 compressed opening proof ではない、exact TV は
  1 block かつ lift truncation 付き、feature TV は Monte Carlo、乱数は
  `random.Random` で暗号用ではない。full version の ZK/HVZK 証明の検証ではない。

### 8.7 `G^{-1}_rand` commitment 候補の hiding と直接解読

実装: `cmnw24_recovery/randomized_commitment.py`。
テスト: `tests/test_randomized_commitment.py`。
結果: `results/randomized_commitment_toy31_v2.json`、
`results/randomized_commitment_toy31_binding_v2.json`。
詳細: `docs/randomized-commitment.md`。

chapter §1.2 の `G^{-1}_rand` を commitment 自体に流用し、top 層だけ
（`top_only`）または全層（`all`）の `G^{-1}` を `G^{-1}_rand` に置き換える toy
候補を監査した。パラメータは `q=31, n=1, r=2, κ=1, τ=1, ℓ=2, δ=4, β=1`、
`f_0=0`、12 対の `f_1`（unit 8 + random 4）、sessions 32。

- exact TV（`f_1=e_0`）: all-layer σ=4 で 8.14e-5、σ=5 で 2.59e-8、σ=6 で
  3.15e-12、σ=8 で浮動小数点 0。σ=4〜6 では非ゼロ。
- 12 対の最大 exact TV: all-layer σ=4 で 1.18e-4、σ=6 で 1.04e-11、
  top_only σ=4 で 4.88e-2、σ=6 で 3.32e-3。決定的 baseline は TV=1。
- t のみを見る等確率 2 メッセージ仮説の最適 Bayes 成功確率 `(1+TV)/2`:
  all-layer σ=4 主対 0.500041、σ=6 0.500000000002、決定的 baseline 1.0。
  「t から隠れたメッセージを解読できるか」への toy の直接の答えは、all-layer
  ではほぼランダム推測並みという観測で、実パラメータの証明ではない。
- transcript 復元: all-layer/top_only とも、`β` を広げると 32/32 受理で
  `f`・全層 `s` を復元。元の `β0=1` では 0/32 受理。`y_0=s_0` と折り畳み層を
  送る base protocol の漏洩は commitment の hiding とは別問題である。
- binding 継承（`randomized_commitment_toy31_binding_v2.json`）: base canonical
  collision 2 opening は `β_used=3` で受理され、shift 攻撃の混合 witness は
  拒否された（`shift_attack_blocked=true`）。これは toy の base collision の
  継承で、hiding 化が新たに作った衝突ではない。

限界: 1 つの toy パラメータ・12 対・n=1 の観測、exact TV は ±12σ の裾打ち切り、
最適識別は 2 仮説 Bayes の理論値、full version の commitment 構成・パラメータ・
統計的距離の証明ではない。`β` を広げないと randomized opening は受理されず、
広げることは元のノルム関係や binding/MSIS の前提を変える。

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

実装:
- `cmnw24_recovery/mno26_fischlin_leak.py`: 独立 challenge モデル（比較用）
- `cmnw24_recovery/mno26_fischlin_transform.py`: chapter Fig. 2 の `F_m`/`H` を toy 実装

結果:
- `results/mno26_fischlin_leak_v1.json`
- `results/mno26_fischlin_transform_v2.json`（v1 は fingerprint を真の witness から
  取っていた初期版。v2 は復元した `s_j` と `f` から取得する）

### 10.1 独立 challenge モデル（比較用）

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

このモデルの限界:
- `C_i` は独立一様に生成した。実際の transform は `F_m` の出力を使う。
- proof-of-work tree と final proof の検証を実装していない。
- 同じ witness の決定的 commitment なので、全 transcript で `y_0` が一致する。
- full version の randomized/ZK variant では `s_0` がマスクされ得る。

### 10.2 chapter Fig. 2 の実 transform

`mno26_fischlin_transform.py` では、chapter Fig. 2 の非対話化を toy で実装した。

- `F_m` は公開 statement、先行する prover message、先行 challenge、index prefix
  `(j_1, ..., j_m)` を入力とし、`C_m ∈ {0,1}^{rκ×κ}` を返す。
- `H` が `0^h_bits` になるまで、証明者は challenge index を辞書順に進める。
- final proof は `t` 個の受理済み transcript と各 `j_i` を含む。
- verifier は各 transcript の `F_m` 連鎖、base protocol の受理、`H=0^h_bits` を検査する。
- 復元器には proof の transcript だけを渡し、真の witness は復元後に runner で比較する。

toy: `q=67,108,859, n=1, r=2, κ=1, τ=1, ℓ=2, δ=2, β=1`、
`t=16`, `k=[64,64]`, `h_bits=8`, seed `20261213`。`F_m` と `H` は
domain-separated SHA-256 で置き換えた。`H=0^8` は探索を軽くする toy 選択で、
論文の出力長・難易度ではない。

結果（`results/mno26_fischlin_transform_v2.json`）:

- proof valid、`tries_total=4447`
- `status=full_witness_recovered`、`recovered_layers=[0,1,2]`
- `s_1` rank 104/104、`s_2` rank 208/208
- `public_relation_holds=true`、`truth_check.full_witness_matches_truth=true`
- 復元 witness の `f_sha256=c684f0…ccce9`、`s_sha256=a3393b…6717d`

つまり、実際の `F_m` 連鎖と `H` 探索を通した valid proof から、
非 ZK base protocol の `s_0` 漏洩を起点に全層と `f` を復元できた。

限界:
- `F_m`/`H` は SHA-256 の toy 代用で、ROM の厳密実装でも論文の hash 構成でもない。
- `H=0^h_bits` のビット数、`t`、`k_m`、q、パラメータは論文の値ではない。
- proof-of-work tree は実装していない。index は単純な辞書順で進める。
- 対象は chapter の非 ZK base protocol。full version の ZK/masking variant は未実装。
- 復元成功は toy の rank に依存し、暗号学的成功確率の評価ではない。

## 11. 残る作業

1. **E/E2/E3: full version の hiding variant と §1.2 mask transcript**。
   chapter §4.1 の決定的 commitment が hiding でないことは、一般的な決定的
   commitment の議論と v2 の再現性監査で確認済み。§1.2 の ZK mask から自然に
   作れる単一ベクトル型は mask ずらしで binding が破れ、ペア型は `t` が決定的で
   hiding でないことを toy で確認した（§8.4）。§1.2 の mask chain 自体を
   explicit `z_j`・単純 norm-bound abort の toy 候補にすると、`c=1` の全
   transcript TV は σ=4〜8 で約 0.90〜1.00、σ=8 でも 0.90 で大きく漏れ、
   `B=σ` の abort は leak を減らさず受理率だけ非対称にした（§8.5）。
   ただし非 toy の基本方式 `L9-r8-a3` と環方式 `mid-d32` では、exact 密度/TV を
   計算せず sampled 監査だけを行い、`c=1` の honest 層平均のずれと `B=2σ`
   abort の試行数増を観測した（§8.5）。full version の randomized commitment、
   [BTT22] と同じ形の受理確率・FSwA・`z_j` を送らない toy proof は
   `mno26_zk_fs.py` に実装した（§8.6）。ただし challenge は 1-bit scalar、
   `M` は toy 調整値、inner proof は `z_0` の preimage 知識のみで、CMNW24
   compressed opening proof そのものではない。full version の [BTT22] パラメータ、
   opening proof との結合、ZK protocol は未入手・未実装であり、full version の
   統計的 hiding 主張はまだ検証・反証していない。
   また §4 の `G^{-1}` を全層 `G^{-1}_rand` に置き換えた commitment 候補を toy で
   監査し、all-layer σ=6 で exact TV 3.15e-12、t のみの最適識別 0.5 程度、
   transcript 復元は β 拡大で可能という結果を得た（§8.7）。ただし full version の
   randomized commitment 構成とパラメータは未入手である。
2. **B の残り**: Fig. 2 の `F_m`/`H` を SHA-256 代用で実装し、toy の `t=16` で
   valid proof からの全層復元を確認済み。proof-of-work tree、論文の hash 構成、
   論文パラメータ、full version の ZK variant は未実装。
3. **実験ハーネスの seed 漏洩**: 公開結果 JSON の seed から instance/session を
   再生成する監査を実装し、L9/L12 で witness の一致を確認した。CUDA 側は
   `rng` メタデータの静的監査のみで、GPU 再実行はしていない。
4. **論文パラメータの主張**: `β_l*` の定数、`t` の定数、q の具体的選択が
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

uv run --offline python -m cmnw24_recovery.mno26_hiding_variant \
  --out results/mno26_hiding_variant_v1.json

uv run --offline python -m cmnw24_recovery.mno26_zk_mask \
  --preset toy31 --sigmas 4,6,8 --c-values 0,1 --norm-factors 1.0 \
  --samples-train 500 --samples-test 1000 --seed 0 \
  --block-index 0 --exact-bound-factor 3.0 \
  --out results/mno26_zk_mask_toy31_v1.json

uv run --offline python -m cmnw24_recovery.mno26_zk_mask_sampled \
  --preset L9-r8-a3 --sigma-factors 1.0 --sessions 2 \
  --out results/mno26_zk_mask_non_toy_L9_v1.json

uv run --offline python -m cmnw24_ring.mno26_zk_mask_sampled \
  --preset mid-d32 --sigma-factors 1.0 --sessions 2 \
  --out results/mno26_zk_mask_non_toy_ring_mid_d32_v1.json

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

uv run --offline python -m cmnw24_recovery.mno26_fischlin_transform \
  --preset toy_r2_k1_l2 --t 16 --k 64 --h-bits 8 --seed 20261213 \
  --out results/mno26_fischlin_transform_v2.json

uv run --offline python -m cmnw24_recovery.harness_leak_audit \
  --source results/scale_L9-r8-a3.json \
  --out results/harness_seed_replay_v1.json

uv run --offline python -m cmnw24_recovery.harness_leak_audit \
  --source results/scale_L12-r16-a3.json \
  --out results/harness_seed_replay_L12_v1.json

uv run --offline python -m unittest \
  tests.test_mno26_audit tests.test_mno26_eval_collision \
  tests.test_mno26_hiding tests.test_mno26_hiding_variant \
  tests.test_mno26_zk_mask \
  tests.test_mno26_nonzero_collision \
  tests.test_mno26_rss_extract tests.test_mno26_hnf_robustness \
  tests.test_mno26_runtime_audit tests.test_mno26_fischlin_leak \
  tests.test_mno26_fischlin_transform \
  tests.test_harness_leak_audit -v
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
- B: chapter Fig. 2 の `F_m`/`H` を SHA-256 代用で実装し、toy の `t=16` で
  valid proof から `s_0,s_1,s_2,f` を全復元した。公開関係と真の witness に一致。
  独立 challenge モデルでも `t=1` で `s_0` だけ、`t=5` で `s_1` まで、`t=16` で
  `s_2` まで復元できた。`t ≥ r^ℓ` は必要条件だが十分ではなく、この toy では
  rank のため `t=16` が必要だった。proof-of-work tree、論文の hash 構成、
  論文パラメータ、full version の ZK variant は未実装で、論文の `t ∈ O(n)` での
  完全復元は主張しない。
- E: chapter の §4.1 commitment は決定的で、toy の hiding game で advantage 1 の
  識別ができる。v2 では zero と 16 個の unit vector の commitment が 17 個とも
  異なることを確認した。一般に、決定的 commitment で `t(f_0) ≠ t(f_1)` なら
  その時点で hiding は成立しない。base protocol の first message は `y_0 = s_0` を
  漏らす。ただし full version の randomized hiding variant は未入手で、その反例
  ではない。
- E2: chapter §1.2 の mask から自然に作れる commitment を toy で監査した。
  単一ベクトル型 `t' = (I⊗A)(s_0+y)` は一様 mask で TV=0 の完全 hiding に
  なるが、`y_1 = s_0(f_0) - s_0(f_1)` の mask ずらしで同じ `t'` に対する
  二重 opening が成立する（δ=2, mask bound 1 で両方 accepted）。ペア型
   `(t,w)` はこの攻撃に耐えるが、`t` が決定的なので `t(0) ≠ t(e_0)` で
   hiding でない。full version の構成は未入手で、この tradeoff が
   full version に当てはまるかは不明。
- E3: §4 commitment の `G^{-1}` を全層 `G^{-1}_rand` に置き換えた toy 候補は、
  `q=31, ℓ=2, δ=4` で exact TV が σ=4 で 8.14e-5、σ=6 で 3.15e-12、12 対の
  最大も σ=4 で 1.18e-4、σ=6 で 1.04e-11。t のみの最適 2 メッセージ識別成功
  確率は σ=6 で 0.5 程度、決定的 baseline は TV=1・成功確率 1。一方 base
  protocol transcript は β を広げると全 32/32 受理で witness を復元でき、元の
  β0=1 では 0/32。top_only は σ=4 の最大 TV 4.88e-2 で all-layer より大きい。
  これは toy の自然な候補であり、full version の randomized commitment の
  検証ではなく、統計的距離の解析的な証明でもない。
- §1.2 mask transcript: §1.2 の mask chain を explicit `z_j` 送信・scalar bit
   challenge・単純 norm-bound abort の toy 候補として実装した。`c=0` は
   simulator と同じ分布で TV=0 だが、`c=1` の全 transcript TV は σ=4 で 1.000、
   σ=6 で 0.975、σ=8 で 0.903 と大きく漏れた。最上位 1 block の exact TV も
   σ=8 で 0.442。`B=σ` の abort は leak を減らさず、honest/simulator の受理率を
   非対称にした。非 toy の基本方式 `L9-r8-a3` と環方式 `mid-d32` でも sampled
   監査を行い、`c=1` の honest 層平均の約 0.5δ のずれと `B=2σ` abort の試行数増を
   観測したが、exact TV は計算していない（§8.5）。これは [BTT22] の実装でも
   full version の ZK/HVZK・opening proof の反例でもない。
- §1.2 [BTT22]/FSwA toy: 上記の単純 abort 候補に対し、[BTT22] Lemma 6 と同じ形の
  受理確率 `min(1, ρ(z)/(Mρ(y)))`、scalar challenge の FSwA、`z_j` を送らず
  `(w,W,u)` を送る compressed proof 候補を実装した。`tiny0` 300 sessions では
  全 proof と simulator が受理され、1 block exact TV は `M=10` で 0.1120、
  `M=100` で 0.0012。`tiny_alpha1`（ℓ=2）では compressed 19.61 bits 対
  explicit 61 bits（比 3.11）。honest vs simulator の feature TV は 300 標本の
  permutation 帰無分布と同程度だった（§8.6）。ただし challenge は 1-bit scalar
  で Fiat–Shamir soundness は弱く、`M` は toy 調整値、inner proof は `z_0` の
  preimage 知識のみで CMNW24 compressed opening proof ではない。toy の decoding
  では randomized `t` から `f` 候補 7 個（top 0.1436）で一意復号できなかったが、
  これは full version の安全性証明ではない。
- H: 実験結果 JSON の公開 seed から instance と全 session を再生成し、L9/L12 で
  復元 witness と全層の一致を確認した。これは実験ハーネスの漏洩で、CMNW24/MNO26
  の暗号学的 hiding の破りではない。CUDA 側は `rng` メタデータの静的監査のみ。
- 論文パラメータの破り、RUR 全体の反例、full version の statistically hiding PCS
  の破りはまだ主張しない。実 transform の復元も toy の非 ZK base protocol に限る。

## 14. 実験ハーネスの seed 漏洩監査

実装: `cmnw24_recovery/harness_leak_audit.py`。
結果: `results/harness_seed_replay_v1.json`、
`results/harness_seed_replay_L12_v1.json`。

これは MNO26 のプロトコル攻撃ではなく、実験結果 JSON と公開コードだけで
witness を再生成できるかという、実験ハーネス側の漏洩監査である。

`cmnw24_recovery/experiments.py` の `run_scale` は、instance 生成と全 session の
challenge 生成に同じ `random.Random(seed)` を使い、結果 JSON に `seed` と
`sessions` を記録する。監査は結果 JSON の `params`、`seed`、`sessions` だけから
instance と session を作り直し、`recover` に source transcript を渡さずに復元する。
`recover` に seed は渡していない。

| 結果 JSON | preset | sessions | 復元状態 | layers | truth | 判定 |
|---|---|---:|---|---|---|---|
| `results/scale_L9-r8-a3.json` | L9-r8-a3 | 128 | recovered | 一致 | 一致 | `replayed_public_seed_to_witness` |
| `results/scale_L12-r16-a3.json` | L12-r16-a3 | 320 | recovered | 一致 | 一致 | `replayed_public_seed_to_witness` |

CUDA 結果 JSON は `rng.instance_seed`、`rng.session_seed_rule`、
`rng.projection` を公開する。`instance_seed == seed` と
`session_seed = seed + 1 + session_index` を静的に確認した。GPU kernel は
再実行しておらず、CuPy/CUDA の packed challenge を再計算したわけではない。

限界:
- 結果 JSON は再現性のために seed を公開しており、秘密として設計されていない。
- これは実験ハーネスの漏洩で、CMNW24/MNO26 の暗号学的 hiding の破りではない。
- seed は `random.Random` / NumPy PCG64 の再現性を利用したもので、暗号学的乱数ではない。
- L15 と CUDA 実行の全規模 replay はしていない。
