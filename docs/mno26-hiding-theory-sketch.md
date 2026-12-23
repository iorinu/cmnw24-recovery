# 候補モデルの hiding に関する理論的スケッチ

対象: MNO26 公開 chapter §1.2 の `G^{-1}_rand` を commitment 自体に流用した
**候補モデル**（全層 `G^{-1}_rand` 版）の hiding を、smoothing parameter に基づいて
解析的に見積もる。

> **この文書の位置づけ（重要）**
> - これは **full version の MNO26 の構成・パラメータ・証明ではない**。公開
>   chapter から自然に作れる候補モデル（`docs/randomized-commitment.md`、
>   `docs/mno26-randomized-commitment-answer.md`）に対する理論的スケッチである。
> - これまでの調査（`docs/mno26-hiding-gap.md`、`docs/randomized-commitment.md`）は
>   **数値実験が中心**で、解析的な statistical distance の上界は導いていなかった。
>   本文書はその不足を補う「候補モデル限定の理論的裏付け」であり、§3 の hiding–
>   binding トレードオフ命題のみ厳密、§2 の hiding 上界は明示した仮定の下での
>   **スケッチ**である。
> - 実パラメータでの `η_ε` の具体値、binding・soundness・succinctness との同時
>   成立、MNO 実構成の hiding 証明は本文書の射程外である。

## 0. 記法と前提

- `G ∈ Z_q^{n × nα}`: gadget 行列（`α = ⌈log_δ q⌉`、base δ）。
- `Λ^⊥(G) = { x ∈ Z^{nα} : G x ≡ 0 (mod q) }`: gadget の q-ary 格子。
- syndrome `u` に対するコセット `Λ^⊥_u(G) = { x : G x ≡ u (mod q) }`。
- `G^{-1}_rand(u)`: コセット上の離散 Gaussian `D_{Λ^⊥_u(G), σ}`
  （`ρ_σ(x) = exp(-π‖x‖²/σ²)` に比例、[MP12]）。
- commitment（候補モデル、全層ランダム化）:

  ```
  s_ℓ     ← D_{Λ^⊥_f(G), σ}           (= G^{-1}_rand(f))
  s_{j-1} ← D_{Λ^⊥_{u_j}(G), σ},  u_j := (I ⊗ A) s_j     (j = ℓ, …, 1)
  t       := (I ⊗ A) s_0
  ```

- `M := (I ⊗ A)` を折り畳み写像とする（`A` は Setup の一様ランダム行列）。
- `η_ε(Λ)`: 格子 `Λ` の smoothing parameter（[MR07]）。`σ ≥ η_ε(Λ)` のとき、
  `Λ` を法とした離散 Gaussian の剰余分布が一様から統計距離 ε 以内になる最小の幅。
- 統計距離（全変動距離）を `Δ(·,·)` と書く。

目標は、2 つの短い有効メッセージ `f_0, f_1` に対する commitment の分布
`D_{t|f_0}, D_{t|f_1}` の距離 `Δ(D_{t|f_0}, D_{t|f_1})` を上から抑えること。

## 1. 使う補題（標準的な格子の道具）

### 補題 1（smoothing / regularity, [MR07; GPV08]）

`σ ≥ η_ε(Λ^⊥(G))` ならば、`x ← D_{Z^{nα}, σ}` に対して `G x (mod q)` の分布は
`Z_q^n`（の像）上の一様分布から統計距離 ε 以内。言い換えると、各コセットの
Gaussian 質量 `ρ_σ(Λ^⊥_u(G))` は `u` によらずほぼ等しい。

### 補題 2（折り畳み後の regularity）

`Λ_1 := Λ^⊥(G) ∩ ker_q(M) = { v ∈ Z^{nα} : G v ≡ 0 ∧ M v ≡ 0 (mod q) }` とおく。
次を仮定する。

- **(A1 smoothing)** `σ ≥ η_ε(Λ_1)`。
- **(A2 surjectivity)** `M(Λ^⊥(G))` が法 q で該当空間を張る（`A` が一様ランダム
  なら高確率で成立）。

このとき、任意の syndrome `f` に対し、`s ← D_{Λ^⊥_f(G), σ}` の像 `M s (mod q)` の
分布は、**`f` によらない**固定の一様分布から統計距離 **2ε 以内**。

> 根拠: コセット上の Gaussian を `M` で押し出した分布が一様に近いのは、その写像の
> 核に対応する格子 `Λ_1` が smoothing されているとき（補題 1 を部分格子 `Λ_1` に
> 適用）。(A2) により像が全空間になり、コセットのオフセット `M c_f` が吸収されて
> `f` 依存が消える。したがって `Δ(D_{M s | f_0}, uniform) ≤ 2ε` が `f` によらず成立。

## 2. hiding の statistical distance 上界（スケッチ）

### 命題 1（候補モデルの commitment hiding）

(A1), (A2) の下で、任意の短い有効メッセージ `f_0, f_1` に対して

```
Δ(D_{t|f_0}, D_{t|f_1}) ≤ 4ε.
```

**証明のスケッチ.**
`f` はプロセス全体に **最上層 syndrome としてのみ**入る。`u_{ℓ-1} = M s_ℓ`
（`s_ℓ ← D_{Λ^⊥_f(G),σ}`）を考えると、残りの `s_{ℓ-1}, …, s_0, t` は `u_{ℓ-1}` を
入力とする（`f` に依存しない）確率的チャネル `F` の出力である:
`t = F(u_{ℓ-1})`。

補題 2 より、`b = 0,1` の各々で `Δ(D_{u_{ℓ-1}|f_b}, uniform) ≤ 2ε`。三角不等式で
`Δ(D_{u_{ℓ-1}|f_0}, D_{u_{ℓ-1}|f_1}) ≤ 4ε`。全変動距離はチャネル適用で増えない
（data-processing inequality）ので

```
Δ(D_{t|f_0}, D_{t|f_1}) = Δ(F#D_{u_{ℓ-1}|f_0}, F#D_{u_{ℓ-1}|f_1})
                        ≤ Δ(D_{u_{ℓ-1}|f_0}, D_{u_{ℓ-1}|f_1}) ≤ 4ε.  ∎(sketch)
```

- 定数 4 は補題 1/2 の定式化に依存する（`ε` 対 `2ε` 等）。ここでは [GPV08; MR07]
  の慣用形を採り、`O(ε)` が本質。
- これは `σ ≥ η_ε(Λ_1)` を満たせば commitment が `ε` オーダーで hiding になること、
  すなわち **σ を smoothing parameter 以上に取れば隠れる**ことを示す。実パラメータ
  では `n, q` が大きく `σ ≥ η_ε(Λ_1)` を満たす余地が広いので、この条件自体は
  満たしやすい方向にある。

### 2.1 数値実験との整合

- `toy31`（`q=31, δ=4, ℓ=2`）の exact TV は σ=4 で `8.1e-5`、σ=6 で `3.2e-12`。
  これは `σ` を上げると `ε` が急減する smoothing の挙動と整合する（命題 1 の上界
  `4ε` を実測が大きく下回る）。
- 命題 1 の上界は `u_{ℓ-1}` までの一段の smoothing から来る緩い worst-case で、
  top_only（下位層決定的）にも同じ上界が成立する。実測では all-layer が top_only を
  2〜4 桁下回る（σ=6 で `3.2e-12` 対 `5.2e-4`）。これは **下位各層の再サンプルが
  追加の smoothing を与え、実 TV を worst-case 上界よりはるかに小さくする**ことを
  示唆する。各層ぶんを掛け合わせた、より tight な上界の導出は open。
- σ が小さい（σ=2）と `σ < η_ε(Λ_1)` で `ε` が大きく、実際 all-layer でも TV≈0.71。
  「十分な σ」が必要という実験結果は smoothing 条件 `σ ≥ η_ε(Λ_1)` に対応する。

## 3. hiding–binding トレードオフ（命題・厳密）

ここは代数的に厳密に言える。mask `y` を commitment に素直に入れる 2 つの自然な
候補について（`docs/mno26-hiding-gap.md` §3.2 の整理）。

### 命題 2（単一ベクトル型は hiding するが binding が壊れる）

`t' := M(s_0 + y)`、`y ← Uniform(Z_q^{|s_0|})` とする。

1. **(完全 hiding)** 任意の `f_0, f_1` で `Δ(D_{t'|f_0}, D_{t'|f_1}) = 0`。
   一様分布の平行移動不変性より、`y ↦ y + s_0(f_0) - s_0(f_1)` が全単射で
   `t'(f_0, y) = t'(f_1, y + s_0(f_0) - s_0(f_1))` だから、分布は一致する。
2. **(binding 崩壊)** 同じ写像 `y_1 := y_0 + s_0(f_0) - s_0(f_1)` が
   `M(s_0(f_1) + y_1) = M(s_0(f_0) + y_0) = t'` を与え、同一 `t'` の二重 opening に
   なる。`‖y_1 - y_0‖_∞ = ‖s_0(f_0) - s_0(f_1)‖_∞ ≤ δ - 1`（gadget の各成分は
   `0..δ-1`）。検証者の mask ノルム上限 `B ≥ δ-1` なら両 opening が受理され binding が
   破れる。`B = 0` なら (1) の hiding が成立しない。

→ この二律背反は格子仮定ではなく、**mask を opening にそのまま含める構成の代数的
性質**。δ=2（binary gadget）なら `‖y_1-y_0‖_∞ ≤ 1`。

### 命題 3（ペア型は binding を守るが hiding しない）

`(t, w) := (M s_0, M y)`（`t` は決定的）とする。

1. **(hiding せず)** `t = M s_0` が決定的なので、異なる `f` の `t` を比較すれば
   識別でき、`Δ(D_{t|f_0}, D_{t|f_1})` は一般に大きい（決定的版と同じく最悪 TV=1）。
2. **(shift 攻撃に耐性)** 命題 2 の shift では `t` が一致しないため、単一ベクトル型の
   二重 opening は作れない。

### 系（本質的な困難）

**commitment レベルの hiding（命題 1）と binding を同時に満たすには、mask を単純に
加える・並べるのでは足りず、mask を hash / CRS / lossy key / BDLOP 型の独立乱数などで
bind する別機構が要る。** その具体構成は公開 chapter から決まらず、MNO full version に
先送りされている（`docs/mno26-hiding-gap.md` §2.4, §3.2）。

## 4. まとめと射程

- **言えること（スケッチ/命題）**: 候補モデルの commitment は、
  `σ ≥ η_ε(Λ_1)`（+ 折り畳みの surjectivity）なら `Δ(D_{t|f_0}, D_{t|f_1}) ≤ 4ε` で
  hiding になる（命題 1）。これは smoothing という確立した道具に基づき、数値実験の
  σ 依存とも整合する。hiding–binding の二律背反（命題 2/3）は代数的に厳密。
- **言えないこと**: (i) 実パラメータでの `η_ε(Λ_1)` の具体値と、それを満たす `σ` での
  completeness・binding・MSIS soundness・succinctness の**同時**成立。(ii) all-layer が
  top_only を数桁下回ることの tight な解析的上界。(iii) MNO full version の実構成・
  randomized commitment の hiding 証明。本文書は候補モデルの理論的スケッチであり、
  MNO の主張の証明でも反証でもない。

## 参照

- [MR07] D. Micciancio, O. Regev. "Worst-Case to Average-Case Reductions Based on
  Gaussian Measures." SIAM J. Comput. 37(1), 2007.（smoothing parameter `η_ε`。）
- [GPV08] C. Gentry, C. Peikert, V. Vaikuntanathan. "Trapdoors for Hard Lattices
  and New Cryptographic Constructions." STOC 2008.（preimage sampling と regularity。）
- [MP12] D. Micciancio, C. Peikert. "Trapdoors for Lattices: Simpler, Tighter,
  Faster, Smaller." EUROCRYPT 2012.（gadget `G` と `G^{-1}` の離散 Gaussian。）
- 候補モデルの数値監査: `docs/randomized-commitment.md`,
  `docs/mno26-randomized-commitment-answer.md`,
  `results/randomized_commitment_toy31_v2.json`。
- hiding ギャップと探索記録: `docs/mno26-hiding-gap.md`。
