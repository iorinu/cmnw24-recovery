# MNO26 の hiding 主張に関する理論的ギャップ

対象論文: Varun Maram, Ngoc Khanh Nguyen, George O'Rourke,
"Succinct Lattice-Based Polynomial Commitments with Straight-Line Extractability",
ASIACRYPT 2026, LNCS 17324, pp. 414–444,
DOI `10.1007/978-3-032-45159-0_14`。

手元の資料は chapter PDF（31 ページ、`~/papers/MNO26-chapter.pdf`）と論文集全体
（`~/papers/MNO26.pdf`）。本章は論文集の予稿版であり、full version ではない。

> **この文書の位置づけ**
> - ここでまとめるのは「公開 chapter と主張の間に見える理論的な隙間」であり、
>   MNO26 の主張が誤りであることの証明ではない。
> - full version の具体的な randomized commitment・ZK 証明・パラメータ・
>   検証式は未入手であり、full version の構成に対する反例や攻撃ではない。
> - 実験で確認したのは、chapter の情報から自然に作れる候補モデルに対する
>   条件付きの性質のみである。

## 1. CMNW24 との関係

最初に扱っていた CMNW24（Cini–Malavolta–Nguyen–Wee, CRYPTO 2024）は PCS の
構成であり、CMNW24 §2.1 で "we do not require hiding"（PDF p.4）と明言して hiding を
要求していない。基本方式では最初のメッセージ `y_0` が秘密の一部 `s_0` そのものに
なるため、hiding を主張しない。

MNO26 は CMNW24 の PCS を variant にして multi-round Fischlin transform を適用し、
RSS などの性質を証明する。その過程で、CMNW24 の構成に対する最初の
(honest-verifier) zero-knowledge polynomial evaluation protocol を与え、
abstract / §1.1 では PCS を (statistically) hiding にできると主張する。

したがって位置づけは「CMNW24 が持っていた hiding を改善した」のではなく、
「CMNW24 は hiding を要求していなかったが、MNO26 はその variant に HVZK
evaluation protocol と statistically hiding な PCS の構成を追加すると主張して
いる」である。公開 chapter §4.1 の commitment 自体は CMNW24 の決定的なままで
あり、hiding 化の具体構成は full version に先送りされている。

## 2. 論文の主張と公開 chapter に書かれていること

### 2.1 主張

- Abstract（p.414）は "the first lattice-based hiding polynomial commitment
  scheme which is both succinct and straight-line extractable" と主張する。
- §1.1（p.416）は "We also demonstrate how to make the PCS (statistically)
  hiding, which is a key property towards zk-SNARKs." と述べる。
- §1.1 は、CMNW24 の PCS を variant にし、多ラウンド Fischlin transform と
  組み合わせて "succinct, straight-line extractable, hiding lattice-based
  polynomial commitment scheme" を得たと主張する。

### 2.2 §4.1 の commitment は決定的

公開 chapter の §4.1 "CMNW Commitment Scheme"（pp.432–433 付近）では、
Setup で `params = (L, q, n, r, κ, β)` と `A ← Z_q^{n × r n α}` をサンプルし、
commit は

```
t = (I_κ ⊗ A) · s_0
```

で定義される。`s_l = G^{-1}(f)` から層ごとに `s_{l-1}, ..., s_0` を決定的に
計算する。ランダムな mask や commitment 用の追加乱数はここにはない。

したがって §4.1 の commitment は決定的であり、そのままでは hiding ではない
（二つの異なる短い `f_0, f_1` に対して `t(f_0) = t(f_1)` が高確率で一致しない）。
これは hiding PCS の主張そのものと整合しないため、hiding を実現する別の
randomized commitment が full version にあるはずである。

### 2.3 公開されている randomization の手掛かりは §1.2 の ZK masking のみ

§1.2 "Zero-Knowledge"（pp.418–419 付近）には、評価プロトコルの HVZK の
main idea のスケッチがある。一様な `h ← Z_q^L` を選び、

```
y_l     ← G^{-1}_rand(h)
y_{l-1} ← G^{-1}_rand((I_{r^l κ} ⊗ A) · y_l)
...
y_0     ← G^{-1}_rand((I_{r κ} ⊗ A) · y_1)
w       := (I_κ ⊗ A) · y_0
```

とし、短い challenge `c` に対して `z_j := y_j + c · s_j` を返す。情報漏洩を
防ぐため [BTT22] の generalized rejection sampling を使う、とだけ説明される。

しかし chapter には次が書かれていない:

- `y` や `w` を PCS の commitment 自体へどう組み込むのか（単一ベクトル型か、
  pair 型か、別の仕組みか）。
- `G^{-1}_rand` の離散 Gaussian パラメータ `σ`、rejection sampling の受理率・
  棄却条件、統計的距離を抑えるための smoothing 条件と数値パラメータ。
- §1.2 の HVZK evaluation protocol が PCS の commitment hiding をどのように
  導くのか、あるいは別の randomized commitment が存在するのかの構成・証明。

### 2.4 full version への先送り

公開 chapter には "full version" への参照が少なくとも 3 箇所ある。

- §1.2 の masking の説明: "(see the full version of the paper for more details)"
- §3 の Fischlin transform の後: "in the full version, we also formally prove
  completeness and zero-knowledge of (P_{ni}, V_{ni})"
- §4.3 の Lemma 7 の前: "Due to space constraints, we provide the proofs of
  Lemmas 7 to 11 in the full version of the paper."

そのため、公開 chapter だけでは hiding の構成も安全性証明も検証できない。

## 3. 理論的におかしい点

「hiding が破れそう」というとき、次の 3 つの層を区別する。

1. **§4.1 をそのまま使うと hiding が自明に失敗する**（定義レベル。確認済み）。
   決定的 commitment なので識別容易だが、これは full version の実物への反例ではない。
2. **§1.2 の mask を自然に commitment に流用すると、hiding と binding が両立しない**
   （条件付きモデル。確認済み）。単一ベクトル型は一様 mask で hiding を保つが
   binding が壊れ、ペア型は binding を守る代わりに hiding が壊れる。ここで
   「hiding の破れ」と「binding の破れ」を混同しない。
3. **statistically hiding を成立させる構成・パラメータ条件・証明が未公開**
   （未確認）。そのため full version の hiding が成立するか破れるかは、公開情報
   だけでは判定できない。

### 3.1 PCS の hiding 主張と §4.1 の決定的 commitment の不整合

PCS の hiding は、commitment の分布が異なるメッセージ間で識別不能であることを
要求する。§4.1 の `t = (I_κ ⊗ A) s_0` は決定的であり、この性質を満たさない。
論文は hiding を主張するが、公開 chapter の commitment 定義は hiding ではない。
full version に randomized variant があるとしても、chapter の §4.1 と abstract /
§1.1 の主張を直接つなぐ構成も証明も公開されていない。

### 3.2 §1.2 の masking を自然に commitment へ流用すると hiding と binding が両立しない

chapter の mask `y` を commitment に使う自然な候補は 2 つあるが、どちらも
単純には hiding と binding を両立しない（条件付きモデル）。

1. **単一ベクトル型** `t' = (I_κ ⊗ A)(s_0 + y)`

   - `y` を `Z_q^{|s_0|}` 上一様に取れば、任意の `f_0, f_1` に対して
     `t'(f_0, y)` と `t'(f_1, y + s_0(f_0) - s_0(f_1))` の分布は一致し、
     TV = 0（完全 hiding）になる。
   - しかし任意の `f_0, f_1` に対して
     `y_1 = y_0 + s_0(f_0) - s_0(f_1)` と置くと、
     `(I_κ ⊗ A)(s_0(f_1) + y_1) = (I_κ ⊗ A)(s_0(f_0) + y_0) = t'`
     となり、同じ `t'` に対する二重 opening が作れる。
   - binary gadget（`δ = 2`）では `s_0` の各成分は 0/1 なので
     `||y_1 - y_0||_∞ = ||s_0(f_0) - s_0(f_1)||_∞ ≤ δ - 1 = 1`。
     検証者が mask のノルム上限 `B ≥ 1` を許すなら両 opening が受理され、
     binding が破れる。`B = 0` なら hiding は成立しない。
     この tradeoff は格子仮定ではなく、mask を opening に含める単純な構成の
     代数的性質である。

2. **ペア型** `(t, w) = ((I_κ ⊗ A)s_0, (I_κ ⊗ A)y)`

   - `t` が決定的なので、異なる `f` の `t` を比較すれば識別でき、hiding でない。
   - 単一ベクトル型の shift 攻撃に対しては `t` が一致しないため耐える。

full version が mask を hash / CRS / lossy key などで commitment に bind したり、
BDLOP/MLWE 型の独立な乱数を使ったりすれば、この二者択一を回避できる可能性がある。
しかしその構成は公開 chapter からは決まらず、検証できない。

### 3.3 "statistically hiding" のパラメータ条件と証明が公開されていない

§1.2 の `G^{-1}_rand` は `σ > 0` の離散 Gaussian を `Gy = u` で条件付けた分布と
説明されるが、公開 chapter には `σ` の具体的な条件、`q` や次元との関係、
rejection sampling の棄却確率、統計的距離の上界、full version の ZK 証明がない。
したがって「statistically hiding」がどのパラメータ領域で、どの commitment
分布に対して成立するのかを公開情報から確認できない。

## 4. 現時点の full version 探索状況（2026-12-15）

以下の場所を確認したが、full version の PDF や randomized commitment の詳細は
見つからなかった。

- Springer chapter ページ: 本文 HTML あり。Supplemental information / external
  resource / full version リンクなし。
- ePrint: タイトル検索、著者検索（George O'Rourke、Ngoc Khanh Nguyen、Varun
  Maram）で該当なし。
- 著者ページ: Varun Maram の publications には BibTeX リンクのみ。
  Ngoc Khanh Nguyen の publications に MNO26 の記載なし。George O'Rourke の
  KCL ページにも publication 一覧なし。
- KCL Pure / KCL cryptographers publications: MNO26 なし（APKC 2025 のみ）。
- OpenAlex: `is_oa: False`, `any_repository_has_fulltext: False`。
- Crossref: version of record のみ。Semantic Scholar: DOI 未登録、検索 API は
  429。arXiv: 該当なし。DBLP API / Google Scholar: bot challenge で取得不可。
- ASIACRYPT 2026 は 2026-12-07 から 12-11 に香港で開催され終了済み。講演
  スライドは IACR にあるが、randomized commitment の構成は含まれない。

詳細な探索記録は `docs/mno26-attack-plan.md` §8.3 を参照。

## 5. 条件付き実験で確認したこと

公開 chapter の情報から作った自然な候補モデルに対する確認（full version の
実装ではない）:

- toy パラメータ（`q=7, n=1, r=2, κ=1, τ=1, ℓ=2, δ=2, β=1`）:
  - 単一ベクトル型: 一様 mask で TV=0 だが、shift 攻撃で
    `binding_broken=true`。
  - box mask `[-1,1]`: TV ≈ 0.008230...（完全 hiding ではない）。
  - ペア型: `t_0 ≠ t_1` で hiding せず、shift 攻撃は不成立。
- 仮定パラメータ（`q = 2^61 - 1`, `n=2, r=2, κ=2, τ=1, ℓ=5, δ=2, β=1`,
  `L=256`, `mask_bound=1024`, setup seed 0）:
  - mask の全列挙は行わず、zero mask / random mask の両方で単一ベクトル型の
    shift 攻撃が成立することを確認。
  - 一様 mask の TV=0 は平行移動不変性
    `t'(f_0, y) = t'(f_1, y + s_0(f_0) - s_0(f_1))` を有限 sample で確認。
  - ペア型は hiding せず、shift 攻撃は不成立。

関連ファイル:

- 実装: `cmnw24_recovery/mno26_hiding_variant.py`（toy / `--mode assumed`）
- テスト: `tests/test_mno26_hiding_variant.py`
- 結果: `results/mno26_hiding_variant_v1.json`,
  `results/mno26_hiding_variant_assumed_q2p61m1_v1.json`
- 詳細: `docs/mno26-attack-plan.md` §8.4

## 6. 何が得られれば解決するか

full version の次の情報を入手したら、同じ枠組みで実物を検証できる。

1. randomized commitment の正確な定義（mask の入れ方、commitment の形）。
2. mask 分布（一様か離散 Gaussian か、その `σ`・bound・rejection 条件）と
   具体的なパラメータ。
3. verifier のノルム上限と検証式（mask を hash / CRS / lossy key などで
   bind するかどうか）。
4. hiding（statistically / computationally）と binding の正式な定義と証明。

現時点では、これらが公開されていないため、「理論的におかしい点」を実物に対して
実験で攻撃することはできない。確認できるのは、公開 chapter だけを根拠にした
構成の曖昧さ・自然な候補モデルでの tradeoff・full version への先送り箇所まで
である。
