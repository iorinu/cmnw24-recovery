# 格子コミットメントの binding 攻撃プレイブック（CMNW24 中心）

この文書は、CMNW24（Cini–Malavolta–Nguyen–Wee, CRYPTO 2024, ePrint 2024/281）のような
格子ベースのコミットメント／多項式コミットメントに対して、binding を理論・実装の両面から
調べるための手順をまとめたものである。新しい攻撃の成功を主張する文書ではない。
「どこを見れば破れそうか」「どの検査を通過すれば binding を主張できるか」を再現可能な形で残す。

## 0. 用語を混同しない

| 概念 | 何を破るか | CMNW24 での主な根拠 |
|---|---|---|
| commitment binding | 同じ commitment `C` に対し、異なるメッセージ `f ≠ f'` の valid opening を 2 つ出す | 基本方式は `SIS`、環方式は relaxed binding（Lemma 6） |
| relaxed binding | slack `c` 付きの 2 つの opening（`f ≠ f'`）を出す | `R*_{β,η}`、`2ηβd` の MSIS 解に帰着 |
| evaluation binding | 同じ `C` に対し、異なる評価値 `u ≠ u'` の受理 transcript を出す | 評価プロトコルの knowledge soundness |
| knowledge soundness | verifier を受理させるが、extractor が valid witness を出せない | 座標ごとの special soundness + 抽出器 |

binding の反例を作ったのに evaluation binding と混同したり、knowledge assumption の攻撃を
standard MSIS binding の攻撃として扱うと誤りになる。Wee–Wu (ePrint 2024/028) の攻撃は
主に **extractability / knowledge k-R-ISIS** に対するもので、standard binding は依然として
plausible と明記されている。

## 1. 基本ワークフロー

1. **検証式を書き下す。** commitment `C`、メッセージ `f`、opening `st`、slack `s` の関係を
   すべて式にする。ノルム検査も verification relation の一部として扱う。
2. **exact と relaxed を分ける。** `Open(...,⊥)` が要求する exact opening と、抽出器が返す
   slack 付き opening を区別する。relaxed binding は exact binding より強い条件なので、
   「relaxed しか示していないから exact binding が壊れる」とは限らない。逆に、抽出器が
   relaxed witness しか返さないなら、exact な knowledge soundness の関係式とは別に検証する。
3. **同じ `C` で異なる `f` を作る制約を積む。** 多くの格子コミットメントでは、2 つの
   opening の差 `Δ` が
   - `A Δ = 0`
   - `G Δ ≠ 0`（またはメッセージ差が非ゼロ）
   - `||Δ||∞ ≤ 2β`（relaxed なら `2ηβd` など）
   を満たす必要がある。`G Δ = 0` はメッセージが同じになるので binding 反例にならない。
4. **核格子を作る。** `A` の q-ary kernel に `G` や valid-order の制約を積み、HNF を使って
   次元と行列式を下げる。部分格子で小さすぎる場合は、自由変数と pivot の `q e_i` 行を
   含む完全 kernel を作る。
5. **MSIS パラメータを再計算する。** 「格子に短いベクトルが存在する」ことと
   「現実的な時間で見つかる」ことを分ける。artifact の estimator を使う場合は、
   - `m` は ring 元の個数か、scalar 列数か
   - `β` は ℓ∞ か ℓ2 か
   - `sqrt(md)` を掛けているか
   - `β = δ−1` か `δ/2` か
   を必ず確認する。
6. **FS / QROM loss を別に評価する。** interactive で安全でも、Fiat–Shamir 後の
   non-interactive では `Q/|C|` の loss が付く。Table 4 の環方式は artifact 上
   `logQ = 0`（FS loss なし）であり、Table 5 の `Z_q` 方式とは前提が違う。
7. **実験なら full gate を通す。** 両 opening の verifier 受理、独立 checker、SIS 抽出、
   `f` の相異、再計算、全 transcript の再現を確認する。部分的な opening-level 成功を
   binding 破りと呼ばない。

## 2. 攻撃パターン

### 2.1 ゼロコミットメント型（basic scheme）

基本方式 §4 は

```
t = (I ⊗ A) s0
G s_j = (I ⊗ A) s_{j+1}
G s_l = f
```

である。`t = 0`、`s0 = 0`、`f = 0` の正直なゼロコミットメントに対し、
`A Δ = 0`、`G Δ ≠ 0`、`||Δ||∞ ≤ β` を満たす `Δ` を用意できれば、
`f' = G Δ ≠ 0` の第二 opening を作れる。小規模 `q` では SIS が簡単なので成功するが、
Table 4 の環方式にそのまま一般化できるとは限らない。

### 2.2 Valid-order / inhomogeneous 型

環方式では `s2 = G^{-1}(f)`、`s1 = G^{-1}((I ⊗ A2) s2)`、`t = (I ⊗ A1) s1` である。
`A2 Δ = 0` かつ `G Δ ≠ 0` の短い `Δ` があれば、`t = 0` の 2 opening を作れる。
これは homogeneous な MSIS だけでなく、`x2^T G y2 = c2^T v1` のような
inhomogeneous な短い解を探す問題になる。MSIS estimator が hard と判定しても、
この攻撃の難しさを直接評価したことにはならない。

### 2.3 Relaxed opening collision

環方式の抽出器は `c · s` が短い relaxed witness を返す。2 つの relaxed opening から

```
z = c_j c'_j (s_{i,j} - s'_{i,j})
```

を作ると、`A_i z = 0`、`||z||∞ ≤ 2ηβd` である。`z ≠ 0` なら MSIS 解になる。
注意点:

- `c_j c'_j ≠ 0` が必要。小さな非零元の積が 0 になるかは ring と `q` に依存する。
- `q` が素数で `X^d + 1` が既約なら `R_q` は体なので、非零元は可逆。
  CMNW24 の実装は `q ≡ 5 (mod 8)` の素数を使っており、この条件を保っている。
- `G z = 0` でも MSIS 解としては有効。ただし `f` が同じになるので
  **binding 反例にはならない**。実験で `G Δ ≠ 0` を確認する理由はここにある。

### 2.4 MSIS estimator 監査

artifact の `findMSISdelta(B, n, m, d, logq)` は

```
B ← B * sqrt(m*d)              # ℓ∞ → ℓ2
logδ ← (log2 B)^2 / (4 n d logq)
```

を返す。閾値は `RHF(block=338) ≈ 1.00447`。CMNW24 の Table 4 では、

- `8 κ β2 d`
- `8 κ βp d`（`m = r1 n α` と `m = r2 n α` の両方）

を検査している。`βp` は GHL22 のヒューリスティック

```
βp = 9.75 · β1 · sqrt(r2 n α d)
```

で、`β1` はチャレンジ行列の特異値のヒューリスティック推定である。
repo の `cmnw24_ring/params.py` の `beta_p` は
`beta1 * r2 * n * alpha * d` で、artifact の `9.75 * sqrt(...)` とは別物である。
MSIS 監査では artifact の式に合わせる。

### 2.5 Soundness error 監査

binding とは別に、knowledge soundness の具体的な誤差を確認する。CMNW24 Appendix A.2 の
上界は

```
(r0+r1)/(2κ+1)^d + 2 r2 n α d / 2^λ + λ/q^l
```

である。Table 4 に代入すると、第 2 項が支配的で

| L | 2 r2 n α d | 第 2 項 | 合計の目安 |
|---|---:|---:|---:|
| 2^12 | 43,776 | 2^-112.6 | 約 2^-112.6 |
| 2^16 | 141,312 | 2^-110.9 | 約 2^-110.9 |
| 2^20 | 330,752 | 2^-109.7 | 約 2^-109.7 |

となる。Table 4 の「security level λ=128」は主に MSIS の 128-bit 目標を指すが、
この knowledge soundness 上界は 128-bit を満たさない。binding 破りではないが、
「128-bit の知識健全性」を主張するときは注意が必要である。

### 2.6 Fiat–Shamir / non-interactive

Table 4 の環方式は artifact 上 `logQ = 0` で、FS loss を含まない。
Table 5 の `Z_q` 方式は `Q = 2^64` を見込んで λ=192 としている。
Table 4 のパラメータをそのまま non-interactive PCS に使うと、
FS loss が別途必要になる。soundness error と binding の両方で、
interactive と non-interactive を区別する。

## 3. CMNW24 への適用結果（2026-12-07 時点）

- 論文 artifact（`crypto-2024-a5.zip`, SHA-256 `c2ba398f...`）を取得し、
  `compact_script.py` を確認した。`findMSISdelta` は `sqrt(md)` を掛けており、
  `beta = delta/2`、`beta1` は特異値ヒューリスティック、`betap` は
  `9.75 β1 sqrt(r2nαd)` である。
- Table 4 `L=2^12, 2^16, 2^20` について、`β2` と `βp` の両方を
  `m = r1nα` と `m = r2nα` で再計算した。`β = δ/2` と `δ−1` のどちらでも
  RHF は約 `1.0038–1.0042` で、閾値 `1.00447` 未満だった。
  **以前候補だった `βp` の MSIS ギャップは解消した。**
- 環方式の binding は Lemma 6 の relaxed binding で、`2ηβd` の MSIS 解に帰着する。
  Table 4 のパラメータで直ちに破れる証拠はない。
- Table 4 の A2 kernel 格子は 23 GiB ホストで OOM し、完全格子の還元は未完了。
  K'=130 の部分格子は最良 `2^59` 台で、`β2 ≈ 2^40` に届かなかった。
- 小規模 basic scheme の binding 反例（q=7,31,127）は確認済みだが、
  Table 4 の破りではない。
- Wee–Wu 2024/028 は extractability / knowledge assumption の攻撃で、
  standard MSIS binding の攻撃ではない。Orbweaver 2024/2026 と FMN23 は
  方法論の参考になる。

## 4. チェックリスト

- [ ] `L` の単位（`Z_q` 成分数か `R_q` 元数か）を確認した
- [ ] `β` が `δ−1` か `δ/2` か、実装と論文で一致している
- [ ] `β1`, `β2`, `βp` の式が artifact と一致している
- [ ] MSIS の `m`, `n`, `d` と `sqrt(md)` の有無を確認した
- [ ] binding の `2β` と soundness の `8κβ2d` を混同していない
- [ ] `G Δ ≠ 0` を確認した（`A Δ = 0` だけでは不十分）
- [ ] `q` が素数か、`q ≡ 5 (mod 8)` か、ring が体か確認した
- [ ] relaxed と exact の opening を区別した
- [ ] interactive と FS 後を区別した
- [ ] 実験結果は verifier・独立 checker・SIS 抽出・再計算まで通した

## 5. 再現用メモ

artifact の取得:

```bash
curl -L -o /tmp/opencode/cmnw24_artifact.zip \
  https://artifacts.iacr.org/files/crypto/2024/crypto-2024-a5.zip
unzip -o /tmp/opencode/cmnw24_artifact.zip -d /tmp/opencode/cmnw24_artifact
```

MSIS の再計算例:

```python
import math
def rhf(block):
    return ((math.pi*block)**(1/block) * block/(2*math.pi*math.e))**(1/(2*(block-1)))
def find_msis_delta(B, n, m, d, logq):
    B *= math.sqrt(m*d)
    return 2 ** (math.log(B, 2)**2 / (4*n*d*logq))
```

repo の CPU テスト:

```bash
uv run --offline python -m unittest discover -s tests -t . -v
```

CMNW24 の Table 4 パラメータは `cmnw24_ring/params.py` の `TABLE4` を参照。
実験結果と限界は `docs/ring-binding-checks.md`、`docs/ring-valid-order-attack.md`、
`docs/work-status-2026-12-04.md` に記録している。
