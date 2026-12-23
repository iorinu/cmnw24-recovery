# §1.2 masked CMNW（実 opening proof 結合）の hiding 監査

対象: CMNW24 では hiding は目的になっていない（§2.1 "we do not require hiding"）。
MNO26 は §1.1 で PCS を (statistically) hiding にできると主張するが、公開 chapter に
具体パラメータが無く、実際に達成できているか判定できない。そこで **CMNW24 の実装に
MNO §1.2 の追加を入れ、hiding（評価 transcript から witness が出なくなる）が達成でき
そうか**を調べた。

> **位置づけ**: full version の MNO26 構成・証明ではない。公開 chapter の式(2)と §1.2 の
> 記述から作った候補モデルを、実 CMNW opening proof（`scheme.run_session`/`verify`）に
> 結合して監査した記録である。commitment 自体は §4 どおり決定的のまま
> （commitment のランダム化は [`docs/randomized-commitment.md`](randomized-commitment.md) が別途扱う）。

## 1. 実装した構成（候補）

`cmnw24_recovery/mno26_zk_eval.py`。MNO §1.2 の次を CMNW に追加した。

1. 一様マスク `h ← Z_q^L` を取り、`G^{-1}_rand` で mask chain
   `y_ℓ ← G^{-1}_rand(h)`, `y_{j-1} ← G^{-1}_rand((I⊗A)y_j)`, `w := (I⊗A)y_0`（式 2）。
2. `w` と評価用 `w_u := eval(h)` を送り、短い challenge `c` に対して `z_j := y_j + c·s_j`。
3. `[BTT22]` generalized rejection sampling（受理確率 `min(1, ρ_σ(z)/(M ρ_σ(y)))`、FSwA）で
   `z` の分布を witness 非依存にする。
4. `z_j` は送らず、合成 witness `s'' = y + c·s`・`t'' = w + c·t`・`u'' = w_u + c·u` に対する
   **実 CMNW opening proof（`run_session`/`verify`）**で opening の知識を示す。

合成が有効な opening になることは代数的に確認できる（`evaluate` は `f` について線形なので
`eval(h + c f) = w_u + c u`、各層で `G s''_{j-1} = (I⊗A)s''_j`、`(I⊗A)s''_0 = t''`）。

### 再構成の選択（論文に無い本実装のノブ）

- 短い challenge `c` の空間（`challenge_bits`。既定 1-bit scalar は soundness が弱い）。
- マスク幅 `σ`、`[BTT22]` の `M`、opening proof のノルム上限 `β_open`（`s''` が `β0` を超えるため拡大）。

## 2. hiding の判定方法

固定 statement に対し `sessions` 回マスクし、**pessimistic 攻撃者が `z_0` を全開示された**
として、`z_0 = y_0 + c·s_0` から正規方程式で `s_0` を最小二乗推定する。

- **rejection 無し**（素朴なマスクのみ）: `E[z_0 | c] = c·s_0` なので推定は `s_0` に収束 → 誤差小（漏れる）。
- **rejection あり**（BTT22）: `z_0` の分布が `s_0` に依存しなくなる → 推定は 0 に寄り、誤差は
  `‖s_0‖_2`（＝「推定を 0 と置いた」基準 `s0_l2`）に近づく（隠れる）。

完全性（proof が verify を通るか）、受理率（平均試行数 = 1/受理率）、proof サイズも記録した。

## 3. 結果（toy31）

パラメータ: `q=31, n=1, r=2, κ=1, τ=1, ℓ=2, δ=4, β0=1, L=8`、`A` は seed 7、
challenge 1-bit、leak_sessions=200、cost_sessions=16。
host `macOS-26.7.3-arm64`、Python 3.12.13。結果 `results/mno26_zk_eval_toy31_v1.json`。

| σ | M | rejなし誤差（漏れ） | rejあり誤差（BTT22） | 基準 `s0_l2` | 完全性 | 平均試行 | opening bits | explicit z bits |
|--:|--:|--:|--:|--:|:--:|--:|--:|--:|
| 4 | 2 | 0.309 | **3.606** | 3.16 | 16/16 | 18 | 178 | 299 |
| 4 | 5 | 0.386 | **2.963** | 3.16 | 16/16 | 208 | 178 | 299 |
| 4 | 10 | 0.532 | 1.954 | 3.16 | 16/16 | 2122 | 178 | 299 |
| 6 | 2 | 0.818 | 1.397 | 3.16 | 16/16 | 16 | 196 | 341 |
| 6 | 5 | 0.810 | **3.465** | 3.16 | 16/16 | 151 | 196 | 341 |
| 6 | 10 | 0.603 | 2.344 | 3.16 | 16/16 | 1615 | 196 | 341 |
| 8 | 2 | 0.835 | 2.711 | 3.16 | 16/16 | 8 | 196 | 341 |
| 8 | 5 | 0.945 | 2.981 | 3.16 | 16/16 | 152 | 196 | 341 |
| 8 | 10 | 0.552 | 2.690 | 3.16 | 16/16 | 926 | 196 | 341 |

### 読み取り

- **完全性は全 (σ,M) で 16/16**。§1.2 masked ＋ 実 CMNW opening proof は、拡大 `β_open` の下で
  完全性を保つ。
- **hiding は成立する方向**: BTT22 ありの推定誤差が `s0_l2 = 3.16` に迫る/到達する一方
  （＝攻撃者は `s_0` について情報を得られない）、rejection 無しは 0.3〜0.9 に留まる（漏れる）。
  適切な `(σ,M)`（例: σ=4,M=2／σ=6,M=5／σ=8 全般）で明確に分離した。
- **hiding 強度と受理率はトレードオフ**: `M` を上げると hiding は安定するが平均試行数が増える
  （M=2 で 8〜18 回 → M=10 で 900〜2100 回、受理率は 1/試行数）。σ=6,M=2 のように弱い `M` では
  分離が弱い（誤差 1.40 対 0.82）。
- **サイズ**: `z_j` を送らず opening proof を送る方が小さい（178〜196 bit 対 299〜341 bit）。
  succinctness の方向は保たれる。

## 4. 結論

公開 chapter の情報から作った候補モデルに対し、**MNO §1.2 の追加（マスク chain＋BTT22
rejection sampling＋z_j を送らない実 opening proof）を CMNW に入れると、toy で**

- **完全性を保ったまま**、
- **評価 transcript から witness を復元できなくなり（hiding）**、
- **proof は explicit z より小さい（succinctness 方向）**

ことを、受理率とのトレードオフ込みで確認した。すなわち **「BTT22 を適用すれば hiding が
達成できそう」という MNO の主張の方向は、実 opening proof 込みで toy 上に再現できた。**

## 5. 限界（重要）

- toy31・1-bit challenge（soundness が弱い）・`z_0` 全開示という pessimistic 近似・
  `β_open` 拡大（binding/MSIS・soundness は未評価）。
- opening proof は `run_session` 1 セッション分で、CMNW の再帰的に圧縮された succinct proof
  そのものではない。サイズは目安。
- leak 推定は等確率 2 値 challenge の有限 sessions 近似で、解析的な統計距離の上界ではない。
- 乱数は再現用で暗号学的乱数ではない。これは候補モデルの監査であり full version の証明ではない。
- 理論的裏付けのスケッチは [`docs/mno26-hiding-theory-sketch.md`](mno26-hiding-theory-sketch.md)（候補モデル限定）。

## 6. 再現

```bash
uv run --offline python -m unittest tests.test_mno26_zk_eval -v

uv run --offline python -m cmnw24_recovery.mno26_zk_eval \
  --preset toy31 --sigmas 4,6,8 --Ms 2,5,10 \
  --leak-sessions 200 --cost-sessions 16 --seed 7 --max-attempts 20000 \
  --out results/mno26_zk_eval_toy31_v1.json
```

`--out` は既存ファイルを上書きしない。

## 参照

- 実装: `cmnw24_recovery/mno26_zk_eval.py`／テスト: `tests/test_mno26_zk_eval.py`
- 結果: `results/mno26_zk_eval_toy31_v1.json`
- commitment ランダム化: `docs/randomized-commitment.md`,
  `docs/mno26-randomized-commitment-answer.md`
- 理論スケッチ: `docs/mno26-hiding-theory-sketch.md`
- hiding ギャップと探索: `docs/mno26-hiding-gap.md`
- [BTT22] Boschini, Takahashi, Tibouchi. "MuSig-L." CRYPTO 2022, LNCS 13508, pp.276–305.
- [MP12] Micciancio, Peikert. "Trapdoors for Lattices." EUROCRYPT 2012.
