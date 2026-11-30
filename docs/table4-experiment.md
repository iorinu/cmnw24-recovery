# CMNW24 Appendix A（Table 4）方式：反復対話からの witness 復元実験

既存の §5.1 基本方式の実験（`cmnw24_recovery/`, `docs/experiment-report.md`）とは別に、Appendix A の環 R_q = Z_q[X]/(X^d+1) 上の方式（Eq.(18) の関係、Fig. 7 の 9 ラウンド対話型証明）を `cmnw24_ring/` に実装した。既存のコードと結果は変更していない。素数判定と F_q の逐次掃き出しだけは、既存の `cmnw24_recovery/field.py` を import して再利用している。

## 0. 結論

- **Table 4 の L=2^12 列に相当するパラメータ（d=32, n=76, α=3, κ=8, l=3, r0=6, r1=3, r2=3、log q=60）で、seed 0 の 1 回の実行が完了した**（`results/table4_scale_L12_seed0.json`）。詳細は §5。
  - 正直な証明は 20/20 件が受理された。
  - y2 と γ の改ざんはどちらも拒否された。
  - r0r1=18 件から s1・s2・f を復元でき、正解と全一致した。公開情報だけで行う自己検査 7 項目もすべて成功した。
  - 17 件では、y1, y2 だけを使うモデル（構造化解法。s2 層は y2 のみ）で s2 がランク不足になった。s1 は決まり、正解と一致した。
  - run_scale 内の経過時間は 266.77 s、peak RSS は 516.5 MiB。
- **optional CUDA 経路で実寸 L=2^20 の全814セッション実験が seed 0 で完了した**（§9.4）。812件で s1・s2・f が完全一致し、7自己検査すべて成功。実寸3セッション pilot（§9.4）はこのフル実験とは別の先行試行として保持している。CPU 版の記録とは RNG 系列が異なる。
- **これは Table 4 の厳密な再現ではない。** パディング（容量 4104 に対し L=4096）、q・δ・β の具体値、HNF 最適化や確率的ノルム上限を使っていない点などで論文と異なる（§2, §3, §5）。**安全性（hiding、知識健全性、MSIS の困難性）も検証していない。**
- 前回の試行（上限 1800 s / 3 GiB）はプロセスが外部から強制終了され（exit 137, `[killed]`）、JSON は残らなかった。今回の結果はそれとは別の、独立に再実行した 1 回である（§5）。
- 正直な証明の受理、各種改ざんの拒否、公開情報だけからの正確な復元、件数不足の判定は、ほかに次の 2 つの設定でも確認した。
  - 小規模設定（d=4, 8）
  - 中間規模設定：Table 4 と同じ q≈2^60・d=32・δ=2^20・κ=8・λ=128 で、n と r を小さくしたもの
- 構造化解法（y1, y2 のみを使う）の件数について：
  - 一般に言えるのは必要条件だけである。s1 は r0 件未満、s2 と f は r0·r1 件未満だと、計数により必ずランク不足になる。
  - r0·r1 件で決まったのは、試した設定・シード（小規模 10 と 5 シード、中間規模・L=2^12 相当は各 seed 0 の 1 回）での結果である。r0·r1 件あれば常に決まる（十分である）とは示していない。
- 小規模では、公開されているすべての線形関係を使う密モデルのほうが、より少ない件数で f を一意に決めた（§5 の表）。つまり r0·r1 件は**本解法にとっての件数**であって、漏洩の下界ではない。Table 4 規模では密モデルを測っていない。
- **L=2^16 列は表の値のままでは容量不足で実行を拒否する。** 実験用に n だけを 69 → 71 にした別プリセット `table4-16-adjusted-n71`（容量 66456、ゼロ詰め 920 個、論文の値ではない）を追加した。見積もりは約 3.6 時間・約 3.2 GiB で、実規模の実験はまだ行っていない（§8）。
- 論文は hiding を主張していない。したがって本実験は安全性主張の破りではない。同じ秘密に対して独立チャレンジの対話を繰り返すと何が漏れるかを測ったものである。

## 1. 論文で確認した内容（paper-reference.txt と ../CMNW24.pdf の p.28–38 を目視）

- **環**：R_q = Z_q[X]/(X^d+1)。d は 2 のべき、q ≡ 5 (mod 8) の素数。チャレンジ空間は C = {c : ‖c‖∞ ≤ κ}（κ < √(q/8)）。
- **関係 Eq.(18)**：L = r0 r1 r2 n。以下が成り立ち、max‖s_i‖ ≤ β。
  - t = (I_{r0}⊗A1)s1
  - G_{r0r1n}s1 = (I_{r0r1}⊗A2)s2
  - x0^T(I⊗x1^T)(I⊗x2^T)G s2 = u
  - ここで G_n = I_n ⊗ g^T、g = (1, δ, …, δ^{α-1})。
- **Fig. 7**：次の順にメッセージをやり取りし、検証者は 8 種類の検査を行う。
  - v0 → c1 ∈ C^{r0}
  - (y1, v1) → P ← χ^{λ×r2nαd}
  - p⃗ → B ← Z_q^{l×λ}
  - γ → c2 ∈ C^{r1}
  - y2
  - l = ⌈λ/log q⌉。
- **Lemma 5**：β1 ≥ β r0 κ d、βp ≥ β1 r2 nαd、β2 ≥ β1 r1 κ d。
- **Table 4 の L=2^12 列**（PDF p.38）：

| L | log q | d | n | α | κ | l | r0 | r1 | r2 | commitment | proof |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 2^12 | 60 | 32 | 76 | 3 | 8 | 3 | 6 | 3 | 3 | 106KB | 185KB |

### 論文の記法で気づいた不整合（実装での扱い）
| 箇所 | 内容 | 扱い |
|---|---|---|
| A.1 本文 | n_i, e_j ∈ R_q^{r2 n}、N ∈ R_q^{l×r2n} と書かれているが、係数ベクトルの長さ r2nαd と合わない | R_q^{r2 n α} として実装 |
| Fig. 7 検証 | `V·y2` の V は本文の N と同じもの（Fig. 8 は v_i 表記） | N として実装 |
| A.1 本文末 | `x2^T G y2 = c2^T · n1` は Fig. 7 の `c2^T · v1` の誤植と判断 | Fig. 7 に従う |
| γ の並び | `[γ_{1,1} … γ_{l,r1}]` の並び順は書かれていない。(c2^T⊗I_l)γ = N y2 が成り立つのは j（r1 側）が外側の並び | gamma[j·l+i] = γ_{i,j} |
| f の並べ方 | Eq.(18) は x0, x1, x2 の具体形を与えていない | 一変数多項式 F(Y)=Σ f_k Y^k、x2[i]=z^i, x1[i]=z^{r2n i}, x0[i]=z^{r1r2n i}（z ∈ R_q） |

## 2. 選んだ具体パラメータ（L=2^12 行）

| 項目 | 値 | 根拠 |
|---|---|---|
| q | 1152921504606846869（2^60 未満で q≡5 mod 8 の最大素数。60 ビット） | 表は log q=60 のみ。Appendix A の q≡5 (mod 8) 条件を満たすものを選択。テストで「これより大きい候補はすべて合成数」を確認 |
| δ | 2^20 | 表にない。α=⌈log_δ q⌉=3 となる最小の 2 のべき |
| β | δ−1（桁は [0,δ)） | G^{-1} の桁 |
| λ | 128 | Table 4 の表題 |
| l | 3 = ⌈128/60⌉ | 表と一致 |
| β1, β2, βp | 1610611200, 1236949401600, 35253057945600 | Lemma 5 の最小値（すべて < q/2） |
| 容量 r0r1r2n | 4104 | L=4096 に対し **8 個の R_q 元をゼロ詰め**（f の末尾） |
| 評価点 | z ∈ R_q を一様に選ぶ | 表にない。Z_q 上の評価（Table 5 / A.4 の [AFLN23] 変換）は実装していない |

### サイズ式（A.3）との比較

| | 本実装の計算 | Table 4 | 一致するか |
|---|---|---|---|
| L=2^12 のコミットメント r0·n·d·⌈log q⌉ | 109440 B ≈ 106.9 KiB | 106KB | 一致 |
| L=2^12 の証明（Lemma 5 の最悪上限を式に代入） | 209040 B ≈ 204.1 KiB | 185KB | **不一致**。論文は確率的な上限（A.3 Optimizations）と HNF の最適化を使っているとみられるが、具体値が書かれていないため再現していない |
| 参考：L=2^12 の証明（seed 0 の 20 セッションで観測した最大ノルムを式に代入） | 181152 B ≈ 176.9 KiB | 185KB | 比較の参考値にすぎない。観測値は上限ではなく、HNF も入っていないので、一致・不一致の判断には使わない |
| 参考：L=2^16 行のコミットメント | 210.2 KiB | 242KB | **不一致**（原因は未調査） |
| 参考：L=2^16 行の容量 r0r1r2n | 64584 | L=65536 | **容量が不足**（表の値のままでは L を満たさない）。`small` / `scale` と `make_instance` などの公開 API は実行を拒否する（§7） |
| 参考：L=2^20 行の容量 | 1049104 | L=1048576 | 528 個のパディングで足りる |
| 参考：A.2 の健全性誤差式 | ≈ 2^-112.6（L=2^12） | — | λ=128 より小さい。(2r2nαd+λ)/2^λ の項が支配的 |

## 3. 実装の範囲（`cmnw24_ring/`）

### optional CUDA backend

`scale --backend cuda` は `packed.py` の別実装を選択する。大配列は NumPy/CuPy の uint64、環行列積・projection・消去は厳密整数 RawKernel で計算し、既定の CPU API・パラメータ・結果は変更しない。CUDA を要求して使えない場合はエラーになり、CPU へ自動フォールバックしない。詳細・実測・実寸 pilot のコマンドは §9。

| ファイル | 内容 |
|---|---|
| `ring.py` | R_q 演算。積は Kronecker 置換（多倍長整数の 1 回の積）で、テストでは素朴な負巡回積と照合している。σ_{-1}、中心化ノルム、逆元（d×d の rot 行列を掃き出す）も含む |
| `params.py` | Table 4 の転記、パラメータの導出・検査、A.3 のサイズ式、小規模・中間規模のプリセット |
| `scheme.py` | Eq.(18) のコミットメント、Fig. 7 の正直な証明者、検証者（形式検査、C の所属、P が 3 値であること、8 種類の検査） |
| `recovery.py` | `recover(p, stmt, transcripts)`。公開情報だけを受け取り、各トランスクリプトを独立に検証して、受理されたものだけを使う |
| `oracle.py` | 小規模専用。全公開線形関係の密行列で、f の未決定次元を測る |
| `experiments.py`, `cli.py` | 費用見積もり（実測単価×演算回数）、時間上限（SIGALRM）、メモリのソフト上限、結果の保存（既存ファイルは上書きしない） |

### 復元方法（構造化解法）
- 方程式の形：y1^{(k)} = Σ_i c1_i s1_i、y2^{(k)} = Σ_{i,j} c1_i c2_j s2_{i,j}。
- 解き方：R_q 上で単元をピボットにする Gauss–Jordan 消去を行い、左逆 T を求めて S = T·Y と解く。
- ランク不足の判定：
  - m < K（K は s1 なら r0、s2 なら r0r1）のときは、Z_q 展開で方程式が m·d 本・未知数が K·d 個なので、必ずランク不足になる（計数による判定）。
  - 単元ピボットが見つからないときは、Z_q に展開したランクを厳密に測る。
- 自己検査（公開情報のみ）：
  - 桁 ∈ [0,δ)
  - t の再計算
  - G s1 = (I⊗A2)s2
  - u の再計算
  - パディングが 0
  - 観測した全チャレンジで正直な証明者を再実行し、トランスクリプトが完全に再現されること

### 簡略化・未実装（論文準拠を主張しない点）
- この Table 4 経路は対話型のみであり、Fiat–Shamir と Table 5 / A.4 の厳密実装は含まない。別途追加された Table 5-inspired CUDA 経路は [`table5-inspired-experiment.md`](table5-inspired-experiment.md) を参照。Table 5の完全再現ではない。
- HNF 最適化（A_i = [A'_i | I_n]、y の一部を省略）と、確率的なノルム上限は実装していない。ノルム検査は Lemma 5 の最悪上限で行う。
- 抽出器（Lemma 7）や知識健全性は実装・検証していない。MSIS の安全性評価もしていない。
- 乱数は `random.Random(seed)` で、暗号用ではない。定数時間実装でもない。研究用の試作である。

## 4. テスト（RED → GREEN）

- **RED**：テストを先に書いた。そのうえでシグネチャだけのスタブ（`NotImplementedError`）を置いて実行し、`results/table4_red_run.txt` に記録した。結果は 33 件中 32 件が ERROR（すべて `NotImplementedError`）。残る 1 件（`test_signature_public_only`）は、スタブにもシグネチャがあるため最初から成功した。値の誤りによる FAIL としての RED は観測していない。
- **GREEN**：新規 33 件と既存 32 件の計 65 件がすべて成功した（`uv run --offline python -m unittest discover -s tests -t .` を独立に実行し、`Ran 65 tests` / `OK` を確認）。
- **テスト内容**：
  - `test_ring_arith.py`：手計算の積、X^d=−1、Kronecker 積と素朴な積の一致、σ_{-1} と内積の関係、逆元と零因子 X^2−5（q=13）、q の選択、Table 4 の転記値と導出値
  - `test_ring_protocol.py`：
    - Eq.(18) と u をテスト内の素朴な計算（Horner 法）で検算
    - 正直な証明の受理（2 設定 × 5 シード × 3 回）
    - v0, y1, v1, p, γ, y2 の改ざん拒否（γ の定数項以外の改ざんも含む）
    - c1, c2, P, B の改ざん拒否
    - u, t の改ざん拒否
    - 形式不正の拒否（クラッシュしないこと）、C 外のチャレンジの拒否
    - 関係を満たすが短くない opening が `norm_y1` だけで拒否されること
  - `test_ring_recovery.py`：
    - 公開情報だけを引数に取ること
    - r0r1 件で s1, s2, f が正解と完全に一致すること
    - r0r1−1 件では rank_deficient を返し f を返さず、s1 だけは正解と一致すること
    - r0−1 件では s1 も決まらないこと
    - 改ざんトランスクリプトを除外すること
    - 同一チャレンジの反復では決まらないこと
    - 密モデル ⪰ y2 のみのモデルであること
- **変異テスト**（メモリ上でのみ実施し、ファイルは変更していない）：次の 4 種類の変異を入れると、いずれもテストが失敗した（数字は subtest 単位の失敗件数）。
  - 検証を常に受理にする：32 件失敗
  - 負巡回の折り返しを壊す：50 件失敗
  - kron の並びを誤らせる：38 件失敗
  - 計数判定を無効化する：30 件失敗

## 5. 実測結果

### 小規模（`results/table4_small_tiny-d4.json`, `results/table4_small_tiny-d8-n2.json`）
パラメータは次のとおり。どちらも Table 4 の値ではない。
- tiny-d4：q=2^20 未満で ≡5 mod 8 の最大素数、d=4, n=1, δ=16 (α=5), κ=1, λ=8, r0=r1=r2=2, L=7（パディング 1）
- tiny-d8-n2：q≈2^24, d=8, n=2, δ=64 (α=4), κ=2, λ=8, r0=3, r1=2, r2=1, L=12

各 m で「何シード中いくつで決まったか」：

| 設定 | m | 構造化で復元 | s1 決定 | 密モデルで f 一意 | y2 のみで f 一意 |
|---|---|---|---|---|---|
| tiny-d4（10 シード, r0r1=4） | 2 | 0/10 | 10/10 | 0/10 | 0/10 |
| | 3 | 0/10 | 10/10 | **10/10** | 0/10 |
| | 4 | 10/10 | 10/10 | 10/10 | 10/10 |
| tiny-d8-n2（5 シード, r0r1=6） | 3 | 0/5 | 5/5 | 0/5 | 0/5 |
| | 4–5 | 0/5 | 5/5 | **5/5** | 0/5 |
| | 6 | 5/5 | 5/5 | 5/5 | 5/5 |

- 正直な証明が拒否された例はなかった（0 件）。
- 復元できた全ケースで、f・s1・s2 が正解と一致し、自己検査もすべて成功した。CLI の表の「f=正解」列は、復元できなかった m では対象が 0 件なので、自明に True と表示される。
- 密モデルは r0r1 より少ない件数で f を決めた。ただし密モデル用の解法（実際に f を求める処理）は実装しておらず、測ったのはランクだけである。また、非線形条件（桁・ノルム）は使っていない。

### 中間規模（`results/table4_scale_mid-d32_seed0.json`）
パラメータは q と δ=2^20, α=3, d=32, κ=8, λ=128, l=3 が Table 4 と同じで、n=2, r0=3, r1=2, r2=2, L=24 だけを小さくした。

| 実行 | 入力件数 | 状態 | 正解との一致 |
|---|---|---|---|
| r0−1 件 | 2 | rank_deficient（s1・s2 とも） | — |
| r0r1−1 件 | 5 | rank_deficient（s1 は決定） | s1 一致 |
| r0r1 件 | 6 | recovered、自己検査すべて成功 | f, s1, s2 一致 |
| 全 8 件＋改ざん 1 件 | 9 | recovered、改ざん分（index 0）を除外 | f, s1, s2 一致 |

- 正直な証明 8/8 件を受理した。
- y2 を改ざんすると `eval_y2, A2, N` で拒否、γ を改ざんすると `gamma_const, N` で拒否された。
- 所要時間は合計 0.53 s、ピーク RSS は 23 MiB だった。
- 観測した最大ノルムは ‖y1‖=7.8e7（β1=8.1e8）、‖y2‖=3.0e9（β2=4.1e11）、‖p⃗‖=1.15e9（βp=3.1e11）だった。

### Table 4 L=2^12 相当（`results/table4_scale_L12_seed0.json`）：seed 0 で完了

パラメータは §2 のとおり（JSON の `params` は現在のコードの `table4_params(12)` の出力と一致することを確認した）。d, n, α, κ, l, r0, r1, r2 と log q は Table 4 の L=2^12 列と同じだが、§5「Table 4 との相違」に挙げる点で論文と異なる。

**実行条件**（JSON に記録された値）
- seed 0、セッション 20 件（r0r1=18 ＋ 追加 2 件）。statement と witness は固定し、検証者のチャレンジだけをセッションごとに独立に引いた。
- 上限：時間 500 s、メモリ 2 GiB（ソフト上限。ru_maxrss のポーリング）。どちらにも達せず、`completed: true` で終了した。
- 実行前の見積もり（同じ JSON の `estimate`）：合計 324.5 s（commit 13.9 s、1 セッション 2.25 s、recover 1 回 66.4 s × 4 回）、メモリ 355.5 MiB。この実行での実測単価は R_q の積＋累積 9.71 µs、enc 1.45 µs、Z_q 演算 20.7 ns。

**正直な証明と改ざん**
- 正直な証明は 20/20 件が受理された（拒否理由なし）。
- 1 件目のトランスクリプトの y2[0] に定数 1 を足すと、`eval_y2, A2, N` で拒否された。
- γ[0] に定数 1 を足すと、`gamma_const, N` で拒否された。
- 観測した最大ノルム：‖y1‖=1.71e8（β1=1.61e9）、‖y2‖=1.26e10（β2=1.24e12）、‖p⃗‖=2.22e10（βp=3.53e13）。すべて Lemma 5 の上限を下回った。

**復元**（`recover` には公開情報だけを渡し、正解との比較は実験側で行った）

| 実行 | 入力件数 | 状態 | s1 層 | s2 層 | 正解との一致 | 経過時間 |
|---|---|---|---|---|---|---|
| below_r0（r0−1 件） | 5 | rank_deficient | 計数で不足（m·d=160 < K·d=192） | 計数で不足（160 < 576） | — | 7.16 s |
| below_r0r1（r0r1−1 件） | 17 | rank_deficient | recovered（整合） | 計数で不足（544 < 576） | s1 一致 | 31.30 s |
| exactly_r0r1 | 18 | recovered | recovered（整合） | recovered（整合） | f, s1, s2 一致 | 78.39 s |
| all_plus_tampered（y2 改ざん 1 件 ＋ 全 20 件） | 21 | recovered | recovered（20 件使用） | recovered（20 件使用） | f, s1, s2 一致 | 91.40 s |

- 18 件と 21 件の実行では、自己検査 7 項目がすべて成功した：桁 ∈ [0,δ)（s1, s2）、t の再計算、u の再計算、パディングが 0、G s1 = (I⊗A2)s2、観測した全チャレンジでのトランスクリプトの完全再現。
- 17 件では s1 の自己検査 2 項目（桁、t の再計算）が成功した。
- 21 件の実行では、改ざんした index 0 だけが検証で除外された。
- 17 件での「ランク不足」は、y1, y2 だけを使うモデル（s2 層は y2 のみ）にとってのものである。計数（Z_q に展開すると方程式 m·d 本、未知数 K·d 個）による判定なので、このモデルでは m < r0r1 なら必ず成り立つ。ほかの公開情報（v0, v1, p⃗, γ, t, u）も使えば少ない件数で決まる可能性は残る（小規模の密モデルではそうなった）。
- 18 件で単元ピボットが見つかり一意に決まったのは、seed 0 のこのチャレンジ列での結果である。r0r1 件あれば常に復元できる、とは一般化しない。

**時間とメモリ**
- run_scale 内の経過時間（perf_counter）は合計 266.77 s。内訳はインスタンス生成 13.08 s、20 セッション 42.50 s（1 件あたり証明 0.71–0.76 s、検証 1.33–1.42 s）、recover 4 回の合計 208.25 s。CLI 冒頭の見積もり（較正の計測）と Python の起動時間は含まない。
- recover の時間の大半は検証と自己検査で、連立方程式の解法自体は 18 件で 8.88 s、21 件で 9.75 s だった。
- peak RSS（プロセスの ru_maxrss）は 541,622,272 B ≈ 516.5 MiB。見積もり 355.5 MiB より大きかった。

**前回の試行（未完了）との区別**
- 前回は `scale --preset table4-12 --budget 1800 --mem-gb 3 --out results/table4_scale_L12_seed0.json` を実行したが、途中でプロセスが `[killed]`（exit 137）となり、JSON は作られなかった。最後に観測したのは CPU 時間 3 分 34 秒、RSS 約 493 MiB で、自前の上限には達していなかった。外部から強制終了されたとみられるが、原因は特定していない。
- 今回の JSON は、その後に独立に再実行した 1 回の結果である（上限 500 s / 2 GiB）。前回の実行の途中結果を引き継いだものではない。
- 既定 CPU 経路は JSON を最後に一括で保存する設計のため、強制終了されると途中経過が残らない。追加した CUDA 経路は小さな JSONL 進捗を逐次保存する（§9）。

### Table 4 との相違（厳密な再現ではない点）
- **パディング**：r0r1r2n = 4104 で L=4096 より 8 大きいので、f の末尾に 8 個の 0 を詰めた。論文がどう扱うかは書かれていない。
- **q**：表は log q=60 しか与えない。2^60 未満で q≡5 (mod 8) を満たす最大の素数 1152921504606846869 を選んだ。
- **δ と β**：表にない。δ=2^20（α=3 となる最小の 2 のべき）、β=δ−1 とした。β1, β2, βp は Lemma 5 の最小値で、ノルム検査はこの最悪上限で行っている。A.3 の確率的な上限は使っていない。
- **HNF 最適化**（A_i = [A'_i | I_n]、y の一部を省略）は実装していない。このため証明サイズは式で 204.1 KiB となり、表の 185KB と合わない（§2）。
- **その他**：x0, x1, x2 の並べ方と評価点 z ∈ R_q は自分で決めた。λ=128 は表題から取った。対話型のみで、Fiat–Shamir は実装していない。乱数は暗号用ではない。
- **未検証**：安全性（hiding、知識健全性と抽出器、MSIS の困難性）は検証していない。今回の結果は「この実装と設定で、繰り返し観測から witness が線形代数で決まった」ことを示すだけである。

## 6. 再現方法

```zsh
# テスト（既存＋新規）
uv run --offline python -m unittest discover -s tests -t . -v
# パラメータ・サイズ式・見積もり
uv run --offline python -m cmnw24_ring.cli params --preset table4-12
uv run --offline python -m cmnw24_ring.cli estimate --preset table4-12
# 小規模・中間規模（--out は新規ファイルのみ。既存の結果ファイルには書かない）
uv run --offline python -m cmnw24_ring.cli small --preset tiny-d4 --seeds 10 --out results/<新規名>.json
uv run --offline python -m cmnw24_ring.cli scale --preset mid-d32 --budget 300 --mem-gb 2 --out results/<新規名>.json
# Table 4 L=2^12 相当（results/table4_scale_L12_seed0.json と同じ上限値。今回は約 4.5 分・peak RSS 約 517 MiB）
# 既存の結果ファイルは上書きしないので、--out には新規名を指定する
uv run --offline python -m cmnw24_ring.cli scale --preset table4-12 --budget 500 --mem-gb 2 --out results/<新規名>.json
```

時間上限に SIGALRM を使うため Unix 専用。Python 標準ライブラリのみで動き、外部依存はない。

## 7. 限界・未解決点
- Table 4 L=2^12 相当の実験は seed 0 の 1 回だけである（§5）。17 件で不足・18 件で復元という境界も、この 1 シードでしか確認していない。中間規模も 1 シードのみで、小規模もシード数は少ない。
- Table 4 の厳密な再現ではない（§5「Table 4 との相違」）。L=2^16 の実規模実験は未実施。L=2^20 は seed 0 で1回の CUDA 全規模復元を完了した（§9.4）が、複数 seed の必要件数分布は未測定。
- 安全性（hiding、知識健全性、MSIS の困難性）は検証していない。
- 密モデルで f が決まる件数を、Table 4 規模では測れていない（未知数が約 52 万個あり、密行列を作れない）。
- 密モデルに基づく実際の復元アルゴリズムと、非線形条件（桁・ノルム）を使った復元は未検討。
- 証明サイズが Table 4 の 185KB と一致しない（§2）。また 2^16 行の容量不足とコミットメントサイズの不一致は、表の値のままでは説明できない。
- **L=2^16 列は容量不足のため実験を拒否する（パラメータ選択は未解消）**。
  - 表の値（r0=13, r1=9, r2=8, n=69）では容量 r0r1r2n = 64584 となり、L=65536 に 952 個足りない。`TABLE4` の論文値は変更していない。
  - 修正前は、`make_instance` が長さ 65536 の f をそのまま `commit` に渡していた。このとき `mat_blocks` は先頭の 64584 個分しか使わず、余りは黙って捨てられていた。u の計算（`tensor_eval`）も同じく先頭 64584 個しか使わない。そのため、末尾 952 個を落とした別の多項式を L=2^16 の実験として扱い、誤った結果を出すおそれがあった。
  - 現在の挙動は次のとおり。
    - 拒否する入口：`RingParams.require_capacity()` で検査し、L を満たさない設定を ValueError で拒否する。対象は `make_instance`（乱数生成の前）、`commit`、`recover`、`linear_model_analysis`、`run_small` / `run_scale`、CLI の `small` / `scale` である。CLI の 2 つは、見積もりの前に exit 1 で拒否する。
    - 長さの検査：`make_instance` に明示した f の長さが L と異なる場合、`commit` に渡す f の長さが容量と異なる場合も ValueError にする。
    - 引き続き動くもの：`params` と `estimate` は不足を観察・見積もりするために従来どおり動く。`estimate` は「容量不足」の注意を表示する。
  - 未解消の点：2^16 列を実行可能にするには、表から値を変える必要がある。たとえば r0, r1, r2, n のどれかを増やすか、L を容量以下に下げる。論文の誤植なのか、論文が別の扱い（例：L の定義の違い）をしているのかは確認できていないため、どの値を採るかは決めていない。
  - その後の対応：論文の値（`table4-16`）はそのまま残し、実験用に n だけを 69 → 71 にした別プリセット `table4-16-adjusted-n71`（論文の値ではない）を追加した（§8）。論文の値の扱いが誤植か別の定義かは、引き続き未確認である。
- メモリ上限はポーリングによるソフト上限である。macOS では `setrlimit(RLIMIT_AS)` が設定できないことを確認したため、この方式にした。

## 8. L=2^16 列の調整プリセット `table4-16-adjusted-n71`（論文の値ではない）

§7 のとおり、Table 4 の L=2^16 列は表の値のままでは容量が足りず、実行を拒否する。そこで L=2^16 の規模で実験できるように、**n だけを 69 から 71 に増やした実験用プリセット** `table4-16-adjusted-n71` を別に追加した。これは論文の値ではない。

- 論文の値（`TABLE4[16]`）とプリセット `table4-16` は変更していない。`table4-16` は従来どおり容量不足として `small` / `scale` を拒否する。
- 調整プリセットのラベルは `table4-16-adjusted-n71` で、表の列のラベル `table4-L2^16` とは区別した。
- `params` の出力には、表の値を表す `table4` キーを付けない。代わりに `adjusted_from_table4` を付け、`is_table4_value: false`・`security_evaluated: false`・論文の列の値・差分を記録する。`scale` の結果 JSON にも同じ情報が入る。
- `estimate` は「論文 Table 4 の値ではない（n: 69 → 71）」と表示する。
- `estimate --out` で保存する JSON には、`preset`（プリセット名）・`params`（全パラメータと導出値）・`inputs`（セッション数・recover 回数）・`provenance`（`kind` が `table4` / `adjusted_table4` / `small` / `mid` / `custom`、`is_table4_value`）を付ける。調整プリセットには `adjusted_from_table4`（差分）を、表の列には `table4_row` を付ける。値がどのプリセットとも一致しない設定は、ラベルに関係なく `custom` とする（`tests/test_estimate_provenance.py`）。
- **`provenance.kind = "table4"` と `is_table4_value: true` が意味するのは、「Table 4 の列に載っているパラメータ（L, log q, d, n, α, κ, l, r0, r1, r2）と値が一致するプリセット」であることだけである。** 論文の方式を再現したことも、全値を再現したことも意味しない。
  - q・δ・β は表にないため、この実験で選んだ（§2, §5）。λ=128 は表題から取った。
  - HNF 最適化と A.3 の確率的なノルム上限は実装していない。証明サイズも表と一致しない（L=2^12 で 204.1 KiB と 185KB）。
  - 安全性（hiding、知識健全性、MSIS の困難性）は、表の列と一致するプリセットでも調整プリセットでも評価していない。
  - この範囲は JSON でも読み取れる。どの `provenance` にも `is_table4_value_scope: "table4_listed_params_only"` を付ける。`table4` と `adjusted_table4` には次の 2 つも付ける。
    - `table4_listed_params`：列挙パラメータごとの表の値・実際の値・一致したか
    - `table4_scope`：この実験で選んだ値（`chosen_by_this_experiment`）、`paper_optimizations_implemented: false`、`full_reproduction: false`、`security_evaluated: false` など
  - `adjusted_from_table4` にも `is_table4_value_scope` を付ける。ただし既存の `results/params_table4-16-adjusted-n71.json` はこのキーを追加する前に保存したもので、上書きしていない。

### 8.1 実際の値と論文との違い（`results/params_table4-16-adjusted-n71.json`）

| 項目 | 論文 Table 4（`table4-16`） | 調整プリセット（`table4-16-adjusted-n71`） |
|---|---|---|
| r0, r1, r2 | 13, 9, 8 | 13, 9, 8（同じ） |
| **n** | **69** | **71**（唯一の変更） |
| L | 65536 | 65536（同じ） |
| log q, d, α, κ, l, λ | 60, 32, 4, 8, 3, 128 | 同じ（q = 1152921504606846869, δ = 2^15 も同じ選び方） |
| 容量 r0r1r2n | 64584（952 個不足） | 66456 |
| ゼロ詰め | —（表現できない） | **920 個**の R_q 元を f の末尾に 0 で詰める |
| 復元に要する件数の目安 r0·r1 | 117 | 117（n を変えても変わらない） |
| コミットメント（A.3 の式 r0·n·d·⌈log q⌉） | 式では 215280 B ≈ 210.2 KiB（表は 242KB） | 221520 B ≈ 216.3 KiB |
| 証明（A.3 の式に Lemma 5 の最悪上限を代入） | 式では 640752 B ≈ 625.7 KiB（表は 602KB） | 658800 B ≈ 643.4 KiB |
| βp = β1·r2·n·α·d | 7704936185856 | 7928267669504（< q/2 は満たす） |
| A.2 の健全性誤差式 | ≈ 2^-110.89 | ≈ 2^-110.85 |

- n を変えたので、A1, A2 の行数（MSIS の次元）、s1, s2, y1, y2 などの長さ、βp、サイズ式の値がすべて変わる。**Table 4 の 242KB / 602KB や安全性がこの設定にもそのまま当てはまるとは主張しない。** 上の表のサイズは本実装の式の値であり、論文の値と比べる対象ではない（表の値のままでも式と論文は一致していない。§2）。
- `checks()` の 6 項目（q ≡ 5 mod 8、κ < √(q/8)、β1, β2, βp < q/2、容量 ≥ L）はすべて満たす。ただしこれは実装が正しく動くための条件で、安全性の条件ではない。

### 8.2 n=71 を選んだ根拠と他の候補

1 つの値だけを増やして L=65536 を満たす最小値は次のとおり（`single_param_candidates`、テストで確認）。

| 変える値 | 最小値 | 容量 | ゼロ詰め |
|---|---:|---:|---:|
| r0: 13 → | 14 | 69552 | 4016 |
| r1: 9 → | 10 | 71760 | 6224 |
| r2: 8 → | 9 | 72657 | 7121 |
| **n: 69 →** | **71** | **66456** | **920** |

- n=70 では容量 65520 で、まだ 16 個足りない。
- n を選んだ理由：
  - 変更が 1 つで済み、ゼロ詰めが最も少ない（920 個、容量の約 1.4%）。
  - r0, r1, r2 を変えないので、Fig. 7 の折り畳みの形（チャレンジ c1, c2 の個数）と、構造化解法で必要な件数の目安 r0·r1 = 117 が論文の列と同じままになる。
- 検討したが採らなかった候補：
  - r0, r1, r2 のどれかを増やす：ゼロ詰めが 4016〜7121 個と多く、r0 か r1 を変えると必要件数 r0·r1 も変わる。
  - 複数の値を変えて容量をちょうど 65536 にする（例：r0=16, r1=8, r2=8, n=64）：ゼロ詰めは 0 だが、4 つの値すべてが表と異なり、論文の列から離れる。
  - L を容量 64584 以下に下げる：L=2^16 ではなくなるので、この列の規模の実験にならない。
- 論文の値 69 が誤植なのか、論文が別の扱い（L の定義の違いなど）をしているのかは確認できていない（§7）。したがって n=71 は「論文の意図した値」ではなく、実験のために選んだ値である。

### 8.3 安全性は未評価

- n を変えた設定について、hiding・知識健全性・MSIS の困難性（λ=128 を満たすか）は評価していない。n を増やしたからといって安全性が保たれる、あるいは上がる、とも主張しない。
- 乱数・定数時間性の扱いは §3 と同じで、研究用の試作である。

### 8.4 見積もり（実規模の実験は未実施）

実規模の `scale` は今回は実行していない。`estimate` の結果（`results/estimate_table4-16-adjusted-n71.json`、この Mac で実測した単価 × 演算回数）は次のとおり。

> この JSON は出自情報を追加する前に保存したもので、`preset`・`params`・`adjusted_from_table4` を含まない（上書きはしていない）。内容は `table4-16-adjusted-n71`（n=71、論文値ではない）の見積もりである。

| 項目 | 予測値 |
|---|---|
| 観測セッション数 | 119（r0·r1 = 117 ＋ 追加 2） |
| commit | 239.4 s |
| 1 セッション（証明＋検証） | 14.1 s |
| recover 1 回 | 2754.0 s |
| 合計（119 セッション＋recover 4 回） | 12928 s（約 3.6 時間） |
| メモリ | 静的 1379 MiB、トランスクリプト 1 件 15.1 MiB、合計 3328 MiB（約 3.2 GiB） |

- 参考までに、表の値のままの `table4-16`（実行は拒否される）の見積もりは合計 12468 s・3217 MiB で、n を 2 増やしたぶん約 4% 増えている。
- L=2^12 相当では、メモリの見積もり 355.5 MiB に対して実測の peak RSS は 516.5 MiB だった（§5）。同じ比率で見積もりを超えるなら約 4.8 GiB になるため、実行する場合は `--mem-gb` を 4 GiB（既定）より大きくすることを検討する。時間も recover 4 回（それぞれ件数が異なる）を一律 119 件として数えた粗い見積もりである。
- 実行する場合のコマンド（長時間。今回は未実行）：

```zsh
uv run --offline python -m cmnw24_ring.cli scale --preset table4-16-adjusted-n71 --budget 16000 --mem-gb 6 --out results/<新規名>.json
```

### 8.5 テスト（`tests/test_adjusted_params.py`）

- **RED**：テストを先に書き、実装前に実行した（`results/adjusted_red_run.txt`）。20 件中 16 件が失敗した（ERROR 14 件：`adjust_params` などが未定義、プリセット名が未登録、CLI の `--preset` に無い。FAIL 2 件：プリセット未登録、文書に記載なし）。残る 4 件は、論文の値・元のプリセット・元の表の拒否が変わっていないことを確かめる回帰テストで、最初から成功した。
- 実装後に 1 件、テスト側の誤りを直した：`adjust_params(base, "x", label="y")` は Python の引数の重複で `TypeError` になり、実装では防げない（防ぐ必要もない）ため、その確認を削除した。
- **GREEN**：新規 20 件と既存 78 件の計 98 件がすべて成功した（`uv run --offline python -m unittest discover -s tests -t .` で `Ran 98 tests` / `OK`）。
- 内容：
  - 期待値：r0..n・L・容量 66456・ゼロ詰め 920・導出値・`checks()`・コミットメント式
  - 差分：`table4_params(16)` との違いが n（69 → 71）だけであること
  - 元の表：`TABLE4[16]` とプリセット `table4-16` が変わらず、容量不足で拒否されること（乱数を引く前に）
  - ゼロ詰め：実規模の調整プリセットで `make_instance` が `commit` に渡す f の長さが 66456、末尾 920 個が 0 であること（commit 以降はモックで止める）
  - 1 値だけ変える候補の最小値とゼロ詰め数
  - `adjust_params` の入力検査：変更なし、未知の項目、元と同じ値、変更後も容量不足を拒否する
  - 小規模のプロトコル検証：容量不足の合成設定（tiny-d4 で L=9、容量 8）を同じ `adjust_params` で n=1 → 2 にして解消（容量 16、ゼロ詰め 7）。正直な証明の受理、y2 改ざんの拒否・除外、r0r1 件での f・s1・s2 の完全復元と自己検査、r0r1−1 件でのランク不足、同じ seed での再現性、`run_small` を確かめた
  - CLI：`params`（`table4` キーなし・`adjusted_from_table4` あり、元の `table4-16` は従来どおり）、`estimate`（実際に実行し、非論文値の注意を表示し、容量不足の注意は出さない）、`scale`（容量検査を通過して `run_scale` に n=71 の設定が渡る。重い本体はモック。元の `table4-16` は拒否）
  - `run_scale` の結果 JSON に `adjusted_from_table4` が入り、`table4_row` は入らないこと

### 8.6 再現方法

```zsh
uv run --offline python -m unittest discover -s tests -t . -v
uv run --offline python -m cmnw24_ring.cli params --preset table4-16-adjusted-n71
uv run --offline python -m cmnw24_ring.cli estimate --preset table4-16-adjusted-n71
```

## 9. optional exact CUDA / CuPy と bounded-memory 実験

### 9.1 実装と CPU oracle の関係

`--backend cpu` が既定であり、既存 CPU 実装・プリセット・過去の結果ファイルはそのまま残る。`--backend cuda` の `scale` は次の packed 実装を使う。

| ファイル | 役割 |
|---|---|
| `cuda_backend.py` | optional CuPy 初期化、厳密 uint64 積。CuPy がない／GPU が使えない場合は明示エラー |
| `packed_kernels.py` | 環行列積、gadget、P·e、B·P、Gauss–Jordan 消去の RawKernel |
| `packed.py` | packed statement/transcript/witness、Eq.(18)、Fig.7 の証明・独立検証・公開復元・自己検査 |
| `cuda_experiments.py` | 容量・資源検査、warmup/CPU比較、実験・pilot・少量 JSONL 進捗 |

大配列の係数は **ホスト NumPy / デバイス CuPy の uint64** で持つ。witness と計算中の行列タイルは GPU、全観測の RHS はホスト RAM に置く。環行列積は1 thread が1出力係数を担当し、内積と負巡回積の係数だけを走査する。内積方向は128要素ずつ処理し、復元の RHS は32列ずつ GPU に転送するので、全 RHS を VRAM に複製しない。

q64=2^64−59 と q60=2^60−107 の積は `__umul64hi` で128ビット積の上位64ビットを取得し、`2^k ≡ c (mod q)` を利用して折り畳む。carry も明示的に還元する。加算・減算にも overflow-free な mod q 演算を使い、浮動小数点・FFT は使わない。それ以外の法では GPU 上の厳密 double-and-add を使う。これは遅いが小規模 oracle 照合に使える。

P·center(e) は中心化した整数を int64 で合計すると一般には溢れるため、係数ごとの符号付き加減算を **mod q で逐次実行**する。整数の内積を最後に mod q とする元の数式と同じ値になる。B·P も同様に exact modular accumulation で計算する。

復元 API は `PackedProtocol(p).recover(stmt, transcripts)` で、真の witness は受け取らない。各観測を独立に検証し、拒否した観測を除外する。単元 pivot の逆元だけは公開の32係数を CPU `Ring.inv` で求め、行の normalize / eliminate は GPU で並列化する。`T·M=I` と **全行の `M·S=Y`** を検算する。m<K は大きな拡大行列を作らず計数で不足と判定する。単元 pivot が見つからない場合は CPU 版と同じ展開ランクの上限を使い、大規模で厳密判定できないときは `undecided` とする。

復元後の公開自己検査7項目（s1 の桁、t、s2 の桁、u、padding、A2 関係、受理した**全観測の完全 replay**）を実行する。真値との s1/s2/f 比較は、その後に実験 runner だけが行う。

### 9.2 RNG と P の再生成

CUDA 版のインスタンスと各セッションには NumPy `PCG64` / `Generator.integers` を使う。`integers(0,q,dtype=uint64)` は剰余による偏りを避けて一様にサンプルする。チャレンジ係数は [-κ,κ] の一様整数を mod q に写す。B と f、公開行列・評価点も元と同じ値域からサンプルする。RNG の種類、NumPy/Python バージョン、instance seed と session seed の規則を結果 JSON に記録する。**CPU 版の random.Random(seed) と同じ seed でも同じ配列にはならない。** 数式・次元・分布の選び方を保つ別の疑似乱数系列で、暗号用乱数ではない。

各トランスクリプトは P の代わりに公開 uint64 `p_seed` を保持する。P は `random.Random(p_seed).randbytes(size).translate(_CHI_TABLE)` で毎回再生成し、χ=(-1:1/4, 0:1/2, 1:1/4) を値+1の1バイトで持つ。独立検証者と replay は **その観測の seed から同じ P challenge を再生成して全検査を行う**。seed の変更は P challenge の変更である。seed と明示 P の二重指定・不正 seed は拒否する。CPU との相互照合用には明示 P も扱えるが、通常の CUDA runner は P を保持しない。従って814個の P 行列を RAM に蓄積しない。

### 9.3 メモリ設計・出力・資源制限

Table 4 L=2^20 の値は q=18446744073709551557, d=32, n=76, α=4, λ=128, l=2, r0=29, r1=28, r2=17。**L=1048576・容量1049104・padding528・K=812** を変えない。

814観測でのサイズと保守的な live-array モデル：

| 対象 | サイズ |
|---|---:|
| packed A1+A2（ホスト、必要時 GPU 転送） | 266,158,080 B ≈ 0.248 GiB |
| GPU witness s1+s2+f | 1,406,046,208 B ≈ 1.310 GiB |
| ホストの全 y1+y2 | 2,850,693,120 B ≈ 2.655 GiB |
| 再生成する P（1件のみ） | 21,168,128 B ≈ 20.19 MiB |
| 814×(812+814)×32 の消去拡大行列 | 338,832,384 B ≈ 0.316 GiB |
| 予測ホスト peak（入力・復元結果・転送等込み） | 9,116,489,728 B ≈ 8.49 GiB |
| 予測 GPU peak（同時に生存する配列・余裕込み） | 4,892,504,064 B ≈ 4.56 GiB |

パラメータ・出力の既存ファイル検査は CUDA 初期化前、メモリモデルと上限の比較は大きな割当前に行う。CUDA 初期化後は実際の空き RAM/VRAM も検査する。`--gpu-gb` は CuPy device memory pool のハード上限で、ドライバ/context・他プロセスの使用量は別。`--mem-gb` は既存と同じ RSS polling のソフト上限、`--budget` は SIGALRM である。予測値は全814件の実測 peak 保証ではない。後述の全814セッション実験では peak RSS 7.568305969 GiB を実測したが、これはこの実行での測定値であり、予測モデルの保証を意味しない。L12 の JIT/RSS 実測を受けてホストの固定余裕を512 MiBから1 GiBに増やしたため、初期の v1/v2 pilot JSON の見積もりとはこの点が異なる。

`--out` は CUDA では必須。結果 JSON と `<out>.progress.jsonl` を排他的に新規作成し、各段階・セッション・消去・apply・replay の進捗を flush/fsync する。SIGKILL でも最後の JSONL 行で到達段階を確認できる。通常の予算超過は未達として最終 JSON に残す。**進捗は checkpoint ではなく再開機能はない**。保存するのは小さな summary／タイミング／真値比較の bool だけで、witness・モデル配列・RHS・P をディスクに dump しない。CuPy/NVRTC のコンパイルキャッシュも repo 内の `.cuda-cache/` に限定する。

### 9.4 実 GPU での測定（RTX 5060 8 GiB / WSL / Python 3.11.15 / CuPy 14.2.0）

以下は2026-11-29の独立実行。CUDA runtime の検出値は12090。JITやファイル同期等を含む経過時間と、warmup 後の演算時間を区別する。

**完全経路：** `results/table4_cuda_L12_seed0_v1.json` と同名 `.progress.jsonl`。

- Table 4 L=2^12 の実パラメータで20件すべてを受理した。
- 5件では両層不足、17件では s1 のみ完全一致、18件では s1/s2/f が完全一致・自己検査7項目成功。
- 改ざん1件+正直20件からの独立復元では index 0 の改ざんだけを除外し、全一致・全自己検査成功。
- 全実行約15.14秒、peak RSS 707,883,008 B（約675 MiB）。過去の CPU 結果とは実行機・乱数系列が異なるため、これらの総時間比を backend の純粋な速度比とはしない。
- 中間規模も `results/table4_cuda_mid_d32_seed0_v1.json` に保存した。

**実寸 pilot（先行実行）：** `results/table4_cuda_L20_pilot_seed0_v4.json` と同名 `.progress.jsonl`。v1 は1セッション、v2/v3 は3セッションの先行試行として保持した。v4 ではホスト固定余裕を増やした状態で、pivot 計時から進捗 fsync の待ち時間を分離した。これは後述する全814セッションの本実験とは別の実行である。

| 測定 | 実測 |
|---|---:|
| インスタンス生成（L=2^20、padding528） | v4: 6.021秒 |
| 証明、3件それぞれ | 0.276 / 0.243 / 0.256 秒 |
| 独立検証、3件それぞれ | 0.368 / 0.300 / 0.316 秒 |
| K=812, m=814 の拡大行列で3 pivot | 計算0.0746秒、進捗I/O込み0.0985秒 |
| 4×812 と 812×32 の環行列 apply | 0.00431秒 |
| pilot 全体 | 10.08秒 |
| peak RSS | 1,382,502,400 B ≈ 1.29 GiB |
| 進捗地点で観測した GPU pool 最大値 | 2,137,338,880 B ≈ 1.99 GiB |

3件すべて受理。y2 改ざんは eval_y2/A2/N、γ 改ざんは gamma_const/N で拒否。3件からの公開復元は両層で正しく計数不足を返す。消去サンプルでは全814行で単位 pivot 列を検算し、apply の1出力を CPU `Ring.dot` で独立照合した。消去サンプルは公開ランダムな実寸行列の3 pivot であり、実観測行列の全812 pivot を処理したものではない。

同じ pilot 内の warmup 後の **8×32 と32×8（d=32）の exact 環行列積** は CPU oracle 0.04503秒、GPU resident 0.000228秒、転送込み0.000430秒。CPU/GPU 結果は完全一致し、この workload では約197倍（resident）／105倍（転送込み）だった。単純な host-list 要素積の速度比ではない。

seed 0 instance timing の先行 pilot v2 は **6.247秒**、v4 は **6.021秒**。完全 scale の `completed=true` は、4ケースの期待 status・layer status・consistency・truth・自己検査をすべて満たした場合に限る。境界 case 不一致や未決定・self-check 失敗は clear validation error として失敗終了し、completed は false のまま残す。negative extra と K=812 未満の計画も事前拒否する。

3 pivot からの外挿は逆行列の消去部分約20.2秒、4行の apply からの全幅外挿は約141.6秒（内積幅も812→814に補正）。ただし左逆の全検算・全行整合性・再検証・replay・I/O等を含まない。3セッションの平均から814セッションの生成+検証だけを単純外挿すると約8.0分になる。完全経路は境界ケース・完全復元2回・replayも含むため、これを全実験時間として使わない。**pilot時点では全規模の結果は未測定だったが、その後 §9.4 の全814セッション実験を完了した。**

### Table 4 L=2^20 CUDA 全規模実験（seed 0）

実行結果・段階ログ・provenance：

- `results/table4_cuda_L20_seed0_full_v1.json`（summary 69,764 B）
- `results/table4_cuda_L20_seed0_full_v1.json.progress.jsonl`（2,317行、450,307 B）
- `results/table4_cuda_L20_seed0_full_v1.provenance.json`（source SHA-256 15ファイル分）

provenance に記録された実行時点の branch は `feat/table4-l20-cuda`、実装は未コミット。実装は launch 前に凍結され、15ファイルのhashは observation generation 中に取得され、終了時に変更がないことを確認した。これは launch 前の source/file capture や網羅的な attestation を意味しない。source hash一覧は provenance JSON を参照。結果・progress・provenance のいずれにも witness/model 配列のdumpはなく、small summary・timing・recovery outcomeだけを保存した。

**パラメータと生成・検証**

- L=1,048,576 個の R_q 元、d=32、q=2^64−59=18,446,744,073,709,551,557、r0=29, r1=28, r2=17, n=76, α=4。capacity=1,049,104 なので padding=528。計数下界 K=r0·r1=812。
- seed 0、全814セッションを生成し**814/814件を独立検証が受理**した。y2 改ざん検査と γ 改ざん検査はどちらも拒否：それぞれ `false`（y2: `eval_y2, A2, N`; γ: `gamma_const, N`）。
- session transcript 生成・検証には NumPy PCG64 系列を使い、CPU `random.Random(seed)` の系列とは異なる。疑似乱数の種類、各 seed、Python/NumPy版は JSON に記録した。P はセッションごとの公開 seed から再生成する。

**公開情報だけによる復元の結果**

| case | 入力 | 結果 | truth / 検査 |
|---|---:|---|---|
| `below_r0` | 28 | `rank_deficient`、s1/s2 とも未決定 | — |
| `below_r0r1` | 811 | `rank_deficient`、s1 は決定 | s1 一致、桁・t 検査成功。s2/f は未決定 |
| `exactly_r0r1` | 812 | `recovered` | s1/s2/f 完全一致、7自己検査成功 |
| `all_plus_tampered` | 815（γ改ざん1 + 正直814） | `recovered` | index 0 の改ざんのみ拒否、残る814を使用。s1/s2/f完全一致、7自己検査成功 |

7自己検査は s1/s2 の digit range、t/u の再計算、padding zero、A2 relation、受理された全観測の完全 replay。`exactly_r0r1` と `all_plus_tampered` は両層の `consistent=true` も記録した。

**時間・資源**

| 項目 | 実測 |
|---|---:|
| instance | 6.145985918 s |
| `exactly_r0r1` recovery | 653.975989415 s（verify 240.222216454 s、solve 138.114791485 s、self-check/replay 275.268205654 s） |
| `all_plus_tampered` recovery | 634.861380773 s |
| 全体 | 2006.763428076 s = 33.4460571346 min（約33分26.76秒） |
| peak RSS | 8,126,406,656 B = 7.568305969 GiB |
| progress地点で sampled GPU used | 2.618965149 GiB |
| progress地点で sampled CuPy pool | 3.471940041 GiB |

GPU値は進捗イベント地点でのサンプルであり、連続的な**全デバイス peak 保証ではない**。実行コマンド：

```zsh
uv run --offline --extra gpu python -m cmnw24_ring.cli scale --preset table4-20 --backend cuda --extra 2 --seed 0 --budget 7200 --mem-gb 16 --gpu-gb 5 --out results/table4_cuda_L20_seed0_full_v1.json
```

**範囲と解釈**：これは Table 4 の厳密再現や安全性評価ではない。HNF 最適化、Fiat–Shamir は未実装で、hiding・知識健全性・MSIS 安全性を主張しない。必要観測数の812は y のみを使う構造化解法の計数条件であり、一般の公開情報から秘密を復元する最小件数の下界ではない。結果はseed 0 の1試行で、CPU記録と乱数系列も異なる。

### 9.5 実行方法

```zsh
# repo の .venv に optional 依存だけを追加（global Python は変更しない）
uv sync --python 3.11 --extra gpu  # cupy-cuda12x と NumPy を repo の .venv に導入

# CPU+GPU テスト。GPU が未導入/使用不可なら CUDA テストのみ skip
uv run --extra gpu --python 3.11 python -m unittest discover -s tests -t . -v

# 中間規模の完全経路（出力は必ず新規名にする）
uv run --extra gpu --python 3.11 python -m cmnw24_ring.cli scale --preset mid-d32 --backend cuda --budget 120 --mem-gb 2 --gpu-gb 1 --out results/<新規名>.json

# 実寸 L=2^20 の実用 pilot。全814件の実行は開始しない
uv run --extra gpu --python 3.11 python -m cmnw24_ring.cli pilot --preset table4-20 --backend cuda --sessions 3 --seed 0 --budget 600 --mem-gb 16 --gpu-gb 5 --out results/<新規名>.json
```

完了した seed 0 の全規模実験の再現コマンド（結果ファイルは上書きしないこと）：

```zsh
uv run --offline --extra gpu python -m cmnw24_ring.cli scale --preset table4-20 --backend cuda --extra 2 --seed 0 --budget 7200 --mem-gb 16 --gpu-gb 5 --out results/<新規名>.json
```

CPU を明示したい場合は従来コマンドに `--backend cpu` を付ける。CPU の `estimate` は従来実装専用の見積もりで、CUDA 性能予測には使わない。

### 9.6 追加テストの範囲

- 最初に packed integration／P 再生成と preflight／CLI の未実装テストを実行して RED を確認し、GREEN にした。seed の形式検査も拒否理由の不一致で RED を確認してから実装した。
- tiny は CPU の同じ statement・全公開 challenge から GPU 証明が全メッセージ一致することを照合する。mid-d32 の q60/q64 は GPU が生成した statement と witness をテスト内でのみ CPU 形式に変換し、CPU verifier と CPU replay で独立確認する。
- 完全 s1/s2/f 一致、7自己検査、partial/counting、反復行、過剰決定の不整合、各公開メッセージの改ざん、seed 改ざんを検査する。
- q60/q64 で合計8434積を Python 多倍長整数と再照合し、q−1・高ビット・carry を含む。4097環積の chunk をまたぐ累積、疎な負巡回折り返し、int64 を超える中心化 projection/B·P を独立 oracle と照合する。
- 短い時間予算で未達 summary と JSONL が残ること、既存出力を上書きしないこと、CPU default の入口が変わらないことを検査する。CUDA unavailable を CPU に置き換えるテスト用 mock は使わない。
- 極端に短い期限が context manager の `yield` 前に切れた場合の signal handler 復旧漏れも RED を確認して修正した。通常の CPU 実験の計算・パラメータには変更を加えていない。
- フル scale 完了 gate のfocused testsを含めて **115 tests に失敗なし**。CUDA 環境では1件skip、CuPy/NumPy extra なしの CPU-only 実行ではCUDA関連11件のみskip。CPU oracle との exact 比較も実 GPU 上で独立に再実行した。
