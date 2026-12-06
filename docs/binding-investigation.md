# 基本方式コミットメントの binding 小規模調査（§3.1 Def. 3 / §4 / Appendix D）

対象は `cmnw24_recovery/` の §4 基本コミットメントだけである（環方式・Table 4/5・SLAP は対象外）。
実装は `cmnw24_recovery/binding.py`、独立検査は `cmnw24_recovery/independent.py`、CLI は `cmnw24_recovery/binding_cli.py`、テストは `tests/test_binding.py` と `tests/test_binding_cli.py`。

> **主張しないこと**
> - 実用パラメータでの安全性・攻撃可能性について何も主張しない。扱うのは q=5, 7 程度の極小設定である。
> - 探索は **正規 opening**（Commit が作る G^{-1} の桁表現）だけに限る。非正規の有効 opening や SIS 一般を網羅したとは主張しない（出力 JSON の `search_scope = "canonical_openings_only"`）。
> - 手選びの弱い A の例は、random Setup に対する攻撃成功を示さない。
> - 乱数は再現用の `random.Random` で、暗号用ではない。

## 1. 論文との照合

`../CMNW24.pdf` を `pdftotext -layout` で変換した結果と、`paper-reference.txt` の該当箇所が一致することを確認した（PDF のページ番号は pdftotext のページ区切りで数えた値）。

| 箇所 | 内容 | 本実装での読み |
|---|---|---|
| §3.1 Definition 3（PDF p.11） | pp ← Setup の後、A(pp) が (C, (f, st, s), (f′, st′, s′)) を出し、f ≠ f′ かつ Open(pp, C, f, st, s) = Open(pp, C, f′, st′, s′) | 基本方式の slack は ⊥。「両方の Open が 1」を勝利条件とする（両方 0 の自明な一致は数えない） |
| §4 Open（PDF p.15） | (I_{κτ}⊗A)s_0 = t、G s_j = (I_{r^{j+1}κnτ}⊗A)s_{j+1}、G s_ℓ = f、‖s_j‖ ≤ β | 2 番目の式の I_{r^{j+1}κnτ} は列数が合わない。関係 R と同じ I_{r^{j+1}κτ} を使う（既存 `scheme.py` と同じ） |
| Appendix D（PDF p.51） | j* = (29) を満たす最大の j。G s_{0,j*} ≠ G s_{1,j*} より s_{0,j*} − s_{1,j*} が (I⊗A) の SIS 解 | (28) の (I_{rκτ}⊗A)s_{b,0} = t は §4 の I_{κτ} と食い違う。(29) の I_{r^jκnτ} も列数が合わない。どちらも I_{κτ}, I_{r^jκτ} として計算する |

Theorem 4 は SIS_{n,rnα,q,β′}（β′ ≥ 2β）の困難性を仮定する。極小パラメータではこの仮定が成り立たないので、binding が破れても論文と矛盾しない。

## 2. binding 成功の判定（`judge_binding`）

Setup が出した同じ A と同じ t に対し、次をすべて満たす場合だけ `binding_broken = true` とする。

1. 2 つの opening の f が Z_q^L で異なる（mod q で比較。`[1,0]` と `[6,5]` は同じ f）。
2. `scheme.open_check` が両方を受理する。
3. `independent.independent_open_check` が両方を受理する。§4 の各式を、Kronecker 積の**密行列を定義どおりに組み立てて**整数のまま掛け、最後に mod q で比べる。`scheme.py` と `kron.py` は使わない。ノルムは mod q で縮めず、整数のまま ‖·‖∞ ≤ β を見る。
4. `independent.sis_collision_check` が Appendix D の帰着を具体的に実行して成功する。具体的には、j* で G の値が異なること（j* < ℓ なら次の層の (I⊗A) の値が異なること）、Δ ≠ 0、(I⊗A)Δ ≡ 0、‖Δ‖∞ ≤ 2β、および長さ rnα の非零ブロックが A Δ_blk ≡ 0 を満たすことを確かめる。

次の場合は成功にしない（`reason` に理由を記録）。

| reason | 状況 |
|---|---|
| `same_f` | 同じ f で s だけが異なる有効 opening（例: A=[[1,2,0,0,0,0]] で s=(0,1,0,…) と (2,0,0,…)） |
| `invalid_opening_0/1` | 短い非零 kernel を足しただけで G s ≠ f になるもの、別の t の opening、形の不正なもの |
| `checker_disagreement_0/1` | open_check と独立検査の結論が食い違う（実装の誤りを示す） |
| `sis_check_failed` | 上の 4 が満たされない |
| `independent_check_too_large` | 密行列が上限（`DENSE_ENTRY_CAP` = 4×10^6 成分）を超えるので検査しない |

## 3. Setup の種類

| `setup.kind` | 由来 | 成功率に数えるか |
|---|---|---|
| `random_setup` | `scheme.setup` と `random.Random(seed)` による一様乱数の A。seed を記録する | 数える |
| `adversarial_weak_A` | 攻撃者が意図的に選んだ A（Setup の出力ではない） | 数えない（`survey` は受け付けない） |

## 4. 手選びの極小例（`example`）

q=5, r=2, n=κ=τ=1, ℓ=0, δ=2 とする。このとき α=3, L=2, β=δ=2。A=[[1,1,0,0,0,0]] は**意図的に弱い A**で、第 1 列と第 2 列が等しい。

- f=[1,0], s=[[1,0,0,0,0,0]]: G s = (1+0+0, 0) = (1,0)、A s = 1。
- f′=[2,0], s′=[[0,1,0,0,0,0]]: G s′ = (2, 0)、A s′ = 1。
- t=[1] に対して両方の opening が有効（open_check と独立検査の両方が受理）。
- Appendix D の計算: j*=0, Δ = (1,−1,0,0,0,0), A Δ = 0, ‖Δ‖∞ = 1 ≤ 2β = 4。
- z=0 での評価値は 1 と 2。ℓ=0 の評価証明（チャレンジなし、R_0 の確認だけ）は両方受理される。

これは手選びの極小例であり、random Setup に対する攻撃成功を示さない。

## 5. ゲーム A とゲーム B

### ゲーム A（公開パラメータだけ）

攻撃者 `canonical_collision_search(p, A, cfg)` は params と A だけを受け取る。f を辞書順（`lex`）または乱択（`random`、`search_seed` 指定、重複なし）で列挙し、Commit で求めた t の辞書を作って衝突を探す。正規 Commit は q^L 個の f を q^{κnτ} 個の t に写し、L > κnτ である。そのため q^{κnτ}+1 個の異なる f を調べれば、**どの A でも必ず衝突する**（鳩の巣原理）。極小設定で binding が「普遍的に」破れる理由はこれである。`survey` はこの状況を random Setup の複数 seed で実際に確かめる実験である。

### ゲーム B（補助情報つき）

1. runner が random Setup、乱数の witness f、評価点 z、statement (A, t, X, u) を作る。
2. 検証者は自分の乱数（`verifier_seed`）で毎回新しいチャレンジを選び、honest prover と r^ℓ + extra 回対話する（`run_interactive`）。`--tamper` を指定すると、その番号の transcript の y_0 をノルム上限を超える値に書き換えて、公開チャネル上の改ざんを模擬する。
3. 攻撃者 `game_b_attack(view, cfg)` は `PublicView`（params, A, t, X, u, transcripts のコピー）だけを受け取る。既存の `recovery.recover` を呼び、**その戻り値だけ**を自分の opening として使う。そのうえで、観測した t に対する f′ ≠ f_rec の正規 opening を探す。
4. runner は、攻撃者が申告した t ではなく**自分が持つ観測済みの t** に対して `judge_binding` を実行する。
5. 最後に runner だけが真の f・s と比較する（`truth_check`）。攻撃側の結果には `truth_check` を含めない。

知識の境界はテストで確かめている。確かめている内容は次のとおり。

- `PublicView` のフィールドが上の 6 つだけであること。
- view の中に `Witness` や `Opening` が無いこと。
- 収集側のリストを後から書き換えても view が変わらないこと。
- `game_b_attack` の引数が `(view, cfg)` だけであること。
- `recover` を差し替えると攻撃者の opening も差し替えた値に変わること。偽の opening は独立検査で落ちる。
- 復元に失敗したら探索をしないこと。

## 6. 評価 binding の観測

`evaluation_binding_observation` は τ=1 かつ κn=1 の一変数スカラー評価（§6 / Lemma 13）だけを扱う。τ>1 は `not_applicable_tau_gt_1`、κn>1 のブロックベクトル評価は `not_applicable_block_vector` を返す。いずれも既存の `judge_binding` によるコミットメント binding 判定は変えない。

- 攻撃者は評価点の候補を出すだけである。チャレンジは指定できない。`run_interactive(params, stmt, prover, verifier_rng)` はチャレンジを外から受け取らず、検証者が実際に送ったチャレンジを transcript に記録する。攻撃者が自分で選んだチャレンジで作った accepting transcript を再生しても拒否されることを、テストで確認している。
- 同じ点で u ≠ u′ となり、新しいチャレンジによる 2 回の対話が両方受理された場合だけ `observed_distinct_values_both_accepted` とする。これは**その回の観測**であり、繰り返しで評価 binding の定義を満たすかは別問題である。
- 係数列が異なっても、調べた点では値が一致することがある。Z_q の全点を調べて一致した場合は `same_function_all_points` とする（例: q=3 で z と z^3）。上限内の点だけで一致した場合は `no_distinguishing_point_within_cap` とする。どちらも観測には数えない。

## 7. 結果の区別

| `outcome` | 意味 |
|---|---|
| `binding_broken` | 第 2 節の判定に合格（実験上の成功） |
| `claim_rejected_by_checks` | 攻撃者は候補を出したが、独立判定で不合格 |
| `exhausted_no_collision` / `exhausted_no_second_opening` | 候補空間を全部調べても見つからない（失敗） |
| `candidate_budget_exhausted` | 候補数の上限に達した（予算切れ） |
| `time_limit` | 時間制限に達した（ゲーム B では `phase` に段階を記録） |
| `recovery_failed` | ゲーム B で `recover` が `recovered` 以外を返した（`attack.recover_status` に `rank_deficient` / `no_valid_transcripts` などを記録） |
| `not_run_time_limit` | `survey` の全体時間制限により、その試行を実行しなかった |

`survey` の `success_rate` は「`binding_broken` の試行数 / 全試行数」である。予算切れ・時間切れ・未実行も分母に含める。`setup_seeds`、`trials`、`counts`、試行ごとの結果を同じ JSON に保存する。

## 8. 暴走防止

- 実行前に `estimate_search` の見積もりを表示する。表示する値は、q^L（4096 ビットを超える場合は JSON でも log2 だけ。画面では 2^64 以上を 2^x 表記）、t の空間 q^{κnτ}、鳩の巣上限、誕生日の目安（t がほぼ一様と仮定した値。`log2_birthday_estimate` に log2 を常に記録し、2^1000 を超える場合は `birthday_estimate` を null にして桁あふれを避ける）、予定候補数、Commit の乗算回数、辞書のメモリの粗い目安、独立検査が可能かどうかである。
- 候補数の上限 `--max-candidates`（既定 10^5）。10^7 を超える値は `--allow-large` を明示しない限り拒否する。
- 1 試行の時間制限 `--time-limit`（必須の正の有限値、既定 60 秒）と、`survey` 全体の時間制限 `--total-time-limit` を設けた。時計は `time.perf_counter` で、SIGALRM を使わないので Windows でも動く。
- **時間制限はソフトである**（CLI の見積もり表示と JSON の `time_limit_is_soft` / `time_limit_note` にも出す）。判定するのは候補ごと、収集のセッションごと、`recover` の前後だけである。`recover`、1 回の Commit、witness の生成、独立検査の密行列の構築といった単発の処理には**ハードな中断がない**。そのため実際の所要時間は制限を超えうる。必要なら OS 側（`timeout` コマンドやジョブスケジューラ）でプロセスごと止めること。
- ゲーム B では `--time-limit` を「収集 + recover + 探索」全体の予算として扱う。`recover` が終わった時点で経過時間を差し引き、期限を過ぎていれば探索に進まない（`attack.status = "time_limit"`, `attack.phase = "after_recover"`）。残っていれば、その残り時間だけを探索に渡す。`recover` の所要時間（`recover_clock_seconds`）も記録する。
- ゲーム A/B の前に `resource_preflight` が witness、全 transcript 層、コピー・recover 作業領域、探索辞書、独立検査、session 数を概算し、`MAX_RESOURCE_BYTES`（既定 2 GiB）を超える設定を生成・探索前に拒否する。これは Python オブジェクトサイズや `recover` 内部の行列を完全には予測できず、メモリ上限の絶対保証ではない。指数が大きい場合も巨大整数を作る前に拒否する。
- survey は Setup を 1 件ずつ生成し、全体時間予算を各試行に配分する。期限切れ後の Setup 生成をせず、未実行試行を個別の巨大な一覧にはしない（母数は `trials` に保持）。
- 評価点は遅延生成し、ユニーク点数に加えて消費点数にも上限を設ける。重複のみを返す無限 iterator でも停止し、q が 2^61 程度でも Z_q 全体のリストは作らない。
- `survey` の試行数は 10^5 以下、`--progress-every` は 0 以上に制限する。
- `--progress-every N` で N 候補ごとに中間結果を出す（`survey` は試行ごと）。中間結果は標準出力と `<out>.progress.jsonl` に書く。
- PublicView のコピー完了後にも残り時間を確認し、期限切れなら `recover` を開始しない。時間制限は引き続きソフトで、単発コピー自体を中断するものではない。
- `--out` とその progress ファイルのどちらかが既に存在する場合は、何も書かずに終了する。書き込みは `open(..., "x")` で行い、既存の結果を上書きしない。設定が不正な場合は、ファイルを作る前に終了する。

## 9. CLI の使用例

リポジトリのルートで実行する。

```zsh
# 見積もりだけ
uv run --offline python -m cmnw24_recovery.binding_cli estimate --q 7 --r 2 --ell 2 --delta 2 --max-candidates 100000
# 手選びの弱い A の例
uv run --offline python -m cmnw24_recovery.binding_cli example
# ゲーム A（random Setup、seed 0）
uv run --offline python -m cmnw24_recovery.binding_cli game-a --q 7 --r 2 --ell 1 --delta 2 --setup-seed 0
# ゲーム A（攻撃者が選んだ弱い A。adversarial_weak_A と記録される）
uv run --offline python -m cmnw24_recovery.binding_cli game-a --q 5 --r 2 --ell 0 --delta 2 \
    --weak-A-json '[[1,1,0,0,0,0]]' --weak-A-note "columns 1,2 equal"
# random Setup の複数 seed 調査
uv run --offline python -m cmnw24_recovery.binding_cli survey --q 7 --r 2 --ell 1 --delta 2 \
    --trials 100 --time-limit 30 --total-time-limit 3600 --out results/binding_survey_q7_r2_l1_v1.json
# ゲーム B（seed から setup/witness/verifier/評価用 verifier の seed を seed, seed+1, seed+2, seed+3 と決める）
uv run --offline python -m cmnw24_recovery.binding_cli game-b --q 7 --r 2 --ell 2 --delta 2 --seed 0 --extra 20 \
    --tamper 1 --time-limit 600 --out results/binding_gameb_q7_r2_l2_seed0_v1.json
```

その他の指定: `--n --kappa --tau --gadget-layout`、`--order random --search-seed S`、`--progress-every N`、`--eval-max-points N`、`--verifier-seed`。

保存する JSON には次を含める。パラメータ（α, L, β）、seed 一式、探索設定、見積もり、`search` の件数と時間、claim（両 opening）、`judge`（両検査と SIS の詳細）、`evaluation`、`counts`、`scope_note`、`run_info`（argv、Python のバージョン、プラットフォーム、時間）。時間は `search_seconds`（探索部分）、`wall_seconds`（runner 全体）、`wall_seconds_cli`（CLI 全体）を分けて記録する。

## 10. 実験 PC での手順

1. `git status` で作業ツリーを確認し、`git rev-parse HEAD` を控える。
2. `uv sync`（CPU のみ。依存の追加はない）を実行してから、`uv run --offline python -m unittest discover -s tests -t . -v` を実行する。
3. `estimate` で q^L、鳩の巣上限、予定候補数、メモリの目安を確認する。予定候補数が大きい場合は、まず `--max-candidates` と `--time-limit` を小さくして pilot を実行し、候補 1 件あたりの時間を測る。
4. 本実行では `--out results/<新しい名前>.json` を指定する。既存の名前は拒否される。`--progress-every` を指定し、中間結果を `.progress.jsonl` に残す。
5. 終了後、JSON の `outcome` / `counts` / `setup_seeds` / `run_info` と progress を照合し、条件・seed・件数・時間とともに記録する。実行中にソースを編集しない。
6. 大きな q や ℓ では、独立検査が `independent_check_too_large` で止まることがある。その場合は成功として扱わない。

## 11. このリポジトリでの確認（2026-12-02、macOS、CPU のみ）

- `tests/test_binding.py` と `tests/test_binding_cli.py`: 76 件が通過した（大きい q=2^61−1・κnτ=128 で、列挙・密行列・巨大な浮動小数点を作らないことの回帰テストを含む）。全体の CPU テストは 245 件が実行され OK。skip 24 件はすべて CUDA GPU または numpy が必要な既存テストで、GPU テストは実行していない。
- CLI の smoke は一時ディレクトリに出力し、`results/` には保存していない。結果は次のとおり。
  - `example`: 第 4 節の値を確認した。
  - q=7, ℓ=1 の `survey`（5 seed）: 5/5 が `binding_broken`。
  - q=7, ℓ=2 の `game-b`、seed 0、extra 4、1 件改ざん: `recovery_failed`（`rank_deficient`）。
  - 同じ設定で extra 20、seed 0/1: 改ざんした 1 件を除外したうえで復元し、`binding_broken`。評価の観測も両方受理された。
  - 候補上限 5: `candidate_budget_exhausted`。時間制限 1 µs: `time_limit`。
- 長時間・大規模の実験は実行していない。

## 12. 実験用PC（WSL）での小規模攻撃記録

2026-12-02、記録された HEAD は `36233fb9e5a05ae326380160072d6336c98113e9`（`main`）。WSL2/Linux、Python 3.11.15、CPU のみで、依存は隔離した Python 標準ライブラリ環境を使用した。設定は q=7, n=κ=τ=1, r=2, δ=2, α=3、block gadget。Game A は ℓ=1, L=4、random Setup の seed 0〜4。Game B は ℓ=2, L=8、seed 0/1、extra=20、transcript index 1 を改ざん。全試行に候補上限 100,000、ソフト時間予算 10 秒/試行、OS subprocess のハード上限 20 秒、評価点上限 7 を指定した。

| ケース | 結果 | 候補数 | CLI 全体 `wall_seconds_cli` | subprocess 経過（起動込み） |
|---|---:|---:|---:|---:|
| A seed 0 | binding_broken | 3 | 0.0031 秒 | 0.0637 秒 |
| A seed 1 | binding_broken | 4 | 0.0030 秒 | 0.0637 秒 |
| A seed 2 | binding_broken | 3 | 0.0028 秒 | 0.0638 秒 |
| A seed 3 | binding_broken | 5 | 0.0028 秒 | 0.0637 秒 |
| A seed 4 | binding_broken | 5 | 0.0029 秒 | 0.0637 秒 |
| B seed 0 | binding_broken | 7,209 | 0.0987 秒 | 0.1638 秒 |
| B seed 1 | binding_broken | 5 | 0.0069 秒 | 0.0636 秒 |

A は 5/5、B は 2/2 で、いずれも異なる f の両 opening が通常 verifier と独立検査に受理され、SIS 検査も成功した。全 7 試行で評価 binding の観測は `observed_distinct_values_both_accepted`。A の評価点 z=0 の値は seed 順に (1,2), (0,3), (1,2), (2,4), (0,4)。各 opening の評価対話はチャレンジ 1 個ずつだった。B は両 seed とも公開 transcript から真の f,s を復元し、改ざん index [1] を除外。別 opening の f は真の f と異なり有効だった。B の z=0 の値は seed 0 が (1,5)、seed 1 が (6,4)、各 opening に検証者チャレンジ 2 個ずつを使った。

時間は指標の範囲が異なる。表の `wall_seconds_cli` は各結果 JSON 内の CLI 全体計測、subprocess 値は summary の `subprocess_elapsed_s` でプロセス起動を含む外側計測であり、探索時間そのものではない。ソフト予算を超えた試行はない。

この設定では Game A の正規 f 候補は q^L=7^4=2,401 個ある一方、commitment 値は 7 通りしかない。異なる f を最大 8 個見るだけで鳩の巣原理により衝突が保証されるため、今回の 3〜5 候補での衝突は極小設定の性質である。この保証は Game A の任意の公開 A に対するもの。Game B は固定された観測 t に対する第二 opening の探索で、同じ保証を持たず、候補数や時間を Game A と単純比較できない。いずれも正規 opening の列挙を基準にした小規模実験であり、新しい witness 補助攻撃、CMNW24 の実用パラメータへの攻撃、または安全性証明の反例を意味しない。`random.Random` は再現用にすぎず、暗号学的乱数ではない。成功数には独立検査を含む全 7 試行だけを数えた。

provenance は実行前に両 package のトップレベル Python モジュール、`pyproject.toml`、`uv.lock` の 33 ファイルについて hash を記録し、summary で実行後も一致したと確認している。これは記録された範囲の確認であり、全ファイルの完全な attestation ではない。binding-focused tests は 102 件 pass、0 skip をこの記録作成時に再確認した。これは今回の実行での全 CPU テスト再実行を意味せず、GPU テストも実行していない。

成果物（既存結果は不変）: [summary](../results/binding_small_q7_v1.summary.json) · [provenance](../results/binding_small_q7_v1.provenance.json)。個別試行: [A seed 0](../results/binding_small_q7_v1_gamea_seed0.json)、[A seed 1](../results/binding_small_q7_v1_gamea_seed1.json)、[A seed 2](../results/binding_small_q7_v1_gamea_seed2.json)、[A seed 3](../results/binding_small_q7_v1_gamea_seed3.json)、[A seed 4](../results/binding_small_q7_v1_gamea_seed4.json)、[B seed 0](../results/binding_small_q7_v1_gameb_seed0.json)、[B seed 1](../results/binding_small_q7_v1_gameb_seed1.json)。

## 13. 拡大した極小設定での追加調査（2026-12-02、WSL）

記録された HEAD は `36233fb`（`main`）。WSL2/Linux、Python 3.11.15、CPU のみ、隔離した標準ライブラリ環境で実行。全試行で r=2, ℓ=3, δ=2, κ=τ=1、block gadget。q=31 は n=1, L=16, α=5、q=127 は n=2, L=32, α=7。Game A は seed 0〜2、Game B は seed 0/1、各プロファイル5試行、2設定合計10試行（seed 0 の A/B は pilot だが10件の内数）。B は extra=40（48 sessions）、transcript index 1 を改ざん。探索順は重複なしの random（A の探索 seed は 10000+seed、B は 20000+seed）。候補上限100,000、ソフト時間15秒/試行、外側 subprocess ハード上限30秒、評価点上限7。pilot の最長は2.87015秒で、その後の6試行も完了した。

| profile / game | seed | 結果 | 候補数 | CLI秒（JSON） |
|---|---:|---|---:|---:|
| q=31, n=1, A | 0 / 1 / 2 | 3件とも binding_broken | 10 / 6 / 10 | 0.00517 / 0.00512 / 0.00552 |
| q=31, n=1, B | 0 / 1 | 2件とも binding_broken | 114 / 24 | 0.02028 / 0.01738 |
| q=127, n=2, A | 0 / 1 / 2 | 3件とも binding_broken | 311 / 295 / 322 | 0.03517 / 0.03604 / 0.03626 |
| q=127, n=2, B | 0 / 1 | 2件とも binding_broken | 31,660 / 4,816 | 2.87015 / 0.45737 |

全10件で f が異なる両 opening は通常 verifier と独立 dense checker に受理され、SIS 検査も成功（全件の SIS norm=1、bound=4）。B は4/4で公開情報から f,s を復元し、改ざん [1] を除外、第二 opening の f は真値と異なることを runner が確認した。q=31 の全5試行の評価観測は fresh challenge 3 round ずつで両方受理。q=127 は評価拡張未実装のため `not_applicable_block_vector`（失敗・成功の判定ではない）。q=127 B の2.87015秒と0.45737秒は recover・探索・検査を含む CLI 全体であり、kernel単体時間ではない。summary の該当集計は CLI 3.48847秒、subprocess 4.09407秒（起動込み）で、別の計測範囲として扱う。resource preflight の B_bytes は123,632,640（q=31）/248,139,360（q=127）だが、モデル上の見積もりで実測RAMではない。

q=31 の commitment space は31、q=127,n=2 は16,129と小さい。Game A は攻撃者が C も選べる衝突探索、Game B は固定 C に対する第二 opening 探索であり、結果を同一の探索難度として比較しない。探索順・パラメータも以前の q=7 記録から変わっているため速度比較や制御されたスケーリングの結論は出さない。この実験は有限体上の基本方式の toy 設定で、実用 CMNW24、SLAP、環方式への攻撃ではない。新しい witness-assisted attack、形式的な最小標本数、安全性確率の主張でもない。q=127 の評価 binding（より大きな PCS forgery を含む）については何も主張しない。

この実行で binding-focused tests は102 pass、0 skip。全体テストの再実行および GPU テストは行っていない。記録された33個のソース hash は実行前後で不変、既存 q=7 結果も不変。hash の対象範囲は provenance 記載の package トップレベル Python モジュール、`pyproject.toml`、`uv.lock` に限る。

成果物: [summary](../results/binding_larger_q31_q127_v1.summary.json) · [provenance](../results/binding_larger_q31_q127_v1.provenance.json)。summary から各試行 JSON と progress 記録を参照できる。


## 14. q=127, n=2, seed 3 での再現確認（2026-12-04）

既存の q=127, n=2 反例（seed 0〜2）とは別の random Setup として seed 3 を用い、Game A と Game B を新しい成果物名で再実行した。目的は既存結果の追認ではなく、同じ設定で独立に反例が再現することの確認である。環境は WSL2/Linux、Python 3.11.15、CPU のみ。パラメータは q=127, n=2, r=2, ℓ=3, κ=τ=1, δ=2、block gadget（α=7, L=32）。探索は canonical openings のみ、候補上限 100,000、ソフト時間 15 秒/試行、評価点上限 7。

```bash
uv run --offline python -m cmnw24_recovery.binding_cli game-a --setup-seed 3 --verifier-seed 0 \
    --q 127 --n 2 --r 2 --ell 3 --kappa 1 --tau 1 --delta 2 \
    --order random --search-seed 10003 --max-candidates 100000 --time-limit 15 \
    --progress-every 1000 --eval-max-points 7 \
    --out results/binding_confirm_q127_n2_seed3_gamea_v1.json

uv run --offline python -m cmnw24_recovery.binding_cli game-b --seed 3 --extra 40 --tamper 1 \
    --q 127 --n 2 --r 2 --ell 3 --kappa 1 --tau 1 --delta 2 \
    --order random --search-seed 20003 --max-candidates 100000 --time-limit 15 \
    --progress-every 1000 --eval-max-points 7 \
    --out results/binding_confirm_q127_n2_seed3_gameb_v1.json
```

| game | 結果 | 候補数 | t | 検査 | CLI 秒 |
|---|---|---:|---|---|---:|
| A | binding_broken | 159 | (114, 99) | 通常 open_check 2/2、独立 dense checker 2/2、SIS norm=1（bound 4） | 0.0241 |
| B | binding_broken | 2,296 | (79, 119) | 通常 open_check 2/2、独立 dense checker 2/2、SIS norm=1（bound 4） | 0.2596 |

両ケースとも f は mod q で異なり、`judge_binding` の `reason` は `distinct_f_both_open`。Game B は 48 sessions（extra=40）から改ざん transcript index 1 を除外して復元し、`recovered_f_equals_true_f` と `recovered_s_equals_true_s` が true、第二 opening の f は真の f と異なった（`second_f_equals_true_f=false`）。保存したケース JSON から `Params`・`SetupRecord`・`Opening` を再構築して `judge_binding` を再実行しても、両ケースとも `binding_broken=true`、`open_check` 2/2、独立 dense checker 2/2、SIS 成功、f 相異だった（summary の `reaudit`）。Game A/B とも評価 binding は `not_applicable_block_vector` であり、q=127 の評価 binding については何も主張しない。

この確認では実行前の source hash snapshot を取得していない。したがって「実行前後で source が不変」とは主張せず、成果物 SHA-256 のみ summary に記録する。binding-focused tests はこの確認の前に 102 件 pass、0 skip。全体 CPU テストと GPU テストは再実行していない。

成果物: [summary](../results/binding_confirm_q127_n2_seed3_v1.summary.json)。個別: [Game A](../results/binding_confirm_q127_n2_seed3_gamea_v1.json)、[Game B](../results/binding_confirm_q127_n2_seed3_gameb_v1.json)。これは toy の基本方式・canonical openings に限る反例であり、Table 4、環方式、実用パラメータ、一般 SIS、評価 binding への攻撃ではない。

## 15. L15 の blockwise full gate（2026-12-04）

`binding-kernel-attack.md` のゼロコミットメント型攻撃は、`L15-r32-a3` で `open_check` は通るものの、既定の `independent_open_check` が密行列上限 `DENSE_ENTRY_CAP` を超えて `independent_check_too_large` になり、`judge_binding` の full gate を通せなかった。そこで `cmnw24_recovery/independent.py` に、密行列を作らずに gadget と `I⊗A` を block ごとに計算する `independent_open_check_blockwise` と `sis_collision_check_blockwise` を追加した。`judge_binding` は `checker="blockwise"` を明示した場合だけこの経路を使い、既定は従来の dense checker のままである。両経路は小規模設定で同じ結果になることを確認し、改ざん opening を拒否することもテストした。

L15 の random Setup（`scheme.setup(p, random.Random(seed))`）に対する攻撃を再実行し、`judge_binding(..., checker="blockwise")` で次を確認した。`Δ` は `AΔ=0`、`GΔ≠0`、`||Δ||∞≤β` を満たし、`f=0` と `f=GΔ` の両 opening が通常 `open_check` と blockwise 独立検査を通り、SIS 検査も成功した。

| 設定 | seed | `Δ` のノルム | `judge_binding` | SIS の層 | `2β` |
|---|---:|---:|---|---:|---:|
| `L15-r32-a3` | 0 | 3 | `binding_broken=true` | 2 | 2,097,152 |
| `L15-r32-a3` | 1 | 3 | `binding_broken=true` | 2 | 2,097,152 |
| `L15-r32-a3` | 2 | 2 | `binding_broken=true` | 2 | 2,097,152 |
| `L15-r32-a3` | 3 | 2 | `binding_broken=true` | 2 | 2,097,152 |
| `L15-r32-a4` | 0 | 3 | `binding_broken=true` | 2 | 65,536 |
| `L15-r8-l4` | 0 | 4 | `binding_broken=true` | 4 | 2,097,152 |

全ケースで `reason` は `distinct_f_both_open`、`open_check` は `[true, true]`、`independent_check_mode` は `blockwise`、SIS は `ok=true`、`G_differs=true` だった。`L15-r16-k8` は今回の PoC が `κ=τ=1` を前提にしているため対象外である。blockwise 変更後の `tests.test_binding` は 90 件 pass、全体 CPU テストは 274 件 pass（1 skip）だった。GPU テストは実行していない。

これは基本方式の custom preset に対する結果であり、Table 4・環方式・論文の実用パラメータの binding を破ったという主張ではない。Table 4 の完全 A2 kernel 格子は生成したが、23 GiB ホストの flatter では OOM した（`binding-kernel-attack.md` 第 6.1 節）。
