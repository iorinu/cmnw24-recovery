# Table 5-inspired scalar L=2^25 実験仕様

> **状態：承認済み仕様・実装済み・実寸 pilot と seed 0 scale trial 実施済み（scale trialは未完了）。** 552 honest transcriptsは受理され、550観測のexact-Kケースは完全復元した。次のtampered-inclusiveケースは5 GiB CUDA pool上限で中断し、全runner gateは完了していない。結果を全規模実験成功とは扱わない。詳細は [`docs/table5-inspired-experiment.md`](../table5-inspired-experiment.md) を参照。

### 承認済みの選択

- scalar `L=2^25`, `d=256`, `lambda=192`, 各 challenge の厳密 Hamming weight `39`。
- 実験選択は `n=12`, `r0/r1/r2=25/22/20`。`q=2^60−107`, `delta=2^20`, `kappa=1`。
- canonical block bridge、公開 extra opening `g`、scalar `x/y` の別個の正準 canonical 整数検証を採用する。一般の商環準同型や AFLN §5.5 の完全実装とは主張しない。
- 実寸 CUDA 専用入口では backend を明示し、CPU fallback しない。小規模 complete recovery は `d=256` を維持して実装・検証する。
- 未解決選択はない。実装・テスト・tiny complete run・実寸 pilot の証拠を、実施範囲と未実施範囲を分けて記録する。

## 1. 目的と位置づけ

`cmnw24_ring/` の Appendix A / Table 4 環方式を基盤に、A.4 / Table 5 に動機づけられた **Z_q 上のスカラー係数数 L=2^25** のチャレンジ反復・公開復元実験を追加する。ここでいう L はスカラー係数数であり、環方式の L（R_q 元の個数）ではない。

Table 5 の方式は Table 4 と同一ではない。A.4 は有限体上の次数 L の多項式を [AFLN23, §5.5] の変換で環次数 L/d に帰着し、環要素を追加で使う。Table 5 のチャレンジは係数が {-1,0,1} の厳密 Hamming 重み 39 である。対して現行 Table 4 実装は d=32 の環上の Appendix A / Fig. 7 対話型プロトコルで、チャレンジ・証明構造も異なり、Table 5 の有限体→環ブリッジを持たない。

この追加は **Table 5-inspired の研究用対話型実験**であり、厳密な論文再現ではない。論文で特定されていない n, r_i, α 等は実験上の選択として明示する。Table 5 のサイズ表から未掲載値を推定・補完したり、128-bit security を主張したりしない。Fiat–Shamir、HNF 最適化、健全性証明・抽出器・MSIS 安全性評価は範囲外。同じ statement / witness に対する独立 verifier challenge の繰り返しを観測するという本リポジトリの目的を維持する。

参照範囲は CMNW24 preprint archived 2026-01-09, pp. 38–39, Appendix A.4 / Table 5 [3]、および既存 `README.md`・`docs/table4-experiment.md` と現行実装。A.4 の `d=256`, `λ=192`, challenge weight 39 を論文由来の値として用いる [3]。Table 5 のサイズ欄は次数・係数数の表現が曖昧で、次数 L と係数数 L の off-by-one がありうるため、ここでは論文値と厳密に同一と断定しない。表の比較対象は係数数（degree < 2^25）として扱う。

## 2. 提案する実験プロファイル

下記は論文の表値ではなく、資源計画を伴う実験用候補値である。

| 値 | 候補 | 単位・意味 |
|---|---:|---|
| q | 2^60 − 107 | 素数、q ≡ 5 (mod 8) |
| d | 256 | R_q の係数次数 |
| n | 12 | 実験選択 |
| δ, α | 2^20, 3 | α=ceil(log_δ q) |
| κ, λ | 1, 192 | Appendix A の環チャレンジ上限 κ と実験パラメータ λ |
| r0, r1, r2 | 25, 22, 20 | 実験選択 |
| L_scalar | 2^25 | Z_q 上のスカラー係数数、Table 5 と規模を比較する対象 |
| L_ring | 2^17 | R_q 元の個数。L_scalar / d |
| capacity | 132000 | r0·r1·r2·n |
| padding | 928 | capacity − L_ring。末尾に厳密なゼロを置く |
| K | 550 | r0·r1。構造化復元の y 系列に対する計数下界 |
| planned sessions | 552 | K+2。全セッションで独立な対話チャレンジ |

q の素数性・合同条件、すべての次元の正値、α の導出、capacity ≥ L_ring、padding、β 系の実装条件は実装時に既存の `RingParams.checks()` 相当の検査で確認する。どれか不成立なら実験開始前に拒否し、L の切り下げ・暗黙の変更はしない。

`memory_plan(candidate, 552)` の候補値は host peak 7.234 GiB、GPU peak 4.845 GiB と見積もられる。これは配列モデルによる計画値であり、実測・保証ではない。pilotではK=550の拡大行列から3 pivotを測定した。後続scale trialでは550観測ケースの復元・全検査は完了したが、tampered-inclusive次ケースで5 GiB pool capを超える割当要求が発生した。ケース列全体の必要資源をモデルが保証するわけではない。sampleから全処理時間を外挿しない。

## 3. スカラー→環ブリッジ

### 3.1 正準配置

スカラー係数を `a_0,…,a_{L_scalar−1} ∈ Z_q` とし、スカラー変数 `x` のみをスカラー評価点として使う。係数順序を固定するため、ブロック `j` の環元は

`F_j(Y)=Σ_{k=0}^{d−1} a_{jd+k}Y^k`（`0 ≤ j < L_ring`）

とし、`F(Z)=Σ_{j=0}^{L_ring−1}F_j(Y)Z^j ∈ R_q[Z]` と定義する。`x` は一貫してスカラー評価点である。スカラー係数配列の実装名は `scalar_coeffs` とし、`x` と混同しない。

環評価点は `z=(x^d mod q,0,…,0) ∈ R_q` とする。この `z` は定数環要素である。追加公開環要素 `g(Y)=F(z)` は一般には定数項のみではなく、

`g(Y)=Σ_{k=0}^{d−1}g_kY^k`, ただし `g_k=Σ_{j=0}^{L_ring−1}a_{jd+k}x^{dj} mod q`。

ここで `g` は prover が提示し、inner statement の `u` に結び付けられる公開 extra opening である。公開入力 `x` と `y`、および extra opening `g` は別々の値として扱う。スカラー評価値は `y=Σ_{k=0}^{d−1}g_kx^k mod q=f(x)` と再計算する。係数配置と添字を API・JSON・テストで固定し、スカラー評価の手計算参照実装（標準ライブラリのみ）と照合する。

この `g` の係数評価は一般の商環 R_q 上の準同型ではない。特に任意の環係数・積について評価の乗法準同型性を仮定しない。ブリッジはこの正準配置と指定された評価計算に限る。AFLN23 変換全体を証明した、または完全実装したとも述べない。

### 3.2 公開検査と秘匿境界

ブリッジ検査・復元 API はパラメータ、公開 statement、transcript のみを受け取り、真の scalar witness / ring witness を引数に取らない。独立 verifier/recover は、公開ブリッジの形・範囲と公開値から再計算可能な関係を検査する。実験 runner の復元後だけが真値比較を行う。

独立 verifier は公開入力 `x`,`y` と prover-supplied extra opening `g` の整合性を検証し、`g` を inner statement の `u` に結び付ける。入力境界・結果構造を明示し、`g`、`x`、`y`、および必要なら公開環要素 `z` の改ざんを拒否する。少なくとも `x/y/g/z` を個別に変更した回帰ケースを用意し、偽造値が受理されないことを確かめる。ブリッジの受理を private witness の参照で判定してはならない。

## 4. sparse challenge

新しいプロファイルに限り、各チャレンジ多項式の d 個の係数から **相異なる39位置**を一様に選び、選択位置へ独立な ±1 を置き、他を0とする。CMNW24 A.4 の challenge weight 39 に対応する [3]。従って全係数を通じた Hamming weight は常に39で、符号の分布も RNG provenance に記録する。係数は mod q の canonical representation（+1 は1、−1 は q−1）で持つ。重複位置の再抽選等によって重みを損なわないサンプラーとする。

verifier は challenge ごとに係数範囲・符号・**厳密な重み39**を検査する。単なるノルム上限や「重みが高々39」では代替しない。重み38/40、値2、範囲外、形式不正を拒否する。既存 Table 4 の dense challenge サンプリングと既定動作は変更しない。sparse helper と verifier の検査は CPU 標準ライブラリを参照経路とし、CUDA packed 経路は同じ canonical challenge を独立に検査する。

## 5. 実装配置

既存 Table 4 の `RingParams`・protocol API に Table 5 専用フィールドを無差別に追加せず、専用 profile/wrapper を設ける。案：

- `cmnw24_ring/table5_profile.py`：Table5-inspired 固有の scalar L / ring L / d、実験選択パラメータ、capacity・padding・K 導出、入力検証、provenance metadata。Table 4 パラメータとは別 namespace。
- `cmnw24_ring/table5_bridge.py`：CPU scalar evaluation、正準 scalar↔ring 配置、公開ブリッジ検査とデータ形状。
- 既存 `cmnw24_ring/scheme.py` / `packed.py` に共通化可能な箇所が確認できた場合のみ、小さい内部 helper を抽出する。Table 4 public API、CPU default、結果フィールド、challenge distribution は互換のまま。
- `cmnw24_ring/table5_experiments.py`：resource planning、bounded pilot/full profile runner、保存と gate。cuda command はこのプロファイル専用とし、CUDA を明示要求する。デフォルト CPU calibration/実験へ誤って入らない。
- `cmnw24_ring/cli.py`：既存 CLI を壊さず、専用 `table5-params` / `table5-pilot` / `table5-scale`（または専用 subcommand 内 profile）を追加する。GPU コマンドでは `--backend cuda` を要求し、明示なしならエラー。parameter/resource plan は NumPy/CuPy import 前に利用できる。
- テスト案：`tests/test_table5_profile.py`, `tests/test_table5_bridge.py`, `tests/test_table5_sparse_challenge.py`, `tests/test_table5_recovery.py`, `tests/test_table5_cuda_gate.py`, `tests/test_table5_cli.py`。配置は既存のテスト構造に合わせて再検討する。

### CPU reference と GPU 経路

スカラー評価・係数配置・疎チャレンジ生成/検証の CPU reference は標準ライブラリのみで動作させる。optional `gpu` extra 以外の依存は追加しない。GPU kernel は現行 exact modular arithmetic の不変条件に従い、符号付き和・積・累積の各段階で modular reduction を行う。非連続配列の前提も現在の packed 実装と同様に明示検査する。

ホストには公開 transcript/RHS を置き、packed witness と行列タイルを GPU に保持する既存方針を優先する。全 RHS の GPU 複製、全 P の保持を避ける。source proof/reference を削除・置換しない。pivot inverse の改善は pilot データに基づく別判断とし、bounded-rank fallback の `undecided` を復元成功へ変換しない。

## 6. 検証仕様と成功ゲート

### 6.1 小規模の完全プロファイル

実寸 d=256・λ=192・厳密重み39 challenge を保ちながら `r0/r1/r2/n/L_ring` を小さくした専用プロファイルを用意する。単なる helper テストではなく、実際に複数セッションを生成・独立検証し、公開 `recover` から真値一致までの一連を実行する。成功条件：

1. 全 honest transcript が独立 verifier に受理される。
2. 復元が `recovered` であり、`f`, `s1`, `s2` が真値と完全一致する。比較は復元器の外でのみ行う。
3. 既存 Table 4 の7自己検査（s1 digits, t, s2 digits, u, padding, A2 relation, 全受理 transcript replay）すべて true。
4. bridge の公開自己検査が成功する。
5. `x`, `y`, `g`, `z` の各 tamper を拒否し、改ざん観測が復元に混入しない。
6. `K−1` など不足件数は既存の rank-deficient / 部分層の意味を保ち、完全成功として扱わない。
7. 同一チャレンジの複製観測を受け取ること自体は許容するが、現行復元は観測の重複排除を行わない。したがって複製だけの件数を根拠に full rank または full success としてはならず、複製観測により full rank に達しないケースが `rank_deficient` になることをテストする。セッション生成器は各セッションで新規 challenge を引く。Table 4 の既存件数は変更しない。

### 6.2 実寸 L=2^25 profile

`params`/resource plan は大きな配列割当前に、CUDA 初期化なし・NumPy/CuPy import なしで実行可能にする。pilot は実際の profile 次元・d=256・sparse challenges を使い、1〜3セッションを上限とする。pilot は honest generation/verification、tamper、counting deficiency、実寸の小さな pivot/apply sample を計測できるが、**全 L の公開復元成功を証明するものではない**。sampled pivot/apply は完了復元と明確に区別し、所要時間を L=2^20 の既存結果から外挿しない。

full run は明示的な `--backend cuda` と明示した資源上限・新規出力 path を必須とする。preset の L_scalar/L_ring、capacity、padding を暗黙変更しない。session count は `K+extra`（候補では552）で、K 未満・負 extra・不整合の指定を開始前に拒否する。境界実験は `below_r0`, `below_K`, `exactly_K`, `all_plus_tampered` の順で行い、既存 CUDA gate の意味を保つ。full success は全 planned honest observations の個別検証、tamper 除外、`exactly_K` と tampered-inclusive run の s1/s2/f truth match、全自己検査と bridge check、期待する partial/rank-deficient status、整合性がすべて揃った場合だけ true とする。`undecided`、未完了、self-check failure は成功にしない。現runnerにはcheckpoint/resumeがなく、中断位置からの再開やfinal caseだけの実行は現状サポートしない。

pilot/scale は結果 JSON と progress JSONL をリポジトリ内の新規 path に排他的作成する。既存結果の上書きを拒否し、witness / 大配列 / RHS / P は保存しない。既存 `results/` は不変。資源上限を事前検査し、時間・ホスト RSS・GPU live allocation・CuPy pool bytes・総 VRAM を区別して記録する。予測値、ソフト上限、実測値を混同しない。

## 7. provenance と出力形式案

全 Table5-inspired 結果に専用 metadata wrapper を置き、既存全プロファイルへ無関係な項目を追加しない。最低限、次を記録する。

```json
{
  "profile": "table5-inspired-l25",
  "provenance": {
    "kind": "table5_inspired_experimental",
    "is_exact_table5_reproduction": false,
    "paper_table_values_inferred": false,
    "security_evaluated": false,
    "fiat_shamir": false,
    "hnf_optimization": false
  },
  "dimensions": {
    "scalar_L": 33554432,
    "ring_L": 131072,
    "ring_degree_d": 256,
    "capacity": 132000,
    "padding": 928,
    "K": 550
  },
  "challenge": {"distribution": "exact_ternary_hamming_weight_39", "signs": "independent_uniform"},
  "parameters": {"q": 1152921504606846869, "n": 12, "delta": 1048576,
                  "alpha": 3, "kappa": 1, "lambda": 192,
                  "r0": 25, "r1": 22, "r2": 20}
}
```

実際の出力には seed/RNG 種別・各 stream 規則、Python/NumPy/CuPy/CUDA バージョン、host/device の識別情報、処理段階別時間、planned/accepted/rejected 件数、recovery status/checks、resource plan と実測、出力ファイル名を追加する。source provenance hash を記録するなら、実際に hash を取得・照合したファイルだけを列挙し、その範囲を明記する。既存実験の hash や結果を新規実行に流用しない。

例示 JSON は schema 案であり、実行結果ではない。値の表記（q は上記の q=2^60−107）や challenge sign encoding を実装前にテストで確定する。

## 8. テスト先行の実装計画（RED → GREEN）

1. **RED**：未実装 API を import できない記録だけで済ませず、個々の仕様テストを先に追加する。metadata・L 単位・capacity/padding・不正値の拒否、bridge の期待値・tamper、sparse weight・独立 challenge、公開 API の witness 非依存、recovery gate の部分/完全結果、CLI の CUDA 明示要件/出力 path をそれぞれ狙い撃ちして失敗を観測する。
2. **GREEN**：最小の専用 profile wrapper と CPU reference、次に protocol/recovery の bridge 統合、packed CUDA 実装と資源計画、runner/gate、CLI の順に実装する。各段階で該当テストを通す。既存 Table 4 の API/default CPU/result schema が変わらない回帰も加える。
3. 実装時の確認：小規模の全復元、プロファイル固有回帰、CPU 全 unittest、compileall、git diff --check。GPU 環境では CUDA 統合テストと `tests.test_packed_p_layout.ExplicitPLayoutGPU` を実実行し、skip と成功を明確に分ける。
4. **実寸 L=2^25 full run は実装確認として実行しない。** seed 0 scale trialは後日別途実行されたが、全体未完了であった。中断後の再試行・cap変更・final-case-only再生成は未実施であり、新しい実験判断と新規出力名を要する。

## 9. CLI・資源入力の境界

- `params`/`plan`: `--preset table5-inspired-l25`（または固定プロファイル名）。L_scalar と L_ring はどちらも出力し、オプション上書きは値の由来を custom として記録する。capacity不足は plan 表示可能でも、run は拒否。
- `pilot`: `--backend cuda` 必須、`--sessions 1..3`、seed、明示 `--budget`, `--mem-gb`, `--gpu-gb`, `--out`。CPU backend への暗黙 fallback はしない。
- `scale`: `--backend cuda` 必須、default 値で巨大 run が始まらないよう資源上限・新規 `--out` を要求。session 数は `K+extra` と整合検証。
- seed は非負整数、session count/extra は整数、resource limits は有限かつ正。出力は既存ファイル・既存 progress path・repo 外 path を拒否する。失敗は配列割当や optional CUDA import より前に可能な限り検出する。
- 既存 `scale`, `pilot`, CPU default、Table 4 preset/出力フィールド/疎チャレンジ以外の経路は変えない。

## 10. 実装後に予定する確認コマンド

```zsh
# まずプロファイル固有のテストと小規模の完全回復
uv run --offline python -m unittest tests.test_table5_profile tests.test_table5_bridge tests.test_table5_sparse_challenge tests.test_table5_recovery -v
uv run --offline --extra gpu python -m cmnw24_ring.cli table5-small --preset table5-inspired-tiny --backend cuda --seed 0 --budget <明示秒> --mem-gb <明示GiB> --gpu-gb <明示GiB> --out results/<新規small名>.json

# CPU 全体と構文（実装後）
uv run --offline python -m unittest discover -s tests -t . -v
uv run --offline python -m compileall -q cmnw24_recovery cmnw24_ring tests
git diff --check

# GPU 対応環境でのみ実行・skipを区別して報告
uv run --offline --extra gpu python -m unittest discover -s tests -t . -v
uv run --offline --extra gpu python -m unittest tests.test_packed_p_layout.ExplicitPLayoutGPU -v

# 実寸 dimension pilot は seed 0・3観測で実施済み。CPU-onlyのplan確認例は optional GPU extra を除いて実行する。
uv run --isolated --offline --no-extra gpu python -m cmnw24_ring.cli table5-plan --preset table5-inspired-l25
uv run --offline --extra gpu python -m cmnw24_ring.cli table5-pilot --preset table5-inspired-l25 --backend cuda --seed 0 --sessions 3 --budget 600 --mem-gb 16 --gpu-gb 5 --out results/<新規pilot名>.json
# seed 0 scale trial は実行済み・未完了。再実験は新しい出力名を使う。
```

`soundness_error_log2` は既存 dense C に対する量であり、この sparse Table5-inspired profile の security claim には適用しない。必要なら既存値を参考情報として明確にラベル付けするに留め、新しい安全性主張として記録しない。

## 11. 承認済み選択と実装状況

ユーザーは「この仕様で実装を進める」と承認した。scalar `L=2^25`, `d=256`, `lambda=192`, challenge weight 39、`n=12`, `r0/r1/r2=25/22/20` を固定した。canonical block bridge と Table 5-inspired 専用 CUDA 入口を選択した。実寸 pilot は seed 0・3観測で実行済み。scale trialもseed 0で実行されたが未完了。未解決の仕様選択はない。

実装済み範囲：`table5_profile.py` は full/tiny 次元と metadata、`table5_bridge.py` は標準ライブラリの scalar Horner reference と canonical bridge、`table5_sparse.py` は CPU exact-weight sampler/validator を提供する。`table5_protocol.py` は正準 `z` を持つ native Fig. 7 statement の `u=g` に結び付け、strict sparse verification と bridge gate を通る tiny CPU recovery を実装する。x/y/g/z の改変、honest transcript、真値一致、既存7 self-checks と追加 bridge checks を検証済み。`table5-params` は optional GPU import なしで動作する。

実装範囲：`table5_packed.py` は exact packed CUDA kernel を用いた sparse challenge、packed witness、canonical scalar bridge、公開 verify/recover gate を提供する。`table5_experiments.py` は Table 4 と同じ `memory_plan`、bounded pilot/scale runner、source manifest と新規出力・進捗記録を提供する。CLI は CUDA 専用 `table5-small` / `table5-pilot` / `table5-scale` と CUDA 不使用の `table5-plan` を提供する。tiny profile の CUDA complete recovery、bridge/tamper、部分復元・全7 self-check と bridge check は実機で成功した。

歴史的な中間 tiny runner 記録は `results/table5_cuda_tiny_smoke_v2.json` と対応する progress JSONL。固定 tiny profile・seed 0・6 sessions・CUDA 実行で、`exactly_r0r1` と tampered-inclusive run は full 3 witness layer truth match、全7 self-check、bridge gate を満たし、tampered observation は index 0 として除外された。この記録は最終のsource-hash検証済みtiny成果物ではない。実寸 profile の静的計画（552 sessions）は host 7.234 GiB / GPU 4.845 GiB のモデル値であり、実測値や保証ではない。

実寸scale trial記録：`results/table5_inspired_L25_seed0_full_v1.json` とprogress JSONL。552/552 honest transcriptsは生成・独立受理、y2/gamma tamperは事前検査で拒否。`below_r0` 24観測は両層 deficient、`below_r0r1` 549観測はs1 truth matchのみ、`exactly_r0r1` 550観測はf/s1/s2 truth matchと9/9 checks成功。`all_plus_tampered` はregular 552 observationsにgamma改変コピーindex 0を追加した入力。独立verifyでは改変を拒否したが、最後に記録されたpivot進捗はcolumn 544/550であり、失敗位置が544と確定したわけではない。その後left-inverse完了前にOutOfMemoryErrorで停止した。最終RecoveryResultなし、tamperがindex 0だけ除外されたとの復元判定なし、full truth/replayも未確認。JSONは`completed=false`で、`full_experiment_completed`と`table5_bridge_gate`は欠落している。したがってfull runner gateは未完了でありtrial全体はfull successではない。

中断時は619,520,000 Bの追加割当を要求し、既割当4,852,539,392 B、pool cap 5,368,709,120 B（5 GiB）。合算5,472,059,392 B（約5.096 GiB）が人工的なpool capを超えた。物理VRAM枯渇を示すものではなく、pool cap引上げ・解放後の再試行は未検証。host RSS peak 5.461364 GiB、sampled GPU live peak 3.943363 GiB、sampled pool peak 4.653610 GiB（sampling間の物理/allocator peakではない）。Device RTX 5060、total 8,546,484,224 B、free before 7,361,003,520 B。CuPy 14.2.0 / CUDA 12090、NumPy 2.4.6、Python 3.11.15。全elapsed 5,814.325457443 s（96分54.325秒）。

実寸の完了範囲は550観測ケースと552 honest transcriptの独立検証に限る。単一seedであり、一般の最低観測数・安全性・再現性を主張しない。Table 5 の厳密再現、Fiat–Shamir、健全性・安全性評価も対象外。

### TDD 実行記録

- RED: `uv run --offline python -m unittest tests.test_table5_profile -v` は `ModuleNotFoundError: cmnw24_ring.table5_profile`。
- GREEN: 同コマンドは profile 実装後 1 test 成功。
- RED: `uv run --offline python -m unittest tests.test_table5_bridge -v` は `ModuleNotFoundError: cmnw24_ring.table5_bridge`。GREEN: bridge 実装後同コマンド 2 tests 成功。
- RED: `uv run --offline python -m unittest tests.test_table5_sparse_challenge -v` は `ModuleNotFoundError: cmnw24_ring.table5_sparse`。GREEN: sparse helper 実装後同コマンド 2 tests 成功。
- Recovery の最初の実行 `uv run --offline python -m unittest tests.test_table5_recovery -v` では ring_L の誤参照と transcript factory の形式誤りが実際に失敗し、順次修正。最終 focused RED→GREEN の振る舞い回帰は整った順序で記録できていないため、TDD の完全な遵守とは主張しない。
- 初期実装段階のfocused記録: `uv run --offline python -m unittest tests.test_table5_profile tests.test_table5_bridge tests.test_table5_sparse_challenge tests.test_table5_recovery tests.test_table5_cli -v` は当時9 tests成功（25.729 s）。これは最終状態の160件のテスト結果ではない。最終確認記録は [`docs/table5-inspired-experiment.md`](../table5-inspired-experiment.md) に記載。

### 要件トレーサビリティ

| ID | 仕様要件（本文） | 実装・確認への参照 |
|---|---|---|
| FR-01 | metadata と scalar/ring の単位・profile の区別（§1–2, §7） | [`tests/test_table5_profile.py`](../../tests/test_table5_profile.py)、[`results/table5_inspired_L25_seed0_pilot_v1.json`](../../results/table5_inspired_L25_seed0_pilot_v1.json) |
| FR-02 | canonical block bridge と公開値 binding（§3） | [`tests/test_table5_bridge.py`](../../tests/test_table5_bridge.py)、手動oracle確認は[実験記録](../table5-inspired-experiment.md#実装上のメモと独立照合) |
| FR-03 | 厳密weight-39 challenge sampling/validation（§4） | [`tests/test_table5_sparse_challenge.py`](../../tests/test_table5_sparse_challenge.py) |
| FR-04 | 公開情報のみの復元と成功/部分復元gate（§3.2, §6） | [`tests/test_table5_recovery.py`](../../tests/test_table5_recovery.py)、[`tests/test_cuda_recovery_gate.py`](../../tests/test_cuda_recovery_gate.py) |
| NFR-01 | CLI件数・成功条件・資源検証（§6, §9） | [`tests/test_table5_cli.py`](../../tests/test_table5_cli.py)、[`tests/test_table5_cuda.py`](../../tests/test_table5_cuda.py)、pilot実績は[実験記録](../table5-inspired-experiment.md#l25-pilotseed-03観測) |
| NFR-02 | Table 4 legacy compatibility（§5, §9） | [`tests/test_recovery.py`](../../tests/test_recovery.py)、[`tests/test_cuda_cli.py`](../../tests/test_cuda_cli.py) |
| NFR-03 | source provenance の実取得範囲を記録（§7） | [`docs/table5-inspired-experiment.md`](../table5-inspired-experiment.md#検証記録とprovenance) |
| NFR-04 | 実寸L25 pilot/scaleの範囲と未完了条件を区別（§6.2） | [`results/table5_inspired_L25_seed0_pilot_v1.json`](../../results/table5_inspired_L25_seed0_pilot_v1.json)、[`results/table5_inspired_L25_seed0_full_v1.json`](../../results/table5_inspired_L25_seed0_full_v1.json)、[`docs/table5-inspired-experiment.md`](../table5-inspired-experiment.md) |

## Sources

[3] CMNW24 preprint, archived 2026-01-09, p. 39: <https://web.archive.org/web/20260109002032id_/https://eprint.iacr.org/2024/281.pdf>

[4] AFLN23, archived 2026-02-27, §5.5, pp. 51–52: <https://web.archive.org/web/20260227113214id_/https://eprint.iacr.org/2023/1469.pdf>. The archive snapshot date identifies the retrieved version; the requested 2026-01-09 URL redirected, so its filename is not treated as evidence of the snapshot date.

### Bounded review acceptance status

- CPU regressions now cover incomplete/missing CLI success gates, invalid sparse profiles, noncanonical boolean public values, malformed recovery inputs, and the Table5 recovery-gate composition. The legacy recovery gate remains the source of truth for status/truth/layer/rejection and required check sets.
- The Table5 CUDA wrapper checks public ndarray dtypes and coefficient ranges before native verification. GPU regression coverage was added for malformed dtypes and coordinated evaluation-vector edits; these host/GPU tests must be reported according to whether they execute or skip on the verification host.
- Parent review reports the CUDA canonical bridge, d=256 scalar-Horner oracle, full CPU/GPU transcript replay, and coordinated x/z/y tampering rejection as verified. These bounded implementation checks are not an L=2^25 full recovery.
- Runtime provenance scope is top-level Python modules in `cmnw24_ring/` and `cmnw24_recovery/`, plus `pyproject.toml` and `uv.lock`; the manifest is captured before CUDA protocol construction. Preflight result metadata includes the profile and source manifest, host platform/machine/CPU count/total RAM when available, and capture time.

### 受入れ証拠・実験状態

- tiny CUDA complete run: `results/table5_inspired_tiny_d256_seed0_cuda_v1.json` と `.progress.jsonl`。d=256、seed 0、6/6 honest accepted。below-r0 は rank deficient、below-K は s1 のみ、exact-K と tampered-inclusive は full `f/s1/s2` truth match・必要な全 checks 成功。tampered index 0 のみ除外。これはtiny専用結果で、L25実験の完了を示さない。
- L25 pilot: `results/table5_inspired_L25_seed0_pilot_v1.json` と `.progress.jsonl`。scalar L=33,554,432、ring L=131,072、capacity 132,000、padding 928、K=550、planned sessions=552、実際に生成・受理した観測は3件。pilotでの部分復元、pivot/apply sample結果は歴史的記録として維持し、full recoveryと扱わない。
- scale trial `results/table5_inspired_L25_seed0_full_v1.json` と `.progress.jsonl` は552/552 honest accepted、`below_r0` 24件は両層rank deficient、`below_r0r1` 549件はs1のみtruth match、`exactly_r0r1` 550件はf/s1/s2 truth match・全9 checks true。最後のtampered-inclusive 553入力ケースはgamma-modified copy index 0を事前verifyで拒否した。最後に記録されたpivot進捗はcolumn 544/550であり、その後left-inverse完了前に中断。最終RecoveryResultもfull replay/truth判定もない。`completed=false`、`full_experiment_completed`と`table5_bridge_gate`は欠落し、全run gate未完了。
- scale trial はelapsed 5,814.325457443 s（96分54.325秒）、exit 1。exact-K caseはverify 370.953196679 s、solve 1,897.684289374 s、self-check 631.168523298 s、合計2,900.278813290 s（run elapsed 4,231.194392 sで完了）。trial peak host RSS 5.461364 GiB、sampled GPU live 3.943363 GiB、sampled CuPy pool 4.653610 GiB。これらGPU peakはsampling間の連続peakではない。
- 中断時のOutOfMemoryErrorは619,520,000 B要求、既割当4,852,539,392 B、5 GiB pool cap 5,368,709,120 B。合算5.096 GiBがpool capを超えたもので、物理VRAM枯渇の証明ではない。pool上限変更・pool clear後の再試行は未実施。model host 7.2340 GiB/GPU 4.8448 GiBはrun全体の保証値ではない。device/runtimeとprovenanceの詳細は[実験記録](../table5-inspired-experiment.md)を参照。
- tiny と pilot は packed uint64、P seed 再生成、ホスト RHS、32-column tiling を用いる。CPU/GPU timing の総合速度比は主張しない。
- Independent manual oracle: seed 31/session 81 の GPU tiny instance について、元のscalar係数をHorner評価した値と bridge scalar `y` が一致し、CPU reference verifier がGPU transcriptを受理、CPU proverの固定transcript replayはPを含む全フィールドでGPUと一致した（`q<2^60`, `d=256`、近似計算なし）。L25 pilotで33M係数全件のCPU Horner評価は行わず、native R_q public bridgeを検証した。これは手動確認であり、追加の full-run 成果物ではない。
- 全体確認（親実行、scale trial後・文書化前）：GPU extra unittest 160件中159 pass/1 skip（50.610秒。CuPy未導入時のエラー処理テスト）、isolated no-extra 160件中136 pass/24 skip（31.451秒。assertでNumPy/CuPy不在を確認）、明示GPU回帰 `tests.test_packed_p_layout.ExplicitPLayoutGPU` と `tests.test_table5_cuda` は6 pass/0 skip（20.237秒）。compileall と `git diff --check` は pass。これらのテストは長時間のscale実験を再実行していない。no-extra planの非依存性確認は以前のbounded checkであり、新たな実行ではない。scale CLI dispatch mockがGPU full run未実施とした記録はscale trial前の静的テスト記録であり、現在のtrialを否定しない。linterは未設定、package buildは対象外。
- 実装に先立つ一部 RED は import failure のみで、全振る舞いについて厳密なRED→GREENだったとは主張しない。Recoveryで実際に観測した失敗と修正の履歴を含め、上のテスト記録どおり。
- tinyとpilotは歴史的な結果ペアであり、現在のsource manifest確認対象はtiny、pilot、scaleの全3成果物である。各manifestの30 runtime/configファイル（両packageのtop-level Python modules、`pyproject.toml`、`uv.lock`）について、親が全3成果物間でSHA256値が一致することを確認した。これは完全な環境attestationではない。captureはGPU初期化前。実験実行HEADは `0b223f31cb1be996f026cff007b766e6993a157a`、branch `feat/table5-inspired-l25` で、実装は未コミット。後続commitは再実行されていない。文書更新はこのruntime/config hash範囲外。
scale commandは[実験記録](../table5-inspired-experiment.md)に実行済みとして掲載している。現runnerはcheckpoint/resumeを備えず、巨大witness/transcript arraysも保存しない。中断箇所からは再開できず、final case単独実行にもcase-selection変更が必要で、まだ実装されていない。全体成功の要件は仕様§6.2のとおり。計数下界は構造化モデル上の必要条件であり、秘密復元一般の下界でも十分条件でもない。
