# Table 5-inspired scalar L=2^25 実験記録

## 要約と適用範囲

Table 5 に動機づけられた専用 CUDA 実装について、d=256 の tiny complete-recovery smoke、scalar `L=2^25` の3セッション pilot、および seed 0 scale trial を記録する。scale trial は552件すべての honest transcript を生成・独立受理し、550観測の `exactly_r0r1` ケースでは完全復元・全自己検査に成功した。しかし続く tampered-inclusive ケースで CUDA memory pool の5 GiB上限に達して中断し、全体のrunner gateは完了していない。結果 JSON と progress JSONL は `results/` の記載ファイルを参照。

これは CMNW24 A.4 / Table 5 の厳密再現でも安全性評価でもない。実験は対話型で Fiat–Shamir なし、HNF 最適化なし。知識健全性、抽出器、MSIS、安全性は実装・検証していない。新しい形式は d=256 sparse variant であり、Table 5 の全方式を実装したものではない。`n=12`, `r0/r1/r2=25/22/20` 等は実験選択。Table 5 の「degree L」は係数数（次数 < L）との解釈が明記されていないため、ここでは係数数 `2^25` を規模比較に使い、完全一致とは主張しない。

## 実験プロファイル

CMNW24 Appendix A.4 は `d=256`, `λ=192` と challenge の厳密 weight `39` を記載する [3]。以下の設定では `d`, `λ`, weight 39 を採用し、その他の実験選択は論文値と区別する。

| 項目 | 値 |
|---|---:|
| scalar L（Z_q 係数数） | 33,554,432 = 2^25 |
| d / ring L | 256 / 131,072 個の R_q 元 |
| q | 2^60−107 = 1,152,921,504,606,846,869 |
| n, δ, α, κ, λ | 12, 2^20, 3, 1, 192 |
| r0, r1, r2 | 25, 22, 20 |
| capacity / padding | 132,000 / 928 |
| K=r0·r1 / planned sessions | 550 / 552 |
| challenge | 256係数中、異なる39位置を選び独立一様な±1。厳密weight 39 |
| RNG | NumPy PCG64。seed 0。CPU `random.Random` と系列は異なる |

スカラー係数を d 個ずつ正準ブロックにし、環評価点 `z=(x^d mod q,0,…,0)` に対する公開 extra opening `g` を inner statement の `u` に結び付ける。scalar `x`,`y` と `g` は別々に扱い、評価は `Z_q` の標準 Horner 法で照合する。AFLN23 §5.5 の変換では各環多項式係数を d 個のスカラー係数の重み付き和として構成し、その定数項を別途扱う [4]。本実装はその係数・定数項の式をそのまま実装したものではなく、上記の canonical block variant である。この variant は一般の商環準同型ではない。

## 実行記録

### d=256 tiny complete recovery

実行済みコマンド：

```zsh
uv run --offline --extra gpu python -m cmnw24_ring.cli table5-small --backend cuda --seed 0 --budget 180 --mem-gb 4 --gpu-gb 2 --out results/table5_inspired_tiny_d256_seed0_cuda_v1.json
```

結果は `results/table5_inspired_tiny_d256_seed0_cuda_v1.json` と同名 `.progress.jsonl`。scalar L=1792、ring L=7、d=256、capacity 8、padding 1、K=4。6/6 honest sessions は受理された。below-r0 は不足、below-K は s1 のみ復元、exact-K と tampered-inclusive は `f/s1/s2` の全真値一致、self-check と bridge checks がすべて成功した。tampered-inclusive では index 0 の改ざんだけを除外した。全体 26.0051 s、peak RSS 452,501,504 B (0.4214 GiB)。sampled GPU live 245,760 B、CuPy pool 2,359,296 B。この complete flag の範囲は tiny profile のみである。

### L25 pilot（seed 0、3観測）

実行済みコマンド：

```zsh
uv run --offline --extra gpu python -m cmnw24_ring.cli table5-pilot --preset table5-inspired-l25 --backend cuda --seed 0 --sessions 3 --budget 600 --mem-gb 16 --gpu-gb 5 --out results/table5_inspired_L25_seed0_pilot_v1.json
```

結果は `results/table5_inspired_L25_seed0_pilot_v1.json` と同名 `.progress.jsonl`。full size の witness/profile を維持したまま、planned 552件のうち3件のみ生成し、3/3を受理した。3件では s1 (m=3, K=25) と s2 (m=3, K=550) が構造化モデルの計数条件で `rank_deficient`。bridge public / statement binding checks は true。これは期待どおりの pilot partial recovery であり、L25 witness の復元ではない。

| 測定 | 実測 |
|---|---:|
| instance generation | 8.6818 s |
| prove 平均 / verify 平均（3件） | 1.0918 s / 0.8497 s |
| total pilot | 29.6799 s |
| K=550, m=552 pivot sample | 3 pivots、6.8130 s |
| apply sample | shape `[4,550,32,256]`、0.08711 s、CPU oracle と exact match |
| peak RSS | 2,416,689,152 B = 2.2507 GiB |
| sampled GPU live allocation | 2,371,088,384 B = 2.2082 GiB |
| sampled CuPy pool | 3,093,217,280 B = 2.8808 GiB |

このpilotのGPU live allocation、CuPy pool reservation、device capacityは異なる計測値である。deviceはRTX 5060、total VRAM 8,546,484,224 B、CUDA runtimeが報告した実行前freeは7,361,003,520 B (6.8555 GiB)、CuPy 14.2.0 / CUDA runtime 12090。ホストは実験用PC（WSL）/ Linux。ここに記載したpeakは3観測pilotの値であり、552セッション実験のpeakではない。

### L25 scale trial（seed 0、552 honest sessions、未完了）

実行済みコマンド（exit 1 で中断）：

```zsh
uv run --offline --extra gpu python -m cmnw24_ring.cli table5-scale --preset table5-inspired-l25 --backend cuda --seed 0 --extra 2 --budget 14400 --mem-gb 16 --gpu-gb 5 --out results/table5_inspired_L25_seed0_full_v1.json
```

正本は [`results/table5_inspired_L25_seed0_full_v1.json`](../results/table5_inspired_L25_seed0_full_v1.json) と [progress JSONL](../results/table5_inspired_L25_seed0_full_v1.json.progress.jsonl)。`completed=false` で、`full_experiment_completed` と `table5_bridge_gate` は結果に存在しない（false と記録されたものではない）。実行時間は 5,814.325457443 s（96分54.325秒）。552/552 honest transcript が生成され、独立検証で受理された。事前の y2 / gamma tamper 検査はいずれも拒否された。

| ケース | 入力 | 復元・判定 |
|---|---:|---|
| `below_r0` | 24観測 | s1/s2 とも counting により `rank_deficient`。 |
| `below_r0r1` | 549観測 | s1 recovered・truth match true。s2 は counting により `rank_deficient`、s2/f は不在。 |
| `exactly_r0r1` | 550観測 | 完全 `recovered`。f/s1/s2 がすべて truth match true、両層 consistent、legacy 7 checks と bridge 2 checks の計9項目がすべて true。 |
| `all_plus_tampered` | 552 honest + gamma改変コピー1件（index 0） | 独立 verifier は改変 transcript を拒否。2回目の大規模 solve は left-inverse 完了前に中断したため、最終 `RecoveryResult` がなく、index 0 だけを復元時に除外したこと、完全 truth match、全 transcript replay は確認していない。 |

550観測 exact-K ケースの計測は verify 370.953196679 s、solve 1,897.684289374 s、self-check 631.168523298 s、合計 2,900.278813290 s。ケースはrun elapsed 4,231.194392 s時点で完了した。これは完了した個別ケースの結果であり、553入力 tampered-inclusive ケースまたはtrial全体の成功を意味しない。

中断は `OutOfMemoryError`：619,520,000 B の割当要求時点で既割当 4,852,539,392 B、pool limit 5,368,709,120 B（5 GiB）。既割当と要求の合計 5,472,059,392 B（約5.096 GiB）はpool capを超える。これは物理VRAM枯渇の証明ではない。pool上限引上げやpool解放による再試行は行っていない。最後に記録されたpivot進捗はcolumn 544/550であり、失敗がcolumn 544ちょうどで起きたことを示すものではない。以後、left-inverse完了前に割当失敗で中断した。

| 資源・環境 | 実測 / 設定 |
|---|---:|
| host RSS peak | 5,864,095,744 B = 5.461364 GiB |
| sampled GPU live allocation peak | 4,234,153,984 B = 3.943363 GiB |
| sampled CuPy pool peak | 4,996,775,936 B = 4.653610 GiB |
| pool cap | 5 GiB |
| GPU | NVIDIA GeForce RTX 5060、total 8,546,484,224 B、実行前 free 7,361,003,520 B |
| runtime | CuPy 14.2.0、CUDA runtime 12090、NumPy 2.4.6、Python 3.11.15 |

GPU live/pool値はprogressのsampling点で観測した値であり、連続的なallocator/device物理ピークではない。abortはsampling間かつpool cap判定時に発生した。事前モデル host 7.2340 GiB / GPU 4.8448 GiB はケース列全体の予算保証ではなく、実際に後段の割当要求が5 GiB capを超えた。manifestはGPU初期化前に取得され、対象30 runtime/config filesを実行後に再hashして一致確認した。実行時HEADは `0b223f31cb1be996f026cff007b766e6993a157a`、実装は未コミット状態。後続のcommitをこの実験の再実行とみなさず、実装変更もこの試行後には行われていない。manifest範囲外を含む完全なattestationではない。

同じ実験の静的552-session resource model は host 7,767,433,216 B (7.2340 GiB)、GPU 5,202,067,456 B (4.8448 GiB)。これはモデル値であり、実測・保証ではない。pilot sampleの時間外挿には全左逆 identity、全行 consistency、再検証、全自己検査等が含まれず、full run所要時間や成功を予測しない。

## 実装上のメモと独立照合

GPU配列はpacked uint64で保持し、P challengeはseedから再生成、全観測RHSはhost側に置き、applyの転送は32-column tilingで行う。これによりpilot時に大きなディスクdumpや全P/RHSのVRAM複製を避けた。CPU/GPUの総合処理速度比は主張しない。

親による独立した手動oracle確認では、GPU tiny instance（seed 31/session 81）で元のscalar係数をscalar Horner法で評価した値が `scalar_y` と一致した。独立した元係数 Horner 照合はtinyのみであり、L25 pilotでは3,355万係数すべてへのCPU Horner評価は行わず、native R_q public bridgeを検証した。CPU reference verifier はGPU transcriptを受理し、CPU proverの固定transcript replayはPを含む全フィールドでGPU結果と一致した。q<2^60、d=256のexact modular arithmeticで、浮動小数点近似は使っていない。この確認は追加のfull-run artifactではない。

## 検証記録とprovenance

コード凍結後の親実行による確認：

- GPU extra 全 unittest: 160件、159 pass・1 skip（CuPy未導入時のエラー処理テスト。GPU有効環境ではskip）。
- isolated no-extra 全 unittest: 160件、136 pass・24 skip（optional NumPy/CuPy/GPU依存テスト）。この実行をGPU検証とは数えない。
- `tests.test_packed_p_layout.ExplicitPLayoutGPU` と `tests.test_table5_cuda`: 6 pass、0 skip（20.237秒）。
- `compileall` と `git diff --check`: pass。
- isolated no-extra のplan commandはNumPy/CuPyをimportしないことを確認。既存のscale CLI dispatch mockは552を解決し、GPU full run未実施と記録していたが、これはscale trial実施前の静的テスト記録であり、現在のscale trialを否定する記述ではない。no-extra planのimport非依存確認も以前のbounded checkであり、今回新たに実行したものではない。

親がscale trial後、文書化前に再実行した確認：GPU extra全unittestは160件中159 pass・1 skip（50.610秒）、isolated no-extra全unittestは160件中136 pass・24 skip（31.451秒）。後者は `assert` によりNumPy/CuPyが存在しないことを確認した。これらのテストは長時間のscale実験を再実行したものではない。linterは設定されておらず、package buildも対象外。

tinyとpilotは当初の歴史的な結果ペアであり、現在はscaleを加えた全3成果物（tiny、pilot、scale）のsource manifestが同一である。各manifestは30ファイル（両Python packageのtop-level modules、`pyproject.toml`、`uv.lock`）を列挙し、親が現在の全3成果物について各30件のruntime/config SHA256値を照合し、全値が相互に一致することを確認した。manifest captureはGPU初期化前。これは記載範囲のruntime/configファイルの照合であり、完全な環境attestationではない。scale実験の実行HEADは `0b223f31cb1be996f026cff007b766e6993a157a`、branch `feat/table5-inspired-l25`。実装はその時点で未コミットであり、後続commitは再実行されていない。この文書はその未コミット実装を含む状態を記録する。コード・テストはこの文書化作業では変更しない。

実装時に一部の最初のREDはmodule import failureだった。recoveryでは実際に観測した不具合を順次修正したが、すべての振る舞いについて厳密なRED→GREENサイクルを実証したとは主張しない。

## 未実施事項と次の実験

L25 scale trial全体は未完了で、full runner gateは実行・完了していない。550観測の `exactly_r0r1` ケースでは全K pivot、left-inverse、consistency、全復元自己検査、および真値一致を確認した。一方、553入力 tampered-inclusive ケースでは最後のpivot進捗がcolumn 544/550で、その後left-inverse完了前に割当失敗で中断した。left-inverse検査、最終RecoveryResult、復元時のtamper除外のみの確認、truth/replayを完了していない。結果には `full_experiment_completed` / `table5_bridge_gate` がない。小さなpilotや単一完了ケースから一般の最低サンプル数・安全性・再現性を主張しない。必要件数の計数条件は当該構造化線形モデル上の必要条件であり、秘密復元一般の下界でも十分条件でもない。

この記録のscaleコマンドは上記の通り実行済みであり、exit 1で中断した。将来の再実験では実行時の新しい出力名を使い、既存JSON/progressを上書きしない。現runnerにcheckpoint/resumeはなく、失敗した行列位置からの再開はできない。witness/transcriptの巨大配列も保存していないため、final caseだけを将来再生成するにはcase selectionの変更が必要で、現時点で実装済みの手順ではない。capを外す/引き上げる再試行は行っていない。再試行は保留中で、現在実行中のものはない。

Full successは、honest planned observationsの個別受理、tamper除外、`exactly_K` と tampered-inclusive recoveryの `f/s1/s2` 全truth match、全required checks/consistency、期待する部分復元・rank-deficient statusがすべて成立した場合だけ認める。今回のtrialはそのgate未完了であり、full successではない。`undecided`、未完了、自己検査不足は成功にしない。

## Sources

[3] https://web.archive.org/web/20260109002032id_/https://eprint.iacr.org/2024/281.pdf — CMNW24 full version, archived 2026-01-09
[4] https://web.archive.org/web/20260227113214id_/https://eprint.iacr.org/2023/1469.pdf — AFLN23 SLAP, section 5.5, snapshot 2026-02-27
