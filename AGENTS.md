# エージェント向けガイド

## 目的と前提

- このリポジトリは、同じ witness と公開 statement に対する独立チャレンジの対話を繰り返し観測し、公開情報だけから witness を復元できるか調べる研究用プロトタイプです。
- `cmnw24_recovery/` は有限体上の CMNW24 §5.1 Fig. 6 基本方式、`cmnw24_ring/` は Appendix A / Table 4 の環方式を扱います。数式・パラメータ・復元方法を混同しないでください。
- 基本方式の `L` は `Z_q` 成分数です。環方式の `L` は `R_q` 元の個数です。同じ記号でも単位が異なります。
- 論文の厳密再現や暗号学的安全性を主張する実装ではありません。定数時間性、暗号学的乱数、安全性評価を提供せず、Fiat–Shamir、HNF 最適化、知識健全性・抽出器・MSIS 安全性も実装・検証していません。
- README や実験報告にある既存結果は、その記載条件・実装・シードに限る記録です。現在のコードの検証や新しい実験の結果として流用しないでください。

## まず読む資料

- `README.md`: 基本方式の定義、範囲、CPU の使い方、限界。
- `docs/experiment-report.md`: 基本方式の詳しい資料。
- `docs/table4-experiment.md`: 環方式、CUDA backend、資源・実験上の注意。
- `docs/specs/table5-inspired-l25.md` と `docs/table5-inspired-experiment.md`: 別 namespace の Table 5-inspired sparse CUDA 実装仕様と実験記録。これは Table 4 経路そのものでも Table 5 の厳密再現でもない。pilot/full の実施範囲を区別してください。
- `pyproject.toml`: Python バージョンと依存関係。
- 振る舞いを変える場合は、対象実装と対応する `tests/` を読み、公開 API・CLI 呼び出し元も確認してください。
- 文書とコードが食い違う場合、現在のコードとテストを確認してから文書を直してください。履歴的な実験メモだけを根拠に現行動作を決めないでください。

## ソース構成

- `cmnw24_recovery/`: 有限体演算 (`field.py`)、写像・gadget (`kron.py`)、パラメータ (`params.py`)、基本方式 (`scheme.py`)、公開復元 (`recovery.py`)、小規模密モデル (`oracle.py`)、実験・見積もり (`experiments.py`, `cost.py`)、CLI (`cli.py`)。
- `cmnw24_ring/`: 環演算 (`ring.py`)、環方式のパラメータ・プロトコル・公開復元・実験・CLI。
- `cmnw24_ring/packed.py`, `cuda_backend.py`, `packed_kernels.py`, `cuda_experiments.py`: optional NumPy/CuPy packed CUDA 経路と厳密整数 GPU kernel。
- `tests/`: `unittest` による算術、プロトコル、復元、容量、CLI、CUDA 回帰検査。
- `results/`: 実験結果・進捗・provenance 等の記録。既存物は不変の成果物として扱ってください。

## 開発環境と確認コマンド

- Python 3.11 以上、依存管理は `uv`。既定 CPU 経路は標準ライブラリのみです。`pyproject.toml` は `package = false` なので、プロジェクトを wheel/package として build しないでください。定義されていない formatter・linter 設定も仮定しないでください。
- CUDA は optional `gpu` extra（NumPy と CuPy）です。利用環境で `uv sync --extra gpu` を選びます。CUDA を明示した実行は GPU 不在時に失敗し、CPU に自動 fallback しません。
- CPU テスト: `uv run --offline python -m unittest discover -s tests -t . -v`
- CUDA 統合テスト: `uv run --offline --extra gpu python -m unittest discover -s tests -t . -v`
- CUDA 配列レイアウト回帰を対象ホストで実行: `uv run --offline --extra gpu python -m unittest tests.test_packed_p_layout.ExplicitPLayoutGPU -v`。GPU 対応ホストでこのテストが実際に実行されたことを確認してください。
- 構文確認: `uv run --offline python -m compileall -q cmnw24_recovery cmnw24_ring tests`
- 差分の空白検査: `git diff --check`
- オフライン実行は必要な依存が cache 済みの場合に限ります。依存不足で走らなかったテストや GPU skip は、合格・検証済みとして報告しないでください。
- 確認結果は CPU と GPU、実行済みと skip を区別して報告してください。GPU 機能はドライバ・CuPy・CUDA 対応機器に依存します。

## 正しさと実装上の不変条件

- honest prover は witness を使いますが、復元器と verifier は公開パラメータ・statement・transcript のみを受け取ります。真の witness との比較は復元後に実験 runner が行い、復元器へ渡さないでください。
- transcript ごとに独立検証し、拒否された観測は復元から除外します。復元後は公開データのみで関係・再計算・受理済み全 transcript の再現を検査し、runner で `f` と各 witness 層の完全一致も確認します。
- `recovered` と `rank_deficient`、部分層の復元と完全復元を区別してください。フル成功を報告する条件は実装の明示的 gate と自己検査を満たすことです。テストや run gate を弱めて成功扱いにしないでください。
- セッション数の計数下界は、その構造化線形モデルで必要な条件です。秘密復元全般の下界でも、十分条件でもありません。
- 環係数は `Z_q` 上の exact modular arithmetic です。浮動小数点近似や `uint64` の unchecked wraparound を使わないでください。特に `q` が 64-bit 近傍の場合、積・累積・符号付き和の各段階で安全な modular reduction を保ってください。
- exact ring pivot は非零でも必ずしも unit ではありません。bounded-rank fallback が未確定（undecided）の場合、成功に変換しないでください。
- CuPy RawKernel は生のメモリ配置に注意が必要です。kernel が C-contiguous を前提にする入力では、論理要素順と shape/stride を検査・正規化してください。明示 `P` の Fortran-order・stride 配列について `tests/test_packed_p_layout.py` の host と実 GPU 回帰を保ってください。
- VRAM 使用量を抑えるには packed arrays、`P` seed の再生成、column tiling を優先し、全 `P` の保持や全 RHS の複製を避けてください。source proof は reference として残してください。
- 環方式の capacity/padding 条件を保ち、容量不足時に係数を黙って切り捨てたり、`L` を暗黙に縮めたりしないでください。
- Table5-inspired scalar `L` は `Z_q` 係数数、対応する `L_ring` は `R_q` 元数であり、Table 4 の `L`（`R_q` 元数）と混同しないでください。新規結果の状態・provenance・フル成功gateを記述するときは、JSONとprogressを照合し、pilot sampleをfull recoveryと呼ばないでください。

## 変更と実験の進め方

- 編集前に対象コード、呼び出し元、関連テストを読みます。振る舞いを変える修正は、まず失敗する回帰テストを追加し、その後実装し、該当テストと必要な全体テストを実行してください。
- コメントを追加する場合は日本語で書き、式や制約の理由を記してください。必要に応じて小規模で標準的な依存は最小限追加できます。主要な依存・大規模ライブラリ、テスト framework の追加や大規模な設計変更は、ユーザーに確認してから行ってください。
- 既定の確認は小規模テストと中間規模の smoke に留めます。`L=2^20` の full run、大量 dump、長時間 benchmark を変更確認だけのために実行しないでください。曖昧な実行範囲や高コスト実験は先に許可を得てください。
- benchmark を頼まれた場合も、要求されたパラメータと環境を確認し、小さな pilot の結果を見てから時間・メモリを見積もります。CPU RSS、GPU live allocation、CuPy pool、総 VRAM は異なる指標として報告し、kernel 単体や CPU 推定から実験全体の速度比を作らないでください。
- 結果を記録する実験では、パラメータ、seed/RNG、host/device、処理段階、件数、結果・検査、制約、成果物 path を記載します。時間は測定範囲を明確にします。provenance hash は実際に取得・照合した範囲のみ述べ、既存結果を新バージョンで再実行したかのように表現しないでください。
- 既存 `results/` は上書きせず、リポジトリ内の新しい出力名を使います。full run の実行中にソースを編集しないでください。`.env`、`.ssh`、資格情報を読まず、ユーザーの未追跡ファイルを削除・上書きしないでください。
- 実験や確認のために特定 OS・WSL・GPU の固定パスを仮定しないでください。CUDA の利用可否は実行環境で確認します。

## Git と報告

- ユーザーの指示なしに branch の作成・切替、commit、push、merge をしないでください。作業中の差分を保ち、意図したファイルだけを扱います。
- commit や PR を明示的に依頼された場合、commit message と PR/issue の文章は英語にします。
- 最終報告には変更ファイル、実行した確認と実際の結果、GPU テストの実行または skip、未確認の点を簡潔に記載してください。
