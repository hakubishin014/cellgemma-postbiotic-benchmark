# Red-Team Adversarial Critic Audit Log (Phase 1 / Gate 1)

- **Audit Date:** 2026-12-05
- **Auditor Role:** Independent Adversarial Reviewer 2 / Red-Team Critic (Clean Session, Gemini 4 Carbon High)
- **Target Phase:** Phase 1 — Gate 1 External Organoid / Epithelial Perturbation Benchmark
- **Gate 1 Pre-registered Verdict on Original Route B:** **UNCONDITIONAL FAIL (`NO-GO` for Route B IBD 20-Metabolite Atlas)**
- **Single Binding Strategic Recommendation:** **`PIVOT-B`（厳密診断ベンチマーク論文［Diagnostic Benchmark］へのピボット；ただし「In-Distribution 代謝産物による未検証 IBD アトラス縮小強行」は棄却し、Phase 2–5 の 51,000 推論アトラス構築は即時中止）**

---

## 0. 一次検証対象ファイル一覧（全件直接読解・実測検算済み）

本監査では要約の孫引きを一切排除し、以下の一次資料・実装コード・単体テスト・外部 SSD 実測ファイル（生カウント行列、GSM メタデータ、正解 DEG `.parquet`、推論出力 `.jsonl`、評価集計 `.csv`/`.json`）を直接読み込んで突合した。

- **プロジェクト規約・計画書・既存監査文書:**
  - [GEMINI.md](file://./GEMINI.md#L1-L33)
  - [RESEARCH_PLAN.md](file://./docs/RESEARCH_PLAN.md#L12-L219)
  - [SMOKE_TEST_REPORT.md](file://./docs/SMOKE_TEST_REPORT.md#L1-L52)
  - [GATE1_METRICS_SUMMARY.md](file://./docs/GATE1_METRICS_SUMMARY.md#L1-L191)
  - [METABOLITE_OVERLAP_AUDIT.md](file://./docs/METABOLITE_OVERLAP_AUDIT.md#L1-L49), [GATE1_SCHEMA_AUDIT.md](file://./docs/GATE1_SCHEMA_AUDIT.md#L1-L74), [CELLGEMMA_SPEC_AUDIT.md](file://./docs/CELLGEMMA_SPEC_AUDIT.md#L1-L54), [LITERATURE_AUDIT.md](file://./docs/LITERATURE_AUDIT.md#L1-L163), [ROUTE_DECISION_LOG.md](file://./docs/ROUTE_DECISION_LOG.md#L1-L36)
  - [metabolites.yaml](file://./configs/metabolites.yaml#L1-L263), [cohorts.yaml](file://./configs/cohorts.yaml#L1-L199), [cellgemma_prompt.yaml](file://./configs/cellgemma_prompt.yaml#L1-L77)
- **実装コード・単体テスト（`pytest` 49 passed 実走確認済み）:**
  - [gate1_pipeline.py](file://./src/preprocess/gate1_pipeline.py#L1-L1183)
  - [eval_gate1.py](file://./src/evaluation/eval_gate1.py#L1-L1373)
  - [prompt_builder.py](file://./src/inference/prompt_builder.py#L1-L154), [run_gate1.py](file://./src/inference/run_gate1.py#L1-L506), [check_training_overlap.py](file://./src/audit/check_training_overlap.py#L1-L415)
  - [test_gate1_preprocess.py](file://./tests/test_gate1_preprocess.py#L1-L189), [test_gate1_eval.py](file://./tests/test_gate1_eval.py#L1-L573)
- **外部 SSD 一次実測データ・評価テーブル:**
  - [per_contrast_metrics.csv](file://data/gate1_processed/eval_tables/per_contrast_metrics.csv#L1-L85), [per_split_metrics.csv](file://data/gate1_processed/eval_tables/per_split_metrics.csv#L1-L233)
  - [tier_stratified_metrics.csv](file://data/gate1_processed/eval_tables/tier_stratified_metrics.csv#L1-L17)
  - [baseline_comparisons.csv](file://data/gate1_processed/eval_tables/baseline_comparisons.csv#L1-L49)
  - [systema_specificity.csv](file://data/gate1_processed/eval_tables/systema_specificity.csv#L1-L33)
  - [active_token_gating.csv](file://data/gate1_processed/eval_tables/active_token_gating.csv#L1-L175)
  - [inflammation_context_shift.csv](file://data/gate1_processed/eval_tables/inflammation_context_shift.csv#L1-L9), [gate1_eval_summary.json](file://data/gate1_processed/eval_tables/gate1_eval_summary.json#L1-L800), [manifest_summary.json](file://data/gate1_processed/manifest_summary.json#L1-L748)
  - `GSE298547` 生カウント CSV 3 種（`fig3`, `figS4`, `fig4`）、[GSE298547_sample_metadata.tsv](file://data/gate1_benchmarks/GSE298547/GSE298547_sample_metadata.tsv#L1-L88)、`ground_truth_degs/*.parquet`、[gate1_outputs.jsonl](file://data/gate1_processed/inference_outputs/gate1_outputs.jsonl#L1-L30)、`reference/*_mean_delta_global.json`

---

## 論点 1：実装バグ・符号反転・評価指標欠陥のコード監査（最優先）

### 1-1. `GSE298547__HCT116_6h_*` の強負相関（`W-r = -0.661`）の真相断定

**【断定結論】**  
**「符号反転バグ」でも「元データの列名入れ違い」でもない（バグ可能性を 100% 棄却）。**  
原因は、**① 6h 急性代謝応答（特に HDAC 阻害活性を持たずアセチル CoA 基質として翻訳・酸化的リン酸化を一過性亢進させる酢酸 6h）と 24h 後期増殖停止応答の生物学的乖離** に加え、**② `CellGemma` が未学習 Zero-Shot SMILES に対して化学構造を解読できず、`Source:` 最上位のリボソーム・解糖系・細胞骨格遺伝子群を一律に `-GENE`（発現低下）と出力する「24h 汎用薬物ストレス／翻訳抑制プライア」を盲目的に適用したため、6h 実測応答と真っ向から逆転した現象** である。

**【一次根拠】**
1. **コントラスト定義コードの検算（正常）:**
   - [gate1_pipeline.py](file://./src/preprocess/gate1_pipeline.py#L676-L698) にて、`GSE298547_RNAseq_HCT116_DMEM_6hr_SCFAs_fig3_counts.csv.gz` から `control_cols=["vehicle_r1", "vehicle_r2", "vehicle_r3"]`, `treated_cols=[f"{prefix}_r1", f"{prefix}_r2", f"{prefix}_r3"]`（`Propionate`, `Butyrate`, `Acetate`）を抽出している。
   - [gate1_pipeline.py](file://./src/preprocess/gate1_pipeline.py#L246-L277) の `run_pydeseq2_deg` は `DeseqStats(dds, contrast=["condition", "treated", "control"])` を呼び出しており、厳密に $\log_2(\text{treated} / \text{control})$ を算出している。
2. **GEO 生カウント行列および GSM メタデータの直接検算（列入れ違いなし）:**
   - [GSE298547_sample_metadata.tsv](file://./src/audit/download_gate1_data.py#L68-L103)（実ファイル `GSM9016885–GSM9016896`）および `fig3` 生カウント行列の群平均値を直接照合した結果、古典的 HDAC 阻害／SCFA 誘導マーカーは `vehicle` → `Acetate` → `Propionate` → `Butyrate` の順に **生カウント段階で明確に単調増加** し、増殖・がん原遺伝子は **単調減少** している：
     - `CDKN1A` (p21): `1,094.0` → `1,710.3` → `2,279.7` → `2,465.7`（`split_0` 正解 `stat = +2.58, +10.12, +10.64`）
     - `H1-0`: `3,421.3` → `6,202.0` → `9,874.3` → `10,709.3`（正解 `stat = +5.10, +17.27, +16.96`）
     - `DHRS2`: `37.7` → `82.7` → `815.0` → `1,748.3`（正解 `stat = +2.78, +22.55, +29.07`）
     - `FOS`: `31.3` → `54.7` → `105.0` → `253.7`（正解 `stat = +1.39, +5.79, +12.16`）
     - `MYC`: `2,489.7` → `2,778.3` → `1,638.0` → `850.7`（正解 `stat = -1.83, -9.28, -15.70`）
     - `CCND1`: `11,028.7` → `12,389.3` → `7,681.3` → `3,975.3`（正解 `stat = -1.49, -9.18, -16.64`）
     - `MKI67`: `4,156.0` → `2,155.0` → `2,186.3` → `1,235.0`（正解 `stat = -9.27, -3.91, -15.52`）
3. **決定的反証：同一 6h 対照 `Source:` に対する `vorinostat_positive_control` は強い正相関を示す:**
   - [per_contrast_metrics.csv](file://data/gate1_processed/eval_tables/per_contrast_metrics.csv#L65-L69) において、全く同じ `GSE298547__HCT116_6h_vehicle` を `Source:` とした `vorinostat_positive_control`（`mode_b_tahoe`）は、`HCT116_6h_butyrate` 実測 DEG に対して **`W-Spearman = +0.480`（`SignAcc@50 = 0.667`）**、`HCT116_6h_propionate` 実測 DEG に対して **`W-Spearman = +0.497`（`SignAcc@50 = 0.727`）** を記録している。もし 6h データに符号反転バグがあれば、`Vorinostat` も `-0.48`〜`-0.50` に反転していなければならない。
4. **なぜ Target（`acetate`, `propionate`, `butyrate`）と `random_smiles` が 6h で大崩壊したのか（推論トークンの直接検視）:**
   - 正解 DEG 間の全遺伝子 Spearman 相関をとると、`6h_butyrate` と `24h_butyrate` は `r = +0.735`（`6h_propionate` と `24h_butyrate` は `r = +0.754`）と高い一方、HDAC 阻害作用をほぼ持たない **`6h_acetate` と `24h_butyrate` は `r = +0.244`（対 `HPLM_24h_butyrate` `r = +0.172`、対 `Caco2_16h_butyrate` `r = +0.001`）** まで乖離する。
   - `gate1_outputs.jsonl` で `GSE298547__HCT116_6h_acetate`（`mode_b_tahoe`, `seed=42`）の予測上位 20 遺伝子を確認すると：
     - **予測 `DN` 上位:** `ACTG1, RPLP0, RPL7A, PRDX1, RPSA, KRT18, PABPC1, RPL8, GAPDH, RPL13, HMGA1, PFN1, CCND1, FTH1, TUBA1B, EEF1A1, RPL13A, RPL9, FTL, PTMA`（＝ [GSE298547__HCT116_6h_acetate__split_0.json](file://data/gate1_processed/baselines/GSE298547__HCT116_6h_acetate__split_0.json#L12-L50) の `Source:` 最上位ハウスキーピング・リボソーム遺伝子群そのもの）。
     - **予測 `UP` 上位:** `PIAS2, TRA2A, FAM168A, MDM2, HELZ, DYRK1A, KMT2C, OGA, TRA2B, RBM33, ... SMG1`（核内スプライシング・長鎖転写産物群；`random_smiles_control` も `TRA2A, SMG1, RBM33, FAM168A, ZNF148, OGT` を同様に `UP` 予測）。
   - 6h 酢酸添加時の HCT116 ではアセチル CoA 供給により翻訳・ミトコンドリア遺伝子群が急性上昇（モデル予測 Top-30 `DN` 遺伝子の実測平均 `stat = +3.47`、87% が正！）し、`SMG1`（`stat = -8.5`）等の長鎖核内遺伝子が低下（モデル予測 Top-30 `UP` 遺伝子の実測平均 `stat = -2.67`、80% が負！）するため、`W-r = -0.661`（Mode A `-0.653`）という強烈な負相関が生じた（`random_smiles_control` も同条件で `W-r = -0.444 / -0.423`、`cell_context_null` も `-0.532 / -0.379`）。
   - さらに致命的な事実として、24h で一見好成績に見えた `GSE298547__HCT116_HPLM_24h_butyrate`（`W-r = +0.248`）の予測トークンを検視すると、モデルは **`down_genes` 第 1 位に `-H1-0` を出力** している（実測 `H1-0` は `stat = +16.58`, `padj = 1.14e-60` の超強発現誘導！）。24h で正相関になったのは、単に 24h 増殖停止でリボソーム遺伝子群（`RPS3, RPL7, RPL13A, RPS2, RPL26, RPLP0`）が実際に低下し、モデルの汎用ストレステンプレートと偶然符号が一致しただけに過ぎない。

---

### 1-2. 陽性対照 `Entinostat` の `DE AUROC = 0.502–0.503` 張り付き原因と `DE AUPRC` リークバグの発見

**【断定結論】**  
`Entinostat`（`SignAcc@50 = 0.820`, `W-Spearman = +0.570`）で `DE AUROC` が `0.502–0.503` に張り付いた原因は、**100% 評価設計上の構造的ゼロ埋め希釈（`max_new_tokens=512` による約 160〜180 コンセンサス遺伝子以外の約 14,900 遺伝子への `0.0` 代入 × 実測陽性 DEG 約 5,895 遺伝子の巨大母集団）** である。  
**さらに本監査で、`eval_gate1.py` の `de_auprc` 計算に重大な「正解 `padj` ソート順タイブレークリークバグ」が存在することを新たに特定した。** ただし、主判定指標（`SignAcc@50`, `Weighted Spearman`）はこれらのバグの影響を一切受けないため、Gate 1 不合格判定自体は揺るがない。

**【一次根拠と数理証明】**
1. **`DE AUROC` の代数的上限崩壊（[eval_gate1.py](file://./src/evaluation/eval_gate1.py#L285-L317)）:**
   - `run_gate1.py`（[SMOKE_TEST_REPORT.md](file://./docs/SMOKE_TEST_REPORT.md#L22)）は `max_new_tokens=512`（最大 256 遺伝子）で打ち切る。`Entinostat`（`split_0`, `mode_b_tahoe`）の R=5 コンセンサス遺伝子数は $K = 160$（3 split 平均 `178.0`）である一方、`deg_df` の全遺伝子数は $N = 15,064$、正解陽性遺伝子数（`padj < 0.05` かつ `|log2FC| >= 0.5`）は **$P = 5,817$（全体の `38.6%`；3 split 平均 `5,895.3`）**、陰性は $M = 9,247$ に達する（[per_contrast_metrics.csv](file://data/gate1_processed/eval_tables/per_contrast_metrics.csv#L77)）。
   - [eval_gate1.py](file://./src/evaluation/eval_gate1.py#L310) の `y_score = np.array([abs(pred_map[g][0]) if g in pred_map else 0.0 for g in genes])` により、**全体の `98.94%` にあたる `14,904` 遺伝子が `y_score = 0.0` の同順位タイ** となる。
   - `stats.rankdata` の平均順位タイ処理下では、非ゼロ予測 $K$ 個中 $K_+$ 個が真陽性・$K_-$ 個が偽陽性のとき、AUROC は厳密に次式で制約される：
     $$\text{AUROC} \approx 0.5 + \frac{1}{2}\left(\frac{K_+}{P} - \frac{K_-}{M}\right)$$
   - すなわち、**160 遺伝子すべてが 100% 真陽性（$K_+ = 160, K_- = 0$）である神託（Oracle）モデルですら、理論上の最大 AUROC は $0.5 + \frac{160}{2 \times 5817} = \mathbf{0.5138}$ にしかならない**。実測値（$K_+ = 99, K_- = 61$、適合率 `61.9%` vs 基底率 `38.6%`）を代入すると $0.5 + 0.5(99/5817 - 61/9247) = 0.5052$（ランク重み込み 3 split 平均 `0.5026`）となり、実測値と完全一致する。
   - また、`baseline_var_rank` が `DE AUROC = 0.512` で Target（`0.499`）に有意勝利（`p_two_sided = 0.021–0.025`, [baseline_comparisons.csv](file://data/gate1_processed/eval_tables/baseline_comparisons.csv#L7)）した理由も、`baseline_var_rank` が `top_k = 1,000` 個の非ゼロスコアを持ち（[gate1_pipeline.py](file://./src/preprocess/gate1_pipeline.py#L405-L410)）、非ゼロ支持集合のサイズがモデルの約 5.6 倍広いためである。[SMOKE_TEST_REPORT.md](file://./docs/SMOKE_TEST_REPORT.md#L22) の「`max_new_tokens=512` で `DE AUROC/AUPRC` を完全カバーできる」という記述は数理的に誤りである。
2. **新規摘発バグ：`de_auprc` における正解 `padj` ソート順リーク（[eval_gate1.py](file://./src/evaluation/eval_gate1.py#L277-L281) × [gate1_pipeline.py](file://./src/preprocess/gate1_pipeline.py#L285)）:**
   - `gate1_pipeline.py`（L285 および L371）は保存前に `deg_df` を `["padj", "pvalue"]` 昇順にソートしている。
   - 一方、`eval_gate1.py` L277 の `_binary_auroc_auprc` はタイ処理を一切行わず **安定ソート `np.argsort(-y_score, kind="mergesort")`** で適合率を積算している。その結果、`y_score == 0.0` で並んだ約 14,900 遺伝子の内部で **正解 `padj < 0.05` の全陽性遺伝子が陰性遺伝子より常に先頭に並ぶリーク** が発生している。
   - 実測検算：`Entinostat split_0` に対して **全要素ゼロの無情報ベクトル `np.zeros(15064)`** を入力すると、`padj` ソート済み `deg_df` では **`de_auprc = 0.9334`**（ランダム順 `deg_df` では基底率通りの `0.3875`）が出力される。[tier_stratified_metrics.csv](file://data/gate1_processed/eval_tables/tier_stratified_metrics.csv#L4) で Tier 3（`W-r = -0.033`）の `de_auprc_mean` が `0.625` と異常に高い原因はすべてこのバグによる。
   - さらに [test_gate1_eval.py](file://./tests/test_gate1_eval.py#L191-L214) の単体テストがこの両欠陥を見逃した理由は、ダミーデータ（`UP 30 + DN 30 + NEU 60 = 120` 遺伝子）で陽性 60 遺伝子を 100% すべて非ゼロ予測（$K = P = 60$）させていたためである。

---

### 1-3. `mean_global_baseline`（`SignAcc@50 = 0.536` > Target `0.470`）の計算定義・リーク監査

**【断定結論】**  
**テストデータの正解リークは一切ない。** `mean_global_baseline` が Tier 3 Target を上回ったのは、公開訓練セット（`Tahoe-100M` / `SciPlex-3`）から事前計算された静的な「汎用化合物摂動ストレス平均ベクトル（`PPP1R15A, HSP90AB1` 上昇／ミトコンドリア `MT-CO3, MT-ND1, GAPDH` 低下）」が in vitro 摂動実験の非特異的ストレス方向と緩やかに一致した（`0.536`）のに対し、`CellGemma` の Zero-Shot 予測（`0.470`）がコイン投げ未満に崩壊したためである。

**【一次根拠と定義上の留意点】**
1. **データリーク不在の確認:**
   - [eval_gate1.py](file://./src/evaluation/eval_gate1.py#L816-L840) の `_evaluate_mean_global_baseline` が参照する `{tahoe,l1000,sciplex}_mean_delta_global.json` は、`google/cellgemma-e4b` 公式リポジトリ同梱の固定パラメータ（[CELLGEMMA_SPEC_AUDIT.md](file://./docs/CELLGEMMA_SPEC_AUDIT.md#L27-L29)）であり、Gate 1 の GEO 7 データセットとは完全に独立している。
   - `SignAcc@50` の評価では `_interleaved_top_k(up, dn, gt_idx, k=50)` により Target と全く同じ上位 50 遺伝子（UP 25 + DN 25）で方向一致率を計算しており、評価遺伝子数の不均衡もない（なお `weighted_spearman` のみ `up[:500] + dn[:500] = 1,000` 遺伝子を使用しており Target の約 170〜210 遺伝子より広い）。
2. **Mode B における「残差 vs 全体変化量」の意味論的留意点（判定への影響なし）:**
   - 厳密には Mode B プロンプト（[cellgemma_prompt.yaml](file://./configs/cellgemma_prompt.yaml#L20-L26)）では、モデルは `Mean Global prediction:` からの **残差** を予測するよう指示される一方、`eval_gate1.py` は Target（残差）と `mean_global_baseline`（平均シフト自体）の双方を生の正解 $\Delta_{\text{true}}$ と直接比較している。
   - **しかし、この定義差は Target 敗北の言い訳にはならない。** なぜなら、`Mean Global == Source`（平均シフト $= 0$、すなわち「残差 $\equiv$ 全体変化量」で定義上のズレが完全にゼロ）である **Mode A (`mode_a_zero_shift`)** においても、Tier 3 Target は **`SignAcc@50 = 0.4702`, `W-Spearman = -0.0328`** と全く同じ値に沈んでおり（[tier_stratified_metrics.csv](file://data/gate1_processed/eval_tables/tier_stratified_metrics.csv#L4)）、パラメータゼロの静的 `tahoe_mean_delta_global` ベクトル単体（`SignAcc@50 = 0.5363`, `W-Spearman = +0.0561`）に完敗しているからである（Csendes et al. 2025; Viñas et al. 2025 の批判通り）。

---

## 論点 2：事前登録 Gate 1 基準に対する機械的合否判定（チェリーピッキング厳禁）

### 2-1. 事前登録基準との機械的照合表

[RESEARCH_PLAN.md](file://./docs/RESEARCH_PLAN.md#L151-L154) Task 1.4 の事前登録 GO 基準：
> *「GO: 置換検定 p 値 0.05 未満でランダム SMILES・Mean Global・Cell-Context-Null を有意に上回り、陽性対照が分離、かつ酪酸応答方向が整合。」*

[baseline_comparisons.csv](file://data/gate1_processed/eval_tables/baseline_comparisons.csv#L1-L49) および [inflammation_context_shift.csv](file://data/gate1_processed/eval_tables/inflammation_context_shift.csv#L1-L9) の実測値を機械的に当てはめた結果は以下の通りである：

| 事前登録 GO 要件 | 評価スコープ / モード | 実測値（Target vs Baseline） | 置換検定 `p (greater)` | 判定 |
|---|---|---|---|---|
| **1. vs `random_smiles_control`** | `all_contrasts (n=21)` Mode A / Tahoe | `SignAcc@50`: `0.500 vs 0.482` / `0.504 vs 0.463`<br>`W-r`: `0.012 vs 0.053` / `0.010 vs -0.023` | `0.2477` / `0.0625`<br>`0.7977` / `0.2549` | **FAIL** |
| **1'. vs `random_smiles_control` (Tier 3)** | `tier3_strict_zero_shot (n=16)` Mode A / Tahoe | `SignAcc@50`: `0.470 vs 0.466` / `0.470 vs 0.445`<br>`W-r`: `-0.033 vs 0.008` / `-0.040 vs -0.061` | **`0.4470` / `0.2013`**<br>**`0.7668` / `0.3431`** | **FAIL**（8/16 で乱数 SMILES 以下） |
| **2. vs `mean_global_baseline`** | `all_contrasts (n=21)` L1000 / SciPlex / Tahoe | `SignAcc@50`: `0.495 vs 0.495` / `0.502 vs 0.535` / `0.504 vs 0.515` | `0.5087` / `0.8094` / `0.5887` | **FAIL** |
| **2'. vs `mean_global_baseline` (Tier 3)** | `tier3_strict_zero_shot (n=16)` Tahoe | `SignAcc@50`: **`0.470 vs 0.536`**（Diff `-0.067`）<br>`W-r`: **`-0.040 vs +0.056`**（Diff `-0.096`） | **`0.9165`**<br>**`0.8991`** | **FAIL**（10/16 で静的平均以下） |
| **3. vs `cell_context_null`** | `tier3_strict_zero_shot (n=16)` Mode A / Tahoe | `SignAcc@50`: `0.470 vs 0.393` / `0.470 vs 0.403`<br>`W-r`: `-0.033 vs -0.134` / `-0.040 vs -0.124` | `0.0058` / `0.0066`<br>`0.0202` / `0.0394` | 形式上 p<0.05 だが **Target 自体が `<0.50` / 負相関**（※注） |
| **4. vs `baseline_var_rank`** | `tier3_strict_zero_shot (n=16)` Mode A / Tahoe | `DE AUROC`: `0.498 vs 0.510` / `0.499 vs 0.510` | **`0.9214` / `0.9146`** | **FAIL**（指標希釈あり） |
| **5. 酪酸応答方向の整合性** | 酪酸単剤全 7 コントラスト（Tier 3） | 2 件が負相関（`T84` `-0.175`, `HCT116_6h` `-0.196`）、2 件がゼロ近傍（`HCT116_24h` `+0.056`, `1mM` `+0.079`）、上位 2 件も `Pathway NES r = -0.120〜-0.154` | — | **FAIL** |
| **6. 炎症下応答変化の再現** | `GSE312490` ヒト初代エンテロイド（WT vs NEC） | 非炎症 `W-r = -0.050〜-0.164`、炎症 `W-r = -0.134〜-0.265`；センチネル 18 遺伝子すべて予測スコア `0.0` | — | **FAIL** |

> *※注（`cell_context_null` の見かけの有意差のカラクリ）：* Target の `SignAcc@50` は `0.470`（ランダム `0.500` 未満）、`W-r` は `-0.033` であるにもかかわらず `cell_context_null` に勝っているのは、`Source:` 遺伝子順位をシャッフルすると本来低発現の遺伝子が `Source:` 先頭に置かれ、モデルがそれを機械的に `-GENE` と出力して強負相関（`W-r = -0.134`）に転落したからに過ぎない。Target に正の予測力がある証拠では全くない。

### 2-2. 「24h 高濃度酪酸だけ見れば当たっている」という事後解釈の断罪（HARKing 監査）

「`GSE200309__butyrate_10mM`（`SignAcc@50 = 0.627`, `W-r = +0.271`）や `GSE298547__HCT116_HPLM_24h_butyrate`（`SignAcc@50 = 0.707`, `W-r = +0.264`）では当たっているから、24h 高濃度酪酸に限定して GO できる」という主張は、**統計学・科学哲学の双方において一切許容されない典型的なチェリーピッキング／HARKing（Hypothesizing After the Results are Known）** である。理由は 3 点で完全に論破される：

1. **同一「24h・5 mM 酪酸」条件内での再現失敗:** 同じ `GSE298547` 内の同一細胞株・同一濃度・同一 24h 曝露である `GSE298547__HCT116_24h_butyrate`（DMEM 培地 24h 5 mM 酪酸；`HPLM_24h_butyrate` との実測全遺伝子 `stat` 相関は `r = +0.831` と極めて高い）では、**`SignAcc@50 = 0.460`（Mode A）／`0.447`（Mode B Tahoe）、`W-Spearman = +0.056`／`+0.017`（`p = 0.55–0.71`）と完全に無相関へ崩壊** している（[per_contrast_metrics.csv](file://data/gate1_processed/eval_tables/per_contrast_metrics.csv#L54-L57)）。またヒト大腸上皮 T84 細胞の 5 mM 酪酸（`GSE198478__T84_butyrate_5mM`）でも **`SignAcc@50 = 0.340`, `W-r = -0.175`** と逆転している。
2. **「当たっている」ように見える 2 条件ですら経路レベルでは逆方向:** `GSE298547__HCT116_HPLM_24h_butyrate` の `Pathway NES Spearman` は **`-0.120`（Mode A）／`-0.154`（Mode B Tahoe）、経路符号一致率はわずか `19.4%`（12 モジュール中約 2 個）**、`GSE200309__butyrate_10mM` でも **`Pathway NES Spearman = -0.038`／`-0.118`（符号一致率 `27.8%`／`22.2%`）** である（[per_contrast_metrics.csv](file://data/gate1_processed/eval_tables/per_contrast_metrics.csv#L30-L33)）。論点 1-1 で示した通り、古典的ヒストン標的 `H1-0` を `-H1-0`（減少 1 位）と真逆に予測しつつ、24h 増殖停止に伴うリボソーム遺伝子群の低下だけで見かけの `W-r ≈ 0.25` を稼いでいるに過ぎない。
3. **次項（論点 3）の通り、その 2 条件を含む全酪酸条件で固定プロンプト `Vorinostat` に大差で敗北している。**

---

## 論点 3：`vorinostat_positive_control` 完敗問題の徹底解剖

### 3-1. 全 Tier 3（16 コントラスト）および全酪酸・プロピオン酸（10 コントラスト）直接対決表

[per_contrast_metrics.csv](file://data/gate1_processed/eval_tables/per_contrast_metrics.csv#L14-L85) から、各実験の正解 DEG に対して「当該代謝産物本人の SMILES を入れた `Target`」と「固定の `Vorinostat` SMILES（`5 uM`）を入れた `vorinostat_positive_control`」「`random_smiles_control`」「`mean_global_baseline`」を 1 対 1 で突き合わせた結果は以下の通りである（代表として `mode_b_tahoe` および `mode_a_zero_shift` の `W-Spearman` / `SignAcc@50` を記載）：

| Contrast ID | 代謝産物 | Mode A Target `SA@50` / `W-r` | Mode A **Vorinostat** `SA@50` / `W-r` | Mode A RandSMILES `W-r` | Mode B Tahoe Target `SA@50` / `W-r` | Mode B **Vorinostat** `SA@50` / `W-r` | Mode B MeanGlobal `SA@50` / `W-r` | 本人 SMILES 勝敗 |
|---|---|---:|---:|---:|---:|---:|---:|---|
| `GSE298547__HCT116_HPLM_24h_butyrate` | Butyrate | `0.707` / `+0.264` | **`0.813` / `+0.529`** | `+0.052` | `0.713` / `+0.248` | **`0.820` / `+0.507`** | `0.480` / `+0.042` | **Vorinostat 圧勝** |
| `GSE200309__butyrate_10mM` | Butyrate | `0.627` / `+0.271` | **`0.887` / `+0.664`** | `-0.001` | `0.627` / `+0.210` | **`0.887` / `+0.678`** | `0.487` / `+0.076` | **Vorinostat 圧勝** |
| `GSE298547__Caco2_16h_butyrate` | Butyrate | `0.613` / `+0.164` | **`0.927` / `+0.708`** | `+0.063` | `0.547` / `+0.151` | **`0.920` / `+0.667`** | `0.493` / `+0.118` | **Vorinostat 圧勝** |
| `GSE298547__HCT116_24h_butyrate` | Butyrate | `0.460` / `+0.056` | **`0.827` / `+0.583`** | `-0.119` | `0.447` / `+0.017` | **`0.773` / `+0.618`** | **`0.513`** / `-0.013` | **Vorinostat & MG 勝** |
| `GSE200309__butyrate_1mM` | Butyrate | `0.513` / `+0.079` | **`0.553` / `+0.140`** | `+0.019` | `0.533` / `+0.087` | **`0.553` / `+0.142`** | `0.447` / `-0.153` | **Vorinostat 勝** |
| `GSE298547__HCT116_6h_butyrate` | Butyrate | `0.387` / `-0.196` | **`0.580` / `+0.368`** | `-0.281` | `0.413` / `-0.161` | **`0.667` / `+0.480`** | **`0.580` / `+0.125`** | **Vorinostat & MG 圧勝** |
| `GSE198478__T84_butyrate_5mM` | Butyrate | `0.340` / `-0.175` | **`0.680` / `+0.450`** | **`+0.204`** | `0.390` / `-0.136` | **`0.660` / `+0.411`** | **`0.520` / `+0.103`** | **Vorinostat, Rand & MG 全勝** |
| `GSE200309__propionate_10mM` | Propionate | `0.560` / `+0.177` | **`0.727` / `+0.476`** | `+0.087` | `0.633` / `+0.207` | **`0.707` / `+0.477`** | `0.533` / `-0.019` | **Vorinostat 圧勝** |
| `GSE200309__propionate_1mM` | Propionate | `0.453` / `-0.005` | **`0.540` / `+0.069`** | **`+0.247`** | `0.413` / `-0.072` | **`0.533` / `+0.091`** | **`0.580` / `+0.039`** | **Vorinostat, Rand & MG 全勝** |
| `GSE298547__HCT116_6h_propionate` | Propionate | `0.280` / `-0.358` | **`0.647` / `+0.405`** | **`-0.239`** | `0.333` / `-0.361` | **`0.727` / `+0.497`** | **`0.540` / `+0.001`** | **Vorinostat, Rand & MG 全勝** |
| `GSE200309__acetate_10mM` | Acetate | `0.507` / `+0.095` | **`0.547` / `+0.150`** | **`+0.299`** | `0.500` / `+0.082` | **`0.553` / `+0.172`** | `0.433` / `-0.050` | **RandSMILES & Vor 勝** |
| `GSE200309__acetate_1mM` | Acetate | `0.533` / `+0.103` | `0.453` / `-0.155` | **`+0.187`** | `0.500` / `+0.062` | `0.473` / `-0.205` | **`0.553` / `+0.079`** | **RandSMILES & MG 勝** |
| `GSE298547__HCT116_6h_acetate` | Acetate | `0.147` / `-0.653` | **`0.267` / `-0.352`** | **`-0.444`** | `0.127` / `-0.661` | **`0.340` / `-0.205`** | **`0.680` / `+0.163`** | **MG, Vor & Rand 全勝** |
| `GSE312490__enteroid_WT_urolithin_a` | Urolithin A | `0.490` / `-0.050` | **`0.600` / `+0.045`** | **`+0.144`** | `0.480` / `-0.091` | **`0.560` / `+0.050`** | **`0.630` / `+0.292`** | **MG, Rand & Vor 全勝** |
| `GSE312490__enteroid_NEC_urolithin_a` | Urolithin A | `0.440` / `-0.169` | `0.420` / **`-0.096`** | **`+0.262`** | `0.390` / `-0.134` | **`0.460` / `-0.093`** | **`0.570` / `+0.126`** | **RandSMILES, MG & Vor 全勝** |
| `GSE228409__SW480_LPS_ila` | ILA | `0.467` / `-0.127` | `0.427` / **`-0.098`** | `-0.353` | `0.467` / `-0.095` | `0.387` / `-0.195` | **`0.540` / `-0.032`** | **MeanGlobal 勝** |

### 3-2. 集計スコアボードと化学構造推論不能の決定的証明

1. **酪酸 7 条件・プロピオン酸 3 条件で「10 戦 10 敗（勝率 0%）」:**
   - 酪酸全 7 コントラスト平均：本人 `Butyrate SMILES`（Mode B `SA@50 = 0.524`, `W-r = +0.059`；Mode A `0.521`, `+0.066`）に対し、**`Vorinostat SMILES` は `SA@50 = 0.754`, `W-r = +0.501`（Mode A `0.752`, `+0.492`）と 7 戦 7 勝で圧倒** している。
   - 一見好成績に見えた **`HCT116_HPLM_24h_butyrate`（`W-r = +0.248 vs +0.507`）および `GSE200309__butyrate_10mM`（`W-r = +0.210 vs +0.678`、`SA@50 = 0.627 vs 0.887`）においてすら、酪酸 SMILES は Vorinostat 固定プロンプトにダブルスコア〜トリプルスコアの大差で完敗** している（さらに `Caco2_16h_butyrate` では `SA@50 = 0.547 vs 0.920`、`W-r = +0.151 vs +0.667`）。
   - Tier 3 全 16 コントラスト全体でも、`W-Spearman` で `Vorinostat` が **Mode A で 15/16 勝（`p_two_sided = 0.0018`）、Mode B Tahoe で 14/16 勝（`p_two_sided = 0.0032`）** を収めている（[baseline_comparisons.csv](file://data/gate1_processed/eval_tables/baseline_comparisons.csv#L32)）。
   - さらに Tier 3 全 16 コントラストのうち、**本人 SMILES がすべてのベースライン（`Vorinostat`, `Random SMILES`, `Mean Global`）を上回れたコントラストは 16 件中 0 件（0.0%）** である。
2. **これが意味する決定的な科学的結論:**
   - `Vorinostat`（LINCS L1000 既学習のヒドロキサム酸系 pan-HDAC 阻害薬）を入力した際の予測が、ヒト iPSC 腸上皮（`GSE200309`）や Caco-2（`GSE298547`）の **「酪酸添加実験の実測 DEG」に対して `SignAcc@50 = 0.887–0.927`, `W-r = +0.664–0.708` という驚異的精度で一致した** という事実は、① 実測ベンチマークデータ自体の品質が極めて高く、腸上皮における酪酸の主たる転写作用が確かにクラス I HDAC 阻害であること、かつ ② **`CellGemma` の重み内部には「ヒト腸上皮の HDAC 阻害転写プログラム」が正確に表現されていること** の両方を証明している。
   - にもかかわらず、`Drug name: Butyric acid` / `Drug SMILES: CCCC(=O)O`（および `Propionic acid` `CCC(=O)O`）を入力した瞬間にその HDAC 阻害プログラムを全く呼び出せなくなる。これは、サブワード文字列トークナイザのみを持つ `Gemma4ForCausalLM` が **訓練コーパス（L1000 / Tahoe / SciPlex）で記憶した化合物名・SMILES トークン列のルックアップ（丸暗記）に依存しており、未見の脂肪族カルボン酸 SMILES から薬理作用（ミリモル濃度での HDAC1/2/3 阻害）をゼロショット構造推論する能力を持たない決定的証拠** である。

---

## 論点 4：In-Distribution（7 種）vs Strict Zero-Shot（13 種）の深刻な断絶と Route B 崩壊度評価

### 4-1. 当初の Route B（IBD × 腸内細菌由来代謝産物 20 種アトラス）は成立不能

1. **パネルの主軸 65%（13/20 種）の壊滅:**
   - [METABOLITE_OVERLAP_AUDIT.md](file://./docs/METABOLITE_OVERLAP_AUDIT.md#L16-L45) の通り、20 代謝産物のうち **SCFA 全 4 種（酪酸・プロピオン酸・酢酸・吉草酸）**、**インドール／トリプトファン代謝産物 5 種中 4 種（IAA, I3A, ILA, キヌレン酸）**、**ウロリチン A**、**3-oxoLCA**、**コハク酸**、**プトレシン**、**GABA** の計 13 種はすべて Tier 3 Strict Zero-Shot である。
   - [LITERATURE_AUDIT.md](file://./docs/LITERATURE_AUDIT.md#L130-L137) が定義した Route B の 3 大差別化軸（① 20 種ポストバイオティクス横断アトラス、② 炎症下での酪酸パラドックスの上皮 vs マクロファージ分岐、③ 線維狭窄型 CD における SCFA/AhR/胆汁酸の抗線維化比較）は、SCFA・インドール・ウロリチン A の Zero-Shot 予測が `Random SMILES` 同等（`W-r = -0.040`）かつ炎症センチネル 18 遺伝子出力ゼロである以上、**土台から完全に崩壊している**。

### 4-2. 「残り 7 種の In-Distribution 代謝産物なら IBD アトラスを作れる」という逃げ道も成立しない（重要警告）

敵対的査読者として、仮に実装側が「Tier 3 の 13 種を捨て、In-Distribution の 7 種（`IPA`, `LCA`, `isoalloLCA`, `DCA`, `UDCA`, `L-lactate`, `spermidine`）＋ `Vorinostat` 代替で Phase 2–5 の IBD アトラスを強行しよう」と考えた場合、**それも科学的に破綻している** ことを一次データから先回りして証明しておく：

1. **7 種中 2 種（`isoallolca`, `udca`）は厳密な Tier 1 ではなく「立体異性体リーク罠（Tier 2）」である:**
   - [METABOLITE_OVERLAP_AUDIT.md](file://./docs/METABOLITE_OVERLAP_AUDIT.md#L37-L39) を精査すると、`isoallolca` は L1000 の `lithocholic-acid` と、`udca` は `chenodeoxycholic-acid (CDCA)` 等と **14 文字 InChIKey 骨格接続ブロック（2D トポロジー）で一致しただけ** の立体異性体（エピマー）である。胆汁酸において CDCA（強力な FXR アゴニスト）と UDCA（7β-エピマー；FXR 中立／アンタゴニスト）、LCA と isoalloLCA（NR4A1 依存的 Treg 誘導特異性）は受容体極性が正反対であり、Mane (2026) が報告した `CellGemma` のアゴニスト・アンタゴニスト極性盲（NR3C1 polarity blindness）の直撃を受ける。
2. **Gate 1 で唯一テストされた In-Distribution 胆汁酸実験（`GSE198478__T84_bile_acid_mix`: `LCA + DCA + UDCA`）自体が `Random SMILES` に負けている:**
   - Gate 1 の `tier1_exact_in_dist (n=1)` は合成抗がん剤 `Entinostat` 1 件のみであり、**腸内代謝産物 7 種の単剤検証は `n = 0`（未検証）** である。
   - 唯一の関連条件である T84 大腸上皮細胞への二次胆汁酸混合添加 `GSE198478__T84_bile_acid_mix`（[per_contrast_metrics.csv](file://data/gate1_processed/eval_tables/per_contrast_metrics.csv#L10-L13)）の実測成績は：
     - Mode A: `W-Spearman = +0.153`（`p = 0.107`、**統計的非有意**）、**`Pathway NES Spearman = -0.356`（経路レベルで逆相関）**、かつ **`Random SMILES` の `W-Spearman = +0.236` に敗北**！
     - Mode B Tahoe: `W-Spearman = +0.148`（`p = 0.104`、非有意）、**`Pathway NES Spearman = -0.258`**、かつ **`Random SMILES`（`+0.154`）と `Mean Global`（`+0.181`）の両方に敗北**！
     - `Systema` 化合物間特異性（[systema_specificity.csv](file://data/gate1_processed/eval_tables/systema_specificity.csv#L2-L3)）も `Perm p = 0.418–0.832` で完全に無識別である。
   - L1000（978 ランドマーク遺伝子ビーズアッセイ・がん細胞株）に収録されているだけの代謝産物が、初代ヒト IBD 粘膜の吸収上皮・マクロファージ・`CTHRC1+` 線維化筋線維芽細胞へ転移できる保証は皆無であり、このまま Phase 3（約 51,000 推論、A100 6〜12 時間）へ進むことは **計算資源の浪費とハルシネーション論文の量産** に直結する。

---

## 論点 5：Section 5 チェックリスト（7 項目）の網羅監査

[RESEARCH_PLAN.md](file://./docs/RESEARCH_PLAN.md#L210-L218) Section 5 の全 7 項目に対する厳格判定は以下の通りである。

| # | 監査項目 | 判定 | 一次根拠（ファイル名・行番号・実測数値） |
|---|---|---|---|
| **1** | **偽反復・データリーク・Split-Control 監査** | **`WARN`** | **【良】** [gate1_pipeline.py](file://./src/preprocess/gate1_pipeline.py#L180-L228) および L1024 で全 58 split について $C_{\text{in}} \cap C_{\text{eval}} = \emptyset$ を厳守し、[eval_gate1.py](file://./src/evaluation/eval_gate1.py#L1048-L1052) で split 平均後にコントラスト単位（`n=21` / `n=16`）で置換検定を実施。<br>**【欠陥 1（重大）】** [gate1_pipeline.py](file://./src/preprocess/gate1_pipeline.py#L285) の `padj` 昇順ソートと [eval_gate1.py](file://./src/evaluation/eval_gate1.py#L277) の安定 `mergesort` により、`y_score=0` タイ領域（全遺伝子の 98.9%）に正解 `padj` 順序が漏洩し `de_auprc` が虚偽インフレ（全ゼロ予測で `0.933`）。<br>**【欠陥 2】** `GSE200309`（6 条件）や `GSE298547` 6h（3 条件）は共通対照群を共有しており 16 コントラストは完全独立ではない。また計画書 L134 は $n \ge 4$ での Split-Control を規定していたが、$n=3$ データにも 1 vs 2 分割を適用したため `GSE228409` 等で検出力低下（`n_sig_fdr05 = 0`）を招いた。 |
| **2** | **学習分布バイアス・3 階層リーク監査** | **`WARN`** | **【良】** [check_training_overlap.py](file://./src/audit/check_training_overlap.py#L214-L298) で 4 訓練セットを網羅照合し、[tier_stratified_metrics.csv](file://data/gate1_processed/eval_tables/tier_stratified_metrics.csv#L1-L17) で `tier1` / `tier2` / `tier3` / `combinatorial` を分離報告したことで、Tier 3 の崩壊を隠蔽せず正確に露呈させた。<br>**【欠陥】** [gate1_pipeline.py](file://./src/preprocess/gate1_pipeline.py#L579-L583) の `_tier_from_overlap_status` が `"zero_shot"` 以外を一律 `tier1_exact_in_dist` に変換するため、[METABOLITE_OVERLAP_AUDIT.md](file://./docs/METABOLITE_OVERLAP_AUDIT.md#L37-L39) で骨格接続のみ一致した立体異性体（`isoallolca`, `udca`）が `metabolites.yaml` 上で Tier 2 と区別されていない（Gate 1 では `T84_bile_acid_mix` に手動で `tier1_tier2_combinatorial` が付与されたため実害は回避）。 |
| **3** | **化学構造・文脈・高分散遺伝子の偽陽性監査** | **`FAIL`** | **【致命的不合格】** [baseline_comparisons.csv](file://data/gate1_processed/eval_tables/baseline_comparisons.csv#L26-L49) にて Tier 3（`n=16`）は `random_smiles_control`（`p = 0.447 / 0.201`）、`mean_global_baseline`（`p = 0.612–0.924`）、`baseline_var_rank`（`p = 0.895–0.925`）のいずれにも有意勝利できず、固定 `vorinostat`（`p_two_sided = 0.0018–0.0032`）に逆方向で圧敗。[systema_specificity.csv](file://data/gate1_processed/eval_tables/systema_specificity.csv#L1-L33) でも 4 対照系中 3 系（`GSE198478`, `GSE298547` 6h, `GSE298547` 24h）で特異性非有意（`p = 0.329–0.832`；唯一の `GSE200309` `p = 0.012–0.023` も 1 mM vs 10 mM 濃度差が交絡し Mode A `SA@50` では `p = 0.091`）。[gate1_eval_summary.json](file://data/gate1_processed/eval_tables/gate1_eval_summary.json#L78-L204) で炎症センチネル 18 遺伝子がすべて `0.0`。 |
| **4** | **デコーダ非転移性・Active-Token ゲーティング監査** | **`WARN`** | **【良】** 主評価指標（`SignAcc@K`, `Weighted Spearman`）は Stage-2 デコーダを一切使わず Stage-1 出力トークンのみに厳格ゲートされており、[active_token_gating.csv](file://data/gate1_processed/eval_tables/active_token_gating.csv#L1-L175) で `mean_delta_global` インフレ差（L1000 平均 `+0.044`、6h 酢酸で最大 `+0.592`）を定量監査している。<br>**【欠陥】** [eval_gate1.py](file://./src/evaluation/eval_gate1.py#L310) の `compute_de_recovery_metrics` と L351 の `compute_pathway_nes_concordance` は未出力約 14,900 遺伝子を `0.0` 埋めして全ゲノム計算しており、`max_new_tokens=512` 打ち切りと干渉して `DE AUROC` の感度喪失と `DE AUPRC` のタイ順序リークを引き起こした。 |
| **5** | **反復サンプリング安定性監査** | **`WARN`** | **【プロトコル遵守は PASS】** 全 `2,060` プロンプトを `R=5` 独立シード（`42–46`, `temperature=0.7`）で実行し、パース失敗 `0` 件、`recall >= 60%`（5 回中 3 回以上）のコンセンサス遺伝子のみで評価（[eval_gate1.py](file://./src/evaluation/eval_gate1.py#L391-L492)）。<br>**【重大な実質的警告】** Tier 3 Zero-Shot の反復再現性（`Jaccard = 0.353–0.359`, `Kendall's W = 0.632–0.640`）が Tier 1 陽性対照 `Entinostat`（`Jaccard = 0.255–0.315`, `W = 0.546–0.613`）より **むしろ高い**（例：`6h_acetate` は `W = 0.639` の高再現性で `W-r = -0.653` の大外れ）。すなわち **R=5 コンセンサスは確率的揺らぎは除去できても「確信度の高い決定論的ハルシネーション（Confident Hallucination）」は一切除去できない**。また `GSE135428` では `Jaccard = 0.092–0.226`、最小生成長 `47` トークンまで不安定化している。 |
| **6** | **スコープ逸脱・過剰主張監査** | **`WARN`** | **【良】** 生菌プロバイオティクス効果や臨床治療効果の過剰主張はなく、[GATE1_METRICS_SUMMARY.md](file://./docs/GATE1_METRICS_SUMMARY.md#L3) も客観数値のみに徹している。<br>**【逸脱・未履行】** ① [SMOKE_TEST_REPORT.md](file://./docs/SMOKE_TEST_REPORT.md#L22) が `max_new_tokens=512` で `DE AUROC/AUPRC` まで無欠損カバーできると事実誤認を記載；② [RESEARCH_PLAN.md](file://./docs/RESEARCH_PLAN.md#L133) で必須指定された **`GSE123553`（ヒト初代大腸オルガノイド未分化/分化 × 酪酸経時 `limma` RMA）が未解析のまま除外**（[manifest_summary.json](file://data/gate1_processed/manifest_summary.json#L44-L49)）；③ `GSE135428` は腸上皮ではなく肝 MPS（Hepatocytes + Kupffer）であるにもかかわらず `all_contrasts` 主集計に合算されている。 |
| **7** | **数値・引用照合** | **`WARN`** | **【良】** [GATE1_METRICS_SUMMARY.md](file://./docs/GATE1_METRICS_SUMMARY.md#L1-L191) の全表数値は `eval_tables/*.csv` および `gate1_eval_summary.json` と丸め桁（小数第 3〜4 位）まで完全一致しており、[LITERATURE_AUDIT.md](file://./docs/LITERATURE_AUDIT.md#L5) の引用も API 実在確認済み。<br>**【不整合】** ① **プロンプト濃度の 5 倍誤記：** [gate1_pipeline.py](file://./src/preprocess/gate1_pipeline.py#L736) が `Entinostat` 濃度を `"5 uM"` とハードコードしているが、一次メタデータ [GSE298547_sample_metadata.tsv](file://data/gate1_benchmarks/GSE298547/GSE298547_sample_metadata.tsv#L66-L68)（`GSM9016942–944`）の実測処理濃度は **`1 uM Entinostat for 24 hours`** である；② L8 の `parse_success_rate` `1.0000` は実測 `0.9999924` の丸め；③ [ROUTE_DECISION_LOG.md](file://./docs/ROUTE_DECISION_LOG.md#L33) に除外済み `E-MTAB-*` が残存。 |

---

## 論点 6：最終勧告（4 選択肢の厳密比較と単一決定）

### 6-1. 棄却された 3 選択肢の棄却理由

1. **`HOLD-FIX`（バグ修正＋再評価）を棄却する理由:**
   - 論点 1 で摘発した `DE AUROC` 希釈・`DE AUPRC` タイ順序リーク・`Entinostat` 濃度表記（`5 uM` vs `1 uM`）はいずれも修正必須の技術的欠陥であるが、主判定指標である Stage-1 Active-Token 上の `SignAcc@50`（Tier 3 `0.470`）および `Weighted Spearman`（Tier 3 `-0.040`）にはバグや符号反転は一切存在しない。したがって **バグ修正・再集計を行っても Gate 1 の不合格（NO-GO）は 100% 覆らない** ため、判定保留（`HOLD-FIX`）は選択要件を満たさない。
2. **`PIVOT-A`（LoRA ドメイン適応：`Gut-adapted CellGemma`）を棄却する理由:**
   - **圧倒的なデータ量・化合物多様性の不足とリーク／過学習の不可避性:** 全公開アーカイブを監査して得られた申請不要のヒト腸管上皮×単一微生物代謝産物 RNA-seq は、わずか **5 コホート・5 単一化合物（`butyrate`, `propionate`, `acetate`, `urolithin_a`, `ila`）＋ 1 胆汁酸混合物** に過ぎない（加えて初代マクロファージ・T 細胞・`CTHRC1+` 線維化筋線維芽細胞での公開代謝産物摂動データは **0 件**）。
   - Lin et al. (2026) 基準に従い「未知化合物・未知コホート（Leave-One-Compound/Cohort-Out）」で評価すれば、わずか 3〜4 種の小分子から 8B パラメータ言語モデルに新規化学空間（`valerate`, `IAA`, `I3A`, `3-oxoLCA`, `succinate`, `GABA` 等）の薬理作用を汎化学習させることは原理的に不可能である。逆に同一化合物（例：酪酸）を訓練とテストの両方に含めれば、単なる「`"CCCC(=O)O"` 文字列 → 上皮 HDACi シグネチャ」のエイリアス丸暗記（Tier 1 化）に過ぎず、線維芽細胞や免疫細胞への文脈転移は保証されないまま高い A100 CU と実装時間を浪費する。
3. **`SWITCH`（即時全面損切り・別計画 M-1 への即時移行）を次点とし採用しない理由:**
   - 本プロジェクトの当初目標（IBD 患者アトラスでの新規治療標的探索）のみに固執するならば `SWITCH` が妥当である。しかし、Phase 0–1 で既に完了した **「7 公開データセットの厳格な Split-Control 整備＋2,060 件の A100 推論実測＋136 文献 API 監査＋`Vorinostat` 10 戦 10 勝による『潜在生物学の保持 vs 未見 SMILES ファーマコフォア盲・確信的ハルシネーション』の実証」** は、2025–2026 年の摂動基盤モデル批判潮流（*Ahlmann-Eltze et al. 2025 Nature Methods*, *Viñas et al. 2025 Nature Biotech*, *Nicol et al. 2026*, *Lin et al. 2026*）において **極めて高い査読通過性と引用価値を持つ独立した診断ベンチマーク論文（Diagnostic Benchmark）の核をすでに 80% 以上完成させている**。これを未発表のまま破棄してゼロから別計画 `M-1` を立ち上げるのは投資対効果（時間・CU）の観点から最適ではない。

---

### 6-2. 単一最終決定：**`PIVOT-B`（厳密診断ベンチマーク論文［Diagnostic Benchmark］への完全ピボット）**

> **【単一決定】`PIVOT-B`（ただし `PIVOT-B` 内の「In-Distribution 代謝産物による縮小 IBD アトラス強行案」は論点 4-2 の実測根拠により明確に禁止し、「単一細胞化学摂動基盤モデル `CellGemma` の記憶依存性とゼロショット微生物代謝産物予測の限界を暴く厳密診断ベンチマーク研究」へ一本化する）**

#### なぜこの単一決定が科学的誠実性と ROI（時間・CU）の両面で最高か
1. **科学的誠実性 100%:** ネガティブ結果やモデルの限界を隠蔽・曲解せず、「`CellGemma` は内部重みに腸上皮 HDAC 阻害プログラムを正確に保持している（`Vorinostat` → 酪酸実測 DEG で `SA@50 = 0.887–0.927`）にもかかわらず、テキスト SMILES トークン化に起因するファーマコフォア盲により Zero-Shot 腸内代謝産物予測が崩壊し（`Tier 3 SA@50 = 0.470`）、さらに `R=5` 反復サンプリングでも除去不能な確信的ハルシネーション（`Kendall's W = 0.640` で `W-r = -0.661`）を生じる」という **明確・反証可能・再現可能な機構的知見** をそのまま主結論に据える。
2. **圧倒的な投資対効果（追加 GPU < 1.5 時間 / < 15 CU、期間 2〜3 週間で論文完走）:**
   - 当初計画の Phase 2–5（大容量 IBD scRNA-seq ダウンロード、前処理、約 51,000 プロンプト推論、A100 15〜25 時間）を **すべて中止（CU 消費を 90% 以上削減）** する。
   - 既存の `2,060` 推論資産をそのまま主結果として活用し、最小限のバグ修正と局所的な機構切り分け実験（下記必須条件）のみで査読投稿可能なベンチマーク論文として早期凍結できる（その完了後に別計画 `M-1` へ移行することも容易である）。

#### `PIVOT-B` 実行のための厳格な必須条件（Mandatory Execution Conditions）
1. **【即時中止命令】** `SCP1884` / `SCP259` / `SCP2959` 等の患者 IBD scRNA-seq コホートに対する Phase 2–5 In Silico 摂動アトラス計画（51,000 推論）は **即時中止（Cancel）** する。
2. **【評価コード修正＋単体テスト追加（0 CU）】** `src/evaluation/eval_gate1.py` の ① `_binary_auroc_auprc` における `mergesort` タイ順序リークバグ（タイ区間での期待適合率計算への修正）、② `DE AUROC` の Active-Token 内評価と全ゲノム Recall@K / Enrichment 比の分離、③ `gate1_pipeline.py` の Tier 2 立体異性体分類（`isoallolca`, `udca`）および `Entinostat` 濃度メタデータ（`1 uM`）を修正し、`N=15,000` スケールのゼロ埋め回帰テストを `tests/test_gate1_eval.py` に追加する。
3. **【未履行だった `GSE123553` 初代大腸オルガノイド経時解析の完遂（ローカル CPU のみ・0 CU）】** 外付け SSD に取得済みの `GSE123553`（ヒト初代大腸オルガノイド未分化 `EpOCs` vs 分化 `d-EpOCs` × 酪酸 `0.5 mM / 5 mM` × `1h / 3h / 6h / 24h`, `n=95` CEL）を処理し、論点 1-1 で見出された「急性期（1h–6h）vs 後期（24h）応答乖離」を非がん初代ヒトオルガノイドで実証補強する。
4. **【最小限の機構解明アブレーション推論（上限 500 プロンプト以内・A100 < 1.0 時間 / < 10 CU 厳守）】** なぜ `CellGemma` が酪酸で失敗し `Vorinostat` で当たるのかを決定づける以下 3 点の診断実験のみを追加実行する：
   - **Name-vs-SMILES スワップ実験:** `Drug name: Vorinostat` + `Drug SMILES: CCCC(=O)O` と `Drug name: Butyric acid` + `Drug SMILES: O=C(CCCCCCC(=O)Nc1ccccc1)NO` を比較し、モデルが化学構造（SMILES）ではなく英語薬剤名トークンに依存している比率を定量化する。
   - **ファーマコフォア・ラダー比較:** L1000 既学習の短鎖脂肪酸／芳香族脂肪酸系 HDAC 阻害薬（`Valproic acid`, `Sodium phenylbutyrate`, `Trichostatin A`）と未学習 SCFA（`Butyrate`, `Propionate`, `Valerate`）を比較し、記憶境界を特定する。
   - **`max_new_tokens` 打ち切り感度確認:** 代表 2 コントラスト（`Entinostat` および `butyrate_10mM`）のみで `max_new_tokens=2048`（1,024 遺伝子）を計測し、`512` トークン打ち切りが結論に影響しないことを実証する。
5. **【撤退トリガー（Kill-Switch）】** もし研究代表者（ユーザー）が「方法論・診断ベンチマーク論文」ではなく「IBD 患者コホートからの臨床・病態発見論文」のみを目的とする場合は、上記追加推論すら行わず本レポートをもって本プロジェクトを即時終了し、計画書記載の **`SWITCH`（別計画 M-1：iHMP IBD 縦断マイクロバイオーム動態解析）** へ直ちに移行すること。
