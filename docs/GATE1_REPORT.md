# Gate 1 Official Evaluation & Decision Report

- **Date:** 2026-12-05
- **Decision Gate:** Phase 1 End — Gate 1 External Human Gut Perturbation Benchmark
- **Audit Authority:** Independent Clean-Session Critic (**Gemini 4 Carbon High**)
- **Gate 1 Verdict (Original Route B Atlas):** **`FAIL` (`NO-GO` — Phase 2–5 IBD 20-Metabolite In Silico Atlas Terminated)**
- **Authorized Next Action:** **`PIVOT-B`（厳密診断ベンチマーク研究［Diagnostic Benchmark］へのスコープ転換；追加 GPU 予算上限 `< 1.0 A100h`）**
- **Companion Forensic Record:** [CRITIC_AUDIT_LOG.md](file://./docs/CRITIC_AUDIT_LOG.md)

---

## 1. エグゼクティブ・サマリー（Gate 1 正式判定）

[RESEARCH_PLAN.md](file://./docs/RESEARCH_PLAN.md#L130-L154) に事前登録された Phase 1（Gate 1）プロトコルに基づき、公開ヒト腸管モデル 6 RNA-seq データセット・21 実験コントラスト（58 Split-Control 分割、`2,060` 推論プロンプト、`R=5` 独立シード反復、パース成功率 `99.999%`）に対する `google/cellgemma-e4b` のゼロショット摂動予測精度を厳格監査した。

**結論として、当初計画の Route B（ヒト IBD 3 病態 × 腸内細菌由来代謝産物 20 種の In Silico 摂動アトラス）は事前登録基準を全面的に満たさず、明確な「不合格（`FAIL` / `NO-GO`）」と判定する。**

1. **Zero-Shot 微生物代謝産物（Tier 3, `n=16`）の完全崩壊:** 本研究の中核である短鎖脂肪酸（酪酸・プロピオン酸・酢酸）、インドール乳酸（ILA）、ウロリチン A を含む `tier3_strict_zero_shot` において、方向一致率 `SignAcc@50` は全 4 校正モードで **`0.468–0.472`（ランダム期待値 `0.500` 未満）**、重み付き順位相関 `W-Spearman` は **`-0.024〜-0.040`** に沈んだ（[tier_stratified_metrics.csv](file://data/gate1_processed/eval_tables/tier_stratified_metrics.csv#L4-L16)）。
2. **対照ベースラインへの敗北:** Tier 3 予測は構造シャッフル対照 `random_smiles_control`（`p = 0.4470 / 0.2013`）およびパラメータゼロの静的平均シフト `mean_global_baseline`（Tahoe `SignAcc@50 = 0.536` vs Target `0.470`, `p = 0.9165`）を一切上回れなかった（[baseline_comparisons.csv](file://data/gate1_processed/eval_tables/baseline_comparisons.csv#L26-L49)）。
3. **決定的な「Vorinostat 10 戦 10 勝」パラドックスの発見:** 酪酸 7 条件・プロピオン酸 3 条件の **全 10 コントラスト（100%）** において、当該 SCFA 本人の SMILES を入力するよりも、既学習の合成 HDAC 阻害薬 **`Vorinostat` の固定プロンプトを入力した方が、SCFA 添加実験の実測 DEG に圧倒的に高く一致した**（酪酸 7 条件平均 Mode B：`Butyrate SMILES` `SA@50 = 0.524, W-r = +0.059` vs `Vorinostat SMILES` **`SA@50 = 0.754, W-r = +0.501`**；特に `GSE200309__butyrate_10mM` で `0.627 vs 0.887`、`GSE298547__Caco2_16h_butyrate` で `0.547 vs 0.920`）。
4. **炎症文脈応答の欠落:** ヒト初代腸エンテロイド炎症モデル `GSE312490`（WT vs NEC × ウロリチン A）では非炎症・炎症ともに負相関（`W-r = -0.050〜-0.265`）となり、`SLC16A1`, `FFAR2`, `AHR`, `CYP1A1`, `TNF`, `NFKBIA` 等の重要センチネル 18 遺伝子すべてが R=5 コンセンサス出力から完全に欠落（スコア `0.0`）した（[gate1_eval_summary.json](file://data/gate1_processed/eval_tables/gate1_eval_summary.json#L78-L204)）。

以上の結果から、未検証の Zero-Shot 代謝産物（および T84 細胞で `Random SMILES` に敗北した L1000 由来二次胆汁酸；`W-r = +0.153 < +0.236`）を用いて Phase 2–5 の大規模患者 IBD アトラス（約 51,000 推論）を構築することは科学的に正当化できない。よって **Phase 2–5 アトラス計画を即時中止し、本研究で実証された「単一細胞基盤モデルの訓練分布記憶依存性 vs 未見化学構造（ポストバイオティクス）に対するファーマコフォア盲と確信的ハルシネーション」を主題とする厳密診断ベンチマーク研究（`PIVOT-B`）へ移行する。**

---

## 2. 事前登録 Gate 1 基準と実測結果の総括

### 2-1. 3 階層リーク層別パフォーマンス（[tier_stratified_metrics.csv](file://data/gate1_processed/eval_tables/tier_stratified_metrics.csv#L1-L17)）

| Calibration Mode | Leakage Tier | Contrasts (`n`) | `SignAcc@20` | `SignAcc@50` | `W-Spearman` | `Pathway NES r` | `R=5 Jaccard` | `Kendall's W` |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `mode_a_zero_shift` | `tier1_exact_in_dist` (`Entinostat`) | 1 | `0.817` | **`0.807`** | **`+0.517`** | `+0.290` | `0.255` | `0.546` |
| `mode_a_zero_shift` | `tier3_strict_zero_shot` (SCFAs, UroA, ILA) | 16 | `0.498` | **`0.470`** | **`-0.033`** | `+0.013` | `0.359` | `0.640` |
| `mode_a_zero_shift` | `combinatorial` (Mixes) | 4 | `0.573` | `0.544` | `+0.065` | `+0.091` | `0.281` | `0.550` |
| `mode_b_tahoe` | `tier1_exact_in_dist` (`Entinostat`) | 1 | `0.767` | **`0.820`** | **`+0.570`** | `+0.386` | `0.315` | `0.613` |
| `mode_b_tahoe` | `tier3_strict_zero_shot` (SCFAs, UroA, ILA) | 16 | `0.501` | **`0.470`** | **`-0.040`** | `+0.031` | `0.353` | `0.632` |
| `mode_b_tahoe` | `combinatorial` (Mixes) | 4 | `0.544` | `0.563` | `+0.070` | `-0.019` | `0.251` | `0.525` |

### 2-2. 主要診断知見（コード・生データ監査による確定事実）

1. **6h 急性 SCFA 応答の強負相関（`W-r = -0.661`）はバグではなくモデルの「汎用ストレスプライア」の暴走である:**
   - [gate1_pipeline.py](file://./src/preprocess/gate1_pipeline.py#L676-L698) および `GSE298547` `fig3` 生カウント行列の検算により、`treated vs vehicle` の向きと列対応は 100% 正常であり（`CDKN1A`, `H1-0`, `DHRS2` が生カウントで単調増加し、`Vorinostat` 対照は同 6h 酪酸・プロピオン酸に対して `W-r = +0.480, +0.497` を達成）、符号反転バグではないことが確定した。
   - `CellGemma` は未知 SMILES 入力時に `Source:` 上位のリボソーム・解糖系遺伝子群を一律 `-GENE` と予測するため、翻訳・代謝が一過性上昇する 6h 急性酢酸応答と真逆に衝突し、24h 増殖停止条件でのみ見かけの正相関（`W-r ≈ +0.25`、ただし `H1-0` は逆予測かつ経路相関は負）を生じていた。
2. **反復サンプリング（`R=5`）では除去できない「確信的ハルシネーション（Confident Hallucination）」:**
   - Tier 3 Zero-Shot 予測のシード間一致度（`Kendall's W = 0.632–0.640`）は、真に予測できている Tier 1 `Entinostat`（`W = 0.546–0.613`）よりも高い。複数シード合意は確率的ノイズを除去するだけであり、モデルの決定論的プライアによる誤予測を「高再現率コンセンサス」として固定化する危険がある。
3. **評価パイプライン上の指標欠陥（結論への影響なし・次段階で要修正）:**
   - [eval_gate1.py](file://./src/evaluation/eval_gate1.py#L285-L317) において、`max_new_tokens=512`（約 160〜210 コンセンサス遺伝子）以外の約 14,900 遺伝子を `0.0` 埋めしたため、数千個の陽性 DEG を持つ実験では神託モデルでも `DE AUROC` の理論上限が `~0.514` に圧縮されていた（`Entinostat` `DE AUROC = 0.503` の原因）。
   - さらに `_binary_auroc_auprc`（L277）が `padj` 昇順ソート済み `deg_df` に対して安定ソート `mergesort` を適用したため、ゼロ埋めタイ領域で正解ラベル順序が漏洩し `de_auprc` が虚偽に高騰していた（無情報ゼロベクトルで `0.933`）。主判定指標（`SignAcc@50`, `W-Spearman`）はこの影響を一切受けない。

---

## 3. 次フェーズへの移行方針：4 選択肢の評価と `PIVOT-B` 実行計画

| 選択肢 | 判定 | 理由要約 |
|---|---|---|
| `HOLD-FIX` | **不採用** | 主指標（`SignAcc@50`, `W-Spearman`）にバグや符号反転はなく、指標修正後も Gate 1 `NO-GO` は不変であるため。 |
| `PIVOT-A`（LoRA 適応） | **不採用** | 公開ヒト腸管×代謝産物 RNA-seq は 5 コホート・5 単一化合物しかなく、未知化合物・未知細胞種（線維芽細胞・免疫細胞）への汎化学習はデータ量的に不可能かつ過学習・リークが不可避であるため。 |
| **`PIVOT-B`（厳密診断ベンチマーク）** | **【採用】** | 既存の 2,060 推論と 7 データセット Split-Control 基盤を 100% 活かし、最小追加コスト（`< 1.0 A100h`）で「化学摂動基盤モデルの記憶 vs ゼロショット構造盲」を実証する高価値ベンチマーク論文を完走できるため（※ただし未検証 In-Distribution 代謝産物での IBD アトラス強行は禁止）。 |
| `SWITCH`（別計画 M-1 へ撤退） | 条件付き代替 | もし「方法論・ベンチマーク論文」ではなく「IBD 患者コホート病態発見論文」のみを求める場合は、追加推論を行わず直ちに `M-1`（iHMP IBD 縦断マイクロバイオーム動態）へ切り替える。 |

### `PIVOT-B` 移行後の改訂ロードマップ（全 3 週間・追加 GPU `< 1.0h`）

1. **Step B-1：評価指標・メタデータ修正と回帰テスト整備（稼働 3–4h / GPU `0h`）**
   - `eval_gate1.py` のタイ考慮型 `AUPRC` 修正、Active-Token 限定指標と全ゲノム Enrichment@K の分離、`gate1_pipeline.py` の `Entinostat` 濃度表記（`1 uM`）および Tier 2 立体異性体（`isoallolca`, `udca`）分類の修正。
   - `tests/test_gate1_eval.py` に `N = 15,000` 規模スパース予測の単体テストを追加。
2. **Step B-2：`GSE123553` ヒト初代大腸オルガノイド経時データのローカル解析（稼働 4–5h / GPU `0h`）**
   - 外付け SSD 格納済みの `GSE123553`（未分化 `EpOCs` vs 分化 `d-EpOCs` × 酪酸 `0.5/5 mM` × `1h/3h/6h/24h`）から実測 DEG を算出し、非がん初代ヒト腸上皮における急性期 vs 後期応答と `SLC16A1`/`FFAR2`/`HDAC` モジュールの挙動を確定する。
3. **Step B-3：標的絞り込み機構解明アブレーション（稼働 4–5h / Colab A100 `< 1.0h`、上限 `500` プロンプト）**
   - **Name-vs-SMILES スワップ検証:** `CellGemma` の `Vorinostat` 高精度が SMILES 構造認識か英語薬剤名トークン記憶かを直接切り分ける。
   - **HDACi ファーマコフォア境界検証:** L1000 既学習の短鎖／芳香族脂肪酸 HDACi（`Valproic acid`, `Phenylbutyrate`, `Trichostatin A`）と未学習 SCFA（`Butyrate`, `Propionate`, `Valerate`）の応答差を定量化する。
   - **`max_new_tokens=2048` 感度検証:** 代表 2 コントラストで長鎖デコードを行い、`512` トークン打ち切り非依存性を確認する。
4. **Step B-4：最終 Critic 監査・図表生成・Diagnostic Benchmark 論文パッケージ凍結（稼働 10–14h / GPU `0h`）**
   - 仮タイトル案：*Memorization Without Pharmacophore Generalization: A Split-Control Benchmark of Single-Cell Foundation Model Perturbation Prediction Across Human Gut Microbial Metabolites*
   - OSF / Zenodo / GitHub への完全再現コード・ベンチマークマニフェスト公開凍結。
