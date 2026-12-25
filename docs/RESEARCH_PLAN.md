

# Autonomously Executed Research Master Plan (Revised: PIVOT-B Official Specification)

> **正式ピボット記録（Pre-Registered Stage-Gate Amendment — 2026-12-05）:**
> 事前登録された Phase 1（Gate 1 外部実測ヒト腸管ベンチマーク；6 RNA-seq コホート・21 コントラスト・58 Split-Control 分割・2,060 A100 推論）に対する独立クリーンセッション Critic 監査（**Gemini 4 Carbon High**；[GATE1_REPORT.md](GATE1_REPORT.md), [CRITIC_AUDIT_LOG.md](CRITIC_AUDIT_LOG.md)）において、当初計画の Route B（IBD 患者 51,000 推論アトラス）は **`UNCONDITIONAL FAIL (NO-GO)`** と判定された。
> これを受け、**Phase 2–5 の IBD 患者アトラス計画は完全中止**とし、**PIVOT-B（CellGemma の微生物代謝産物ゼロショット限界と化学構造–機序乖離［Representation-to-Mechanism Decoupling］を解明する厳密診断ベンチマーク研究）**へ正式移行する。
> *※科学的誠実性と事前登録の透明性を担保するため、本計画書の Phase 0–1 および旧 Phase 2–5 の事前登録履歴は削除せず、正式な監査証跡としてそのまま保持する。*

**現行正式タイトル案（PIVOT-B 診断ベンチマーク研究）:**
*Representation-to-Mechanism Decoupling in Single-Cell Perturbation Foundation Models: A Leakage-Aware Diagnostic Benchmark of Gut Microbial Metabolites*

**（アーカイブ：旧 Route B 事前登録タイトル — Gate 1 NO-GO により中止）:**
~~*Cell-Context-Dependent In Silico Perturbation Atlas of Gut Microbial Metabolites Across Ulcerative Colitis, Inflammatory Crohn's Disease, and Fibrostenotic Crohn's Disease Using CellGemma*~~

**（アーカイブ：旧 Route A 候補タイトル — Day 1 監査で不採用）:**
~~*Cell-Context-Dependent In Silico Perturbation Atlas of Gut Microbial Metabolites Across Inflammatory Bowel Disease and Hirschsprung Disease Using CellGemma*~~

---

## 0-A. PIVOT-B 正式研究設計：論文の 4 本柱と改訂実行ロードマップ（2026-12-05 確定）

### 1. 論文の 4 本柱（Four Core Scientific Pillars）
1. **柱① — 3 階層リーク認識型ベンチマークでの Strict Zero-Shot 崩壊（Leakage-Aware Zero-Shot Collapse）**
   - 公開ヒト腸管モデル 7 データセット（RNA-seq 6 件・21 コントラスト・58 Split-Control 分割 ＋ ヒト初代大腸オルガノイド経時 `GSE123553` 補助解析）と 4 訓練コーパス（Tahoe-100M, EmeraldBay, LINCS L1000, SciPlex 3）の厳密照合により、Tier 1（Exact In-Dist：`Entinostat` `SignAcc@50 = 0.807–0.820`, `W-Spearman = +0.517〜+0.570`）、Tier 2（Stereoisomer Neighbor 罠：`isoalloLCA`, `UDCA`）、Tier 3（Strict Zero-Shot 微生物代謝産物 `n=16`：SCFA 全種・ILA・ウロリチン A）を分離評価。
   - Tier 3 予測は全校正モードでランダム期待値未満（`SignAcc@50 = 0.468–0.472`, `W-Spearman = -0.024〜-0.040`）に崩壊し、`Random SMILES` およびパラメータゼロ静的 `Mean Global` に 16/16 件で全面敗北することを実証する。
2. **柱② — 化学構造–機序乖離（Representation-to-Mechanism Decoupling：Vorinostat 10 戦 10 敗パラドックス）**
   - 酪酸 7 条件・プロピオン酸 3 条件の **全 10 コントラスト（10/10, 100%）** において、当該 SCFA 本人の SMILES を入力した場合（酪酸平均 Mode B `SA@50 = 0.524`, `W-r = +0.059`）よりも、既学習合成 HDAC 阻害薬 `Vorinostat` の固定プロンプトを入力した場合（同 **`SA@50 = 0.754`, `W-r = +0.501`**；`GSE200309__butyrate_10mM` で `0.887/+0.678`、`Caco2_16h_butyrate` で `0.920/+0.667`）が実測 SCFA DEG に圧倒的に一致する。
   - これは **`CellGemma` がヒト腸上皮の HDAC 阻害転写プログラム（機構知識）を内部重みに正確に保持しているにもかかわらず、未見の短鎖カルボン酸 SMILES からその機構を起動できない** という「表現–機序乖離（Representation-to-Mechanism Decoupling）」の直接証拠である。
3. **柱③ — 確信的ハルシネーション（Confident Hallucination）と 24h 汎用ストレスプライアによる 6h 応答逆転**
   - 完全に外れている Tier 3 Zero-Shot 予測の `R=5` 反復一致度（`Kendall's W = 0.632–0.640`, `Jaccard = 0.353–0.359`）が、正確に当たっている Tier 1 `Entinostat`（`W = 0.546–0.613`, `Jaccard = 0.255–0.315`）を上回ることを示し、反復サンプリング合意では決定論的誤予測を排除できない危険性を定量化する。
   - さらに、`CellGemma` が未知 SMILES 入力時に `Source:` 最上位のリボソーム・解糖系遺伝子群を一律 `-GENE` と出力する **「24h 汎用薬物ストレスプライア」** を適用するため、翻訳・代謝が一過性亢進する 6h 急性 SCFA 応答と真逆に衝突（`W-r = -0.661`）し、24h でも古典的ヒストン標的 `H1-0` を減少第 1 位（`-H1-0` vs 実測 `stat = +16.58`）と逆予測する機序を、`GSE123553` ヒト初代大腸オルガノイド（未分化 `EpOCs` vs 分化 `d-EpOCs`、`1h/3h/6h/24h`）の実測経時応答で裏付ける。
4. **柱④ — 因果切り分け診断（Causal Dissection Diagnostics：上限 500 プロンプト・`< 1.0 A100h`）**
   - **4a. Name vs SMILES 2×2 因果クロススワップ（Lexical vs Structural Probe）:** `google/cellgemma-e4b` の分離フィールド（`Drug name:` / `Drug SMILES:`）を直接スワップ（`Vorinostat名 + Butyrate SMILES`、`Butyrate名 + Vorinostat SMILES`、`Vorinostat名 + Random SMILES`、`Unknown名 + Vorinostat SMILES`、濃度統制 `5000 uM`、塩形 `Sodium butyrate`・非正規 SMILES）し、記憶起動が英語薬剤名トークン依存か SMILES 構造依存かを因果的に分離する。
   - **4b. 既学習（In-Distribution）短鎖カルボン酸／HDACi 構造境界マッピング:** `Tahoe-100M / EmeraldBay / L1000 / SciPlex 3` の実テーブル照合により既学習の短鎖カルボン酸・HDAC 阻害薬（`Valproic acid`, `4-Phenylbutyric acid / Sodium phenylbutyrate`, `Trichostatin A`, `Panobinostat` 等）と未学習 SCFA 鎖長勾配を同一上皮対照へ投入し、「化学汎化が途切れる境界」を特定する。
   - **4c. `Entinostat` 実測濃度整合チェック:** Gate 1 で `5 uM` と誤記された `Entinostat` について、一次メタデータ実測値 `1 uM` 一致条件（全 3 split × 2 モード）での再現性を検証する。

### 2. PIVOT-B 改訂実行ステップ（Phase 2–5 旧計画を置換；追加 GPU `< 1.0 A100h`）
- **Step B1（ローカル完遂・0 CU）：**
  1. `GEMINI.md`・`docs/RESEARCH_PLAN.md` の PIVOT-B 正式改訂（4 本柱明文化・事前登録履歴保持）。
  2. `src/evaluation/eval_gate1.py` の 2 欠陥修正（解析的タイ平均 AUPRC による `mergesort` リーク排除；希釈 `DE AUROC` の注記・置換と `Precision@K` / `Recall@K` / Fisher 濃縮オッズ比 / 候補語彙内 AUROC 追加）、`tests/test_gate1_eval.py` 回帰テスト整備、既存 `2,060` 件出力の再集計と `docs/GATE1_METRICS_SUMMARY.md`・`eval_tables/` 更新。
  3. 取得済み `GSE123553`（ヒト初代大腸オルガノイド × 酪酸経時）の GEO Series Matrix による `EpOCs` vs `d-EpOCs` モジュール解析・RNA-seq 方向整合監査（`docs/GSE123553_ORGANOID_AUDIT.md`）。
  4. 追加診断実験マニフェスト `pivot_b_diagnostic_manifest.jsonl.gz`（上限 `500` プロンプト厳守、`R=5` 込み）の設計・生成・ローカル `pytest` 完全検証。
- **Step B2（ユーザー承認後に実行・Colab A100 `< 1.0h` / `< 10 CU`）：**
  - `pivot_b_diagnostic_manifest.jsonl.gz`（`<= 500` プロンプト）の `colab run` 実行、因果スワップ・構造境界・濃度整合の定量解析。
- **Step B3（ローカル完遂・0 CU）：**
  - 独立クリーンセッション **Gemini 4 Carbon (High)** による最終 Critic 監査、出版品質 Figure 1–5 生成、論文原稿（Quarto / LaTeX）と再現パッケージ（GitHub / Zenodo）の凍結。

---

## 0. 研究戦略と意思決定ゲート（全体俯瞰 — 事前登録オリジナル記録）

本プロジェクトは **「最初の 3 週間（Phase 0–1）で成否を厳密判定し、通れば 12 週間で論文完走、通らなければ即座に軌道修正する」** ステージゲート型で進行する。

1. **Day 1（30 分ゲート：データルート確定）**
   - GSA-Human への申請はスキップする。
   - CNCB OMIX 等の完全オープンアーカイブに、申請不要で即時ダウンロード可能な高品質ヒト HSCR カウント行列があるかを **30 分限定** で監査する。
   - **入手可（十分な品質・メタデータあり）→ Route A:** IBD ＋ HSCR（ただし年齢・snRNA/scRNA 交絡を二重差分 ΔΔ で隔離し、IBD 主軸を毀損しない構成にする）。
   - **入手不可／不十分 → Route B（標準推奨）:** HSCR を外し、**完全オープンデータによる IBD 3 状態（健常・UC・炎症性 CD・線維狭窄型 CD）** に一点集中する。全データが追試可能で年齢・モダリティ交絡が消え、独立コホート再現性（Leave-one-cohort-out）を最大化できる。
   - *※Route B で「疾患横断フック」を追加したい場合のみ、Phase 2 時点でオープン規格・成人年齢層が揃う「ICI 大腸炎（免疫チェックポイント阻害薬腸炎）」または「大腸がん（CRC）線維化間質」の追加を検討する。*
2. **Week 3 末（Gate 1：最重要 Go / Pivot / Switch ゲート）**
   - 外部実測ヒト大腸オルガノイドデータ（炎症下での酪酸応答鈍化を含む）に対する `google/cellgemma-e4b` のゼロショット予測精度を定量評価する。
   - **GO:** ランダム SMILES・Mean Global ベースラインを有意に上回る → Phase 2 以降へ直進。
   - **PIVOT:** ゼロショット精度不足 → 公開腸管オルガノイド摂動データを用いた軽量 LoRA ドメイン適応（Gut-adapted CellGemma）研究へ切り替え。
   - **SWITCH:** LoRA でも改善しない／実測データ不足 → 傷が浅いうちに撤退し、別計画 **M-1（iHMP IBD 縦断マイクロバイオーム動態：GLV × Neural ODE）** へ切り替え。

---

## 1. Gemini 4 モデル・エフォート・目安時間の全体配分表

Antigravity では **Gemini 4 系のみ** を使用する。クォータ消費と品質を最適化するため、タスクの性質に応じてモデルとエフォート（思考レベル）を明示的に切り替える。

### 1-1. モデル役割定義（Gemini Only）

| モデル / モード | 使用エフォート | 主な役割 |
|---|---|---|
| **Gemini 4 Hydrogen** | `Low` 〜 `Medium` | 定型データ整形、SMILES テーブル生成、ファイル整理、ログ要約、軽微なプロット調整 |
| **Orchestrator (`Neon` + `Hydrogen`)** | 自動連携（標準） | 複数ファイルにまたがる実装・単体テスト・デバッグ反復（Neon が計画し Hydrogen が高速実装・テスト実行） |
| **Gemini 4 Neon** | `Medium` 〜 `High`（難所のみ `Extra`） | 複雑なデータパイプライン設計、Colab 冪等ランナー実装、統計解析コード、結果深掘り |
| **Gemini 4 Carbon** | `High`（上限） | 研究設計・統計モデル固定、Gate 1 最終判定、**独立セッションでの Critic（反証・査読）監査**、論文 Discussion 執筆 |

### 1-2. フェーズ別スケジュール・モデル・目安時間一覧

> **目安時間の見方:**  
> `稼働時間` ＝ Antigravity 実行＋人間監督の実作業時間 / `GPU時間` ＝ Google Colab（L4 / A100）の計算時間

| Phase | 期間目安 | 主要マイルストーン | 推奨モデル & エフォート | 稼働時間目安 | Colab GPU 時間目安 |
|---|---|---|---|---|---|
| **Phase 0** | Week 1（5 日） | 30 分 OMIX 監査（Route A/B 確定）、リポジトリ構築、`cellgemma-e4b` 疎通、学習分布照合、オープンデータ取得 | **Hydrogen (`Low`)** ＋ **Orchestrator** ＋ **Neon (`High`)** | 8〜12 時間 | 1〜2 時間（L4） |
| **Phase 1 (Gate 1)** | Week 2〜3（10 日） | 外部実測オルガノイド検証（Mode A/B 比較、炎症下酪酸鈍化再現）、**Gate 1 判定（Carbon Critic 監査）** | **Neon (`High`)** → 判定は **Carbon (`High`)** | 12〜18 時間 | 2〜4 時間（L4/A100） |
| **Phase 2** | ~~Week 4〜5（10 日）~~ **[CANCELLED — Gate 1 NO-GO]** | ~~IBD 全コホート統一 QC・5 大リネージ＆線維化筋線維芽細胞アノテーション・ドナー Pseudobulk 凍結~~ *(PIVOT-B により完全中止)* | — | 0 時間（中止） | 0 時間（中止） |
| **Phase 3** | ~~Week 6〜8（15 日）~~ **[CANCELLED — Gate 1 NO-GO]** | ~~Stage 3A（24 条件スクリーニング）→ Stage 3B（全ドナー 5 反復本解析）→ Stage 3C（サイトカイン共文脈）~~ *(51,000 推論アトラス完全中止)* | — | 0 時間（中止） | 0 時間（中止） |
| **Phase 4** | ~~Week 9〜10（10 日）~~ **[CANCELLED — Gate 1 NO-GO]** | ~~受容体 KD 共摂動、疾患シグネチャ逆転スコア、非炎症/炎症/狭窄の分岐統計、CellChat 下流推定~~ *(PIVOT-B により完全中止)* | — | 0 時間（中止） | 0 時間（中止） |
| **Phase 5** | ~~Week 11〜12（10 日）~~ **[CANCELLED — Gate 1 NO-GO]** | ~~独立コホート再現性（LOCO）、アブレーション、最終監査、図表作成、論文執筆~~ *(Step B1–B3 へ置換)* | — | 0 時間（中止） | 0 時間（中止） |
| **PIVOT-B (Step B1–B3)** | **Week 3〜5（計 2〜3 週間）** | **指標バグ修正＋2,060 件再集計、`GSE123553` 初代オルガノイド監査、`<=500` プロンプト因果切り分け診断、Carbon 最終 Critic 監査、Diagnostic Benchmark 論文凍結** | **Neon (`High`)** ＋ **Carbon (`High`)** | **18〜26 時間** | **`< 1.0` 時間（A100, `< 10 CU`）** |
| **合計** | **約 12 週間** | **査読投稿可能な完全オープン論文草稿＋再現コード一式** | **Gemini 4 系統一** | **74〜105 時間** | **15〜29 時間** |

---

## 2. リポジトリ＆ストレージ構成

```text
cellgemma-gut-atlas/                # GitHub 管理（Antigravity ワークスペース）
├── GEMINI.md                       # 常時適用ルール
├── docs/
│   ├── RESEARCH_PLAN.md            # 本ドキュメント
│   ├── ROUTE_DECISION_LOG.md       # Day 1 30分監査と Route A/B 確定ログ
│   ├── GATE1_REPORT.md             # Phase 1 外部検証結果と Go/Pivot/Switch 記録
│   └── CRITIC_AUDIT_LOG.md         # Carbon 独立セッションによる反証監査ログ
├── configs/
│   ├── metabolites.yaml            # 代謝産物20種＋対照4条件（SMILES・濃度・産生菌・受容体）
│   ├── cohorts.yaml                # 発見・検証・ベンチマークコホートのメタデータ定義
│   └── cellgemma_prompt.yaml       # 公式固定テンプレート・ハイパーパラメータ
├── src/
│   ├── audit/                      # OMIX チェック・学習分布（Tahoe/L1000/SciPlex）照合
│   ├── preprocess/                 # 統一QC・CellTypist・Pseudobulk生成・上位1000遺伝子変換
│   ├── inference/                  # Colab 用 CellGemma 冪等 JSONL 推論ランナー
│   ├── evaluation/                 # ランクベース残差DEG・GSEA・逆転スコア・統計混合モデル
│   └── downstream/                 # 受容体KD比較・CellChat投影・図表生成
├── notebooks/
│   ├── 00_colab_smoke_test.ipynb   # 薄い Colab ランナー（疎通）
│   ├── 01_colab_gate1_bench.ipynb  # 薄い Colab ランナー（Phase 1）
│   └── 03_colab_atlas_run.ipynb    # 薄い Colab ランナー（Phase 3/4）
└── tests/                          # pytest 単体テスト（ダミーカウントによるCI検証）
外部ストレージ配置ルール:

* 外付け SSD ($EXTERNAL_VOLUME/cellgemma_gut/): 生データ原本（.h5, .mtx, .h5ad）、完了バックアップ
* Google Drive (/content/drive/MyDrive/cellgemma_gut/): QC 済み Pseudobulk（.parquet）、推論結果（outputs/*.jsonl）、図表
* Colab ローカル (/content/work/): 実行中のモデル重みキャッシュ・入力データ一時コピー
3. 対象コホートと代謝産物パネル
3-1. 完全オープンデータ構成（Route B 標準）
区分	データセット候補（一次確認対象）	役割
外部実測ベンチマーク（Gate 1）	NCBI GEO 公開ヒト腸管モデル 7 件：`GSE200309`（iPSC 腸上皮 × SCFA 3 種 2 濃度）, `GSE198478`（T84 × 酪酸・二次胆汁酸 LCA/DCA/UDCA）, `GSE312490`（ヒト初代エンテロイド × ウロリチン A ＋ 炎症）, `GSE298547`（Caco-2/HCT116 × SCFA・HDACi 陽性対照）, `GSE228409`（SW480 × ILA ＋ LPS）, `GSE135428`（UC 腸–肝 MPS × SCFA ± 急性 T 細胞炎症パラドックス）, `GSE123553`（ヒト初代大腸オルガノイド未分化/分化 × 酪酸経時・補助参照）	非炎症・炎症・分化状態・化合物種別での Ground Truth 検証（※大容量 IBD scRNA-seq コホートは Gate 1 GO 通過後に外付け SSD へ取得）
IBD 発見コホート（主軸）	Broad SCP SCP1884（Kong et al., 71名 CD 炎症／非炎症）


Broad SCP SCP259（Smillie et al., UC 18名＋健常 12名）	炎症 vs 非炎症の大標本 Pseudobulk 発見軸
線維狭窄型 CD コホート（主軸）	公開線維狭窄型 CD 大規模アトラス（非炎症・炎症・狭窄の 3 段階・約 34.7 万細胞規模／Kong et al. 線維化 CD 等、CTHRC1+/POSTN+ 筋線維芽細胞を含むオープンデータ）	同一疾患内での「非炎症 → 炎症 → 線維狭窄」の 3 段階文脈比較
独立外部検証コホート（LOCO）	GEO GSE214695（同一バッチ内 HC6・UC6・CD6）


GEO GSE266616（CD 23名＋HC 16名）


GEO GSE255722（CD 回腸・腸間膜）	発見コホートのバイオマーカー・応答分岐の独立再現性検証
(任意：Route A 時のみ)	CNCB OMIX 申請不要オープン HSCR カウント行列	Day 1 30 分監査で即時取得・高品質確認できた場合のみ追加
3-2. 微生物由来代謝産物パネル（20 化合物 ＋ 4 対照）
RDKit で標準化した Canonical SMILES と生理的腸管濃度を configs/metabolites.yaml に凍結する。

* SCFA (4): 酪酸（Butyrate）、プロピオン酸（Propionate）、酢酸（Acetate）、吉草酸（Valerate）
* トリプトファン代謝産物 (5): IPA、IAA、I3A、ILA、キヌレン酸
* 二次胆汁酸 (5): LCA、3-oxoLCA、isoalloLCA、DCA、UDCA
* その他機能性代謝産物 (6): L-乳酸、コハク酸（炎症増悪側比較）、プトレシン、スペルミジン、GABA、ウロリチンA
* 必須対照 (4): 陽性対照（Vorinostat または Trichostatin A）、陰性対照（DMSO / マンニトール）、構造シャッフル対照（ランダム SMILES）、Cell-Context-Null 対照（Source: 遺伝子順位シャッフル）
4. Phase 別 自律実行プロトコル
Phase 0：30 分ルート確定・環境構築・学習分布監査（Week 1 / 8–12h）
1. Task 0.1 [30分タイムボックス]: OMIX オープン HSCR 監査
    * Model / Effort: Gemini 4 Hydrogen (Medium) ／ 目安: 0.5 時間
    * 実行: CNCB OMIX 等で申請不要かつ直接 DL 可能なヒト HSCR カウント行列＋ドナーメタデータの有無を確認し、docs/ROUTE_DECISION_LOG.md に記録。不確実または低品質なら即座に Route B 確定 を宣言する。
2. Task 0.2: リポジトリ・設定ファイル・単体テスト基盤の生成
    * Model / Effort: Orchestrator (Neon + Hydrogen) ／ 目安: 2〜3 時間
    * 実行: ディレクトリ一式、configs/metabolites.yaml（RDKit Canonical SMILES 検証付き）、configs/cohorts.yaml、tests/ を構築。
3. Task 0.3: google/cellgemma-e4b 疎通＆学習分布（In-distribution vs Zero-shot）照合
    * Model / Effort: Gemini 4 Neon (High) ／ 目安: 3〜4 時間（＋Colab L4 1〜2 時間）
    * 実行: notebooks/00_colab_smoke_test.ipynb で公式プロンプト形式の疎通と出力トークン長分布を実測。20 代謝産物 SMILES が CellGemma の学習セット（Tahoe / L1000 / SciPlex）に含まれるかを照合し表に固定する。
4. Task 0.4: 外部実測オルガノイド＆IBD オープンデータ取得
    * Model / Effort: Gemini 4 Hydrogen (Low) ／ 目安: 2〜3 時間
    * 実行: ダウンロードスクリプトを生成し、外付け SSD へ取得＋SHA256 チェックサム記録。
* Gate 0 合格条件: 公式サンプル再現完了、Route A/B 確定、外部実測ベンチマーク 2 件以上＋IBD コホート 2 件以上が外付け SSD に格納済み。
Phase 1：外部実測ベンチマーク ＆ 入力校正（Week 2–3 / 12–18h）【最重要 Gate 1】
1. Task 1.1: 外部実測データの前処理とグラウンドトゥルース DEG 算出
    * Model / Effort: Orchestrator (Neon + Hydrogen) ／ 目安: 3〜4 時間
    * 実行: `GSE200309`, `GSE198478`, `GSE312490`, `GSE298547`, `GSE228409`（生カウントは DESeq2/limma-voom）、`GSE135428`（RPKM は `limma-trend` on `log2(RPKM+1)`）、`GSE123553`（CEL は `limma` RMA）から真の DEG と経路 NES を算出。
    * **必須プロトコル（Split-Control；Nicol et al. 2026 / Zhou et al. 2026 対策）:** 対照レプリケートが $n \ge 4$ あるベンチマークでは、対照群を **モデル入力用 $C_{\text{in}}$（`Source:` 生成専用）** と **正解 DEG 算出用 $C_{\text{eval}}$（$\Delta_{\text{true}} = P - C_{\text{eval}}$ 専用）** に完全排他分割し、同一対照セルの使い回しによる偽相関を排除する。
2. Task 1.2: 入力校正（Mode A vs Mode B）＋ 対照比較ベンチマーク実行
    * Model / Effort: Gemini 4 Neon (High) ／ 目安: 5〜7 時間（＋Colab L4/A100 2〜4 時間）
    * 実行:
        * Mode A (Zero-shift): Mean Global == Source
        * Mode B (Reference-shift): tahoe / l1000 / sciplex 同梱 mean_delta_global.json を参照
        * 陽性対照（Vorinostat）・陰性対照・ランダム SMILES・Cell-Context-Null に加え、**ゼロパラメータ遺伝子分散／ベースライン発現順ベースライン（Kendiukhov 2026 / Ahlmann-Eltze et al. 2025 対策）** の 5 ベースラインを全条件 R=5 反復で評価。
3. Task 1.3: 定量評価（デコーダ非依存主指標 ＋ 2025–2026 批判対応指標）
    * Model / Effort: Gemini 4 Neon (High) ／ 目安: 2〜3 時間
    * 実行:
        * 上位 K 残差遺伝子の方向一致率（Sign Accuracy）、重み付き順位相関、DE 回復 AUROC/AUPRC、GSEA 経路 NES 相関。
        * **`Systema` 型 Off-Diagonal 化合物間特異性 & MRR（Viñas et al. 2025 / Liu et al. 2025 対策）:** 多化合物データセット（`GSE200309`, `GSE198478`, `GSE298547`）で、予測残差が非対応化合物より対応化合物の真の DEG と有意に高く一致することを検証。
        * **3 階層リーク認識層別報告（Lin et al. 2026 対策）:** Tier 1（Exact/Salt In-Distribution）、Tier 2（Stereoisomer Neighbor）、Tier 3（Strict Zero-Shot：全 SCFA・ウロリチン A 等 13 種）を必ず分離報告。
        * **Stage-1 Active-Token ゲーティング（Mane 2026 対策）:** 補助的に Stage-2 `ExpressionDecoder` を参照する場合も、Stage-1 が実際に出力した `+GENE`/`-GENE` トークン集合に厳格ゲートし、`mean_delta_global` インフレ罠（44%）を構造的に排除する。
        * 炎症パラドックス（`GSE135428`, `GSE312490`, `GSE123553` における `SLC16A1`/`FFAR2` 低下と炎症下応答変化）の再現性を評価。
4. Task 1.4: Gate 1 独立 Critic 監査と Go / Pivot / Switch 決定
    * Model / Effort: Gemini 4 Carbon (High)（新規独立セッション） ／ 目安: 2〜3 時間
    * 実行: docs/GATE1_REPORT.md を生成し、以下で判定する。
        * GO: 置換検定 p 値 0.05 未満でランダム SMILES・Mean Global・Cell-Context-Null を有意に上回り、陽性対照が分離、かつ酪酸応答方向が整合。
        * PIVOT: 上記未達だが LoRA 適応用の公開腸管摂動データが十分 → LoRA ドメイン適応計画へ改訂。
        * SWITCH: 改善見込み薄 → プロジェクト停止し M-1（iHMP IBD 微生物群集動態）へ移行。
Phase 2：標準化患者 Pseudobulk アトラス構築（Week 4–5 / 12–16h） **[CANCELLED 2026-12-05 — Gate 1 NO-GO / PIVOT-B 移行により完全中止；以下は事前登録履歴として保持]**
1. Task 2.1: 統一 QC と二重細胞（Doublet）・ミトコンドリア除去
    * Model / Effort: Orchestrator (Neon + Hydrogen) ／ 目安: 4〜5 時間（＋Colab 2 時間）
    * 実行: 全コホートの生カウント（Raw UMI）整合性を確認し、統一フィルタで QC 実行。
2. Task 2.2: 疾患横断 5 大リネージ＋線維化サブ状態の統一アノテーション
    * Model / Effort: Gemini 4 Neon (High) ／ 目安: 5〜7 時間（＋Colab 2〜3 時間）
    * 実行: CellTypist 腸管参照モデル＋マーカー検証で統一分類：
        * 上皮系: 吸収上皮、杯細胞、幹／前駆細胞、炎症ストレス上皮
        * 間質・線維化系: 正常線維芽細胞、炎症性線維芽細胞（S4 / IL11+）、活性化筋線維芽細胞（CTHRC1+ / POSTN+ / ACTA2+）
        * 骨髄系: 定常マクロファージ、炎症性 M1/M2 様マクロファージ
        * リンパ系: CD4+ T（Th17 / Treg）、CD8+ T、B／形質細胞
        * (Route A 時のみ) 腸管グリア系（Canonical EGC / Schwann-like glia）
3. Task 2.3: ドナー × 病変状態 × 細胞種 Pseudobulk 凍結
    * Model / Effort: Gemini 4 Hydrogen (Medium) ／ 目安: 3〜4 時間
    * 実行: 30 細胞未満の擬似群を除外し、上位 1,000 遺伝子リスト化済み .parquet を Google Drive と外付け SSD に凍結保存。
Phase 3：2 段階 In Silico 摂動アトラス生成（Week 6–8 / 10–14h ＋ GPU 6–12h） **[CANCELLED 2026-12-05 — 51,000 推論アトラス計画完全中止；事前登録履歴として保持]**
1. Task 3.1: 冪等バッチ推論ランナーの実装とテスト
    * Model / Effort: Gemini 4 Neon (High) ／ 目安: 3〜4 時間
    * 実行: src/inference/run_cellgemma.py を実装（BF16、バッチ推論、100 件ごと Drive フラッシュ、(cohort, donor_id, state, cell_type, compound, seed) キーでの自動レジューム）。
2. Task 3.2: Stage 3A（広域スクリーニング）
    * Model / Effort: Gemini 4 Hydrogen (Medium)（実行管理・集計） ／ 目安: 2〜3 時間（＋Colab A100 1.5〜2.5 時間）
    * 実行: 24 条件 × 代表 Pseudobulk 約 200 サンプル × R=3 反復 ＝ 約 14,400 推論。構造特異性と活性の高い上位 8〜10 代謝産物＋対照 2 条件を選抜。
3. Task 3.3: Stage 3B（全ドナー解像度 本アトラス）
    * Model / Effort: Gemini 4 Hydrogen (Medium) ＋ Neon (Medium)（異常検知） ／ 目安: 3〜4 時間（＋Colab A100 4〜7 時間・分割実行）
    * 実行: 10〜12 条件 × 全ドナー層化 Pseudobulk（約 700〜850 サンプル）× R=5 反復 ＝ 約 40,000〜51,000 推論。5 反復間の Jaccard 係数・Kendall's W を算出し、再現率 60% 以上のコンセンサス +GENE/-GENE を確定。
4. Task 3.4: Stage 3C（炎症サイトカイン共文脈テスト）
    * Model / Effort: Gemini 4 Neon (Medium) ／ 目安: 2〜3 時間（＋Colab L4/A100 1〜2 時間）
    * 実行: 非炎症上皮・線維芽細胞へ TNF-α / IL-1β / TGF-β1 摂動を加えた仮想病態と、実患者の炎症／線維狭窄状態とで代謝産物抵抗性が一致するかを比較。
Phase 4：機構的自己検証・統計解析・下流クロストーク（Week 9–10 / 14–20h） **[CANCELLED 2026-12-05 — PIVOT-B 移行により完全中止；事前登録履歴として保持]**
1. Task 4.1: 受容体ノックダウン共摂動（メカニズム検証：同一プロンプト内共摂動プロトコル）
    * Model / Effort: Gemini 4 Neon (High) ／ 目安: 4〜5 時間（＋Colab L4/A100 2〜3 時間）
    * 実行: CellGemma のモダリティ分断（単独 CRISPR KD と単独 Drug SMILES の無教師コサイン照合が `AUROC ≈ 0.50` へ崩壊する現象；Mane 2026）を回避するため、単独比較ではなく **同一プロンプト内での共摂動減弱（`代謝産物 SMILES + 標的受容体 KD` vs `代謝産物 SMILES + 非関連遺伝子 KD`）** で `FFAR2`, `FFAR3`, `AHR`, `NR1H4`, `GPBAR1`, `HDAC1/2/3`, `SLC16A1` 依存の Stage-1 下流転写応答減弱を定量確認する。
2. Task 4.2: 疾患シグネチャ逆転スコア＆混合効果統計モデル
    * Model / Effort: Gemini 4 Neon (Extra) または Gemini 4 Carbon (High) ／ 目安: 6〜8 時間
    * 実行:
        * 実測「病変（炎症／狭窄）vs 非炎症」DEG モジュール（バリア・NF-κB・ECM 線維化）に対する逆転スコアおよび悪化（パラドックス）スコアを算出。
        * 解析単位はドナーレベルに厳格統一。 線形混合効果モデル（固定効果：病変状態・部位・年齢/性別、変量効果：ドナーID・コホートID）＋ Benjamini-Hochberg 補正（FDR 0.05 未満）。
        * (Route A の場合は、各コホート内の二重差分 ΔΔ のみで横断比較)
3. Task 4.3: 二次的な細胞間クロストーク変化推定（CellChat / LIANA）
    * Model / Effort: Orchestrator (Neon + Hydrogen) ／ 目安: 4〜6 時間
    * 実行: コンセンサス残差 DEG をリガンド–受容体ペアへ投影し、上皮–線維芽細胞–マクロファージ間の抗炎症・抗線維化シグナル変化を推定。
Phase 5：独立検証・Critic 最終監査・論文執筆・公開凍結（Week 11–12 / 18–25h） **[REPLACED BY PIVOT-B Step B1–B3 2026-12-05 — 事前登録履歴として保持]**
1. Task 5.1: 独立検証コホート（LOCO）再現性＆アブレーション
    * Model / Effort: Gemini 4 Neon (High) ／ 目安: 5〜7 時間（＋Colab 1〜2 時間）
    * 実行: SCP1884 / SCP259 で同定した「代謝産物高応答／抵抗性」細胞状態バイオマーカーが、独立コホート（GSE214695, GSE266616 等）で同一方向に再現するかを検証。
2. Task 5.2: 独立 Critic 最終監査（Reviewer 2 模擬査読）
    * Model / Effort: Gemini 4 Carbon (High)（新規独立セッション） ／ 目安: 3〜4 時間
    * 実行: Section 5 のチェックリストに基づき、バッチ交絡・データリーク・デコーダバイアス・過剰な臨床主張を網羅的に叩き、docs/CRITIC_AUDIT_LOG.md に修正要否を記録。
3. Task 5.3: 論文用 Figure 1–5 生成
    * Model / Effort: Gemini 4 Hydrogen (Medium) ＋ Neon (Medium) ／ 目安: 4〜6 時間
    * 実行: 出版品質（300 dpi SVG/PDF、色覚多様性対応パレット）で Figure 1–5 と補足表を出力。
4. Task 5.4: 原稿執筆（Quarto / LaTeX）＆ 再現パッケージ凍結
    * Model / Effort: Gemini 4 Carbon (High)（Methods / Results / Discussion 精査）＋ Hydrogen (Low)（引用・BibTeX 整合確認） ／ 目安: 6〜8 時間
    * 実行: DOI・数値・図表番号の完全一致を確認し、OSF / Zenodo / GitHub へコード・SMILES・シードを凍結。
5. 独立 Critic 監査プロトコル（Gemini 4 Carbon 必須チェックリスト）
Gate 1（Phase 1 末）および最終監査（Phase 5）では、実装履歴を引き継がない新規セッションで Gemini 4 Carbon (High) を起動し、以下の 7 項目を容赦なく検証させる。

1. 偽反復・データリーク・Split-Control 監査: 統計検定の自由度が細胞数ではなくドナー数になっているか？ 発見コホートの選定情報が独立検証コホートに漏れていないか？ Gate 1 で入力対照 $C_{\text{in}}$ と評価対照 $C_{\text{eval}}$ を排他分割しているか（Nicol et al. 2026）？
2. 学習分布バイアス・3 階層リーク監査: Tier 1（Exact/Salt In-Distribution）・Tier 2（Stereoisomer Neighbor）・Tier 3（Strict Zero-Shot 13 種）を分離報告しているか（Lin et al. 2026）？
3. 化学構造・文脈・高分散遺伝子の偽陽性監査: ランダム SMILES・Cell-Context-Null・ゼロパラメータ遺伝子分散ベースライン（Kendiukhov 2026）を上回り、`Systema` 型 Off-diagonal 化合物間特異性 / MRR（Viñas et al. 2025）が有意か？
4. デコーダ非転移性・Active-Token ゲーティング監査: 主結論がデコーダ非依存の Stage-1 残差ランク指標で成立しており、Stage-2 補助参照時も Stage-1 Active-Token でゲートして `mean_delta_global` インフレ罠（Mane 2026）を排除しているか？
5. 反復サンプリング安定性監査: temperature=0.7 の確率的揺らぎにより、1 回しか出ていないノイズ遺伝子を過大解釈していないか？
6. スコープ逸脱・過剰主張監査: 「生菌（プロバイオティクス）が効く」「臨床で治療効果がある」といった根拠を超える表現が混入していないか？ 薬物動態・粘液層・TLR 経路の欠落を Limitations に明記しているか？
7. 数値・引用照合: 本文中のすべての数値・p 値・サンプル数が outputs/ の実測集計 CSV と 1 桁単位で一致しているか？
6. Antigravity 開始プロンプト（Phase 0 着手用テンプレート）
Antigravity を開いたら、まずモデルを Gemini 4 Hydrogen (Medium) に設定して以下を実行する。
Plaintext

@docs/RESEARCH_PLAN.md と @GEMINI.md を読み込み、Phase 0 の Task 0.1（30分タイムボックスでの OMIX オープン HSCR カウント行列監査）を実行してください。
GSA-Human の利用申請が必要なデータはすべて除外対象とします。
即時ダウンロード可能な高品質ヒト HSCR カウント行列＋ドナーメタデータが見つからない場合は、30分以内に探索を打ち切り、Route B（完全オープンデータによる IBD：UC・炎症性CD・線維狭窄型CD）への確定を docs/ROUTE_DECISION_LOG.md に記録してください。

