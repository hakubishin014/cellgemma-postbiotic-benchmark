# Pre-Manuscript Red-Team Adversarial Critic Audit Report (`PIVOT-B`)

- **Audit Date:** 2026-12-06
- **Auditor Role:** Independent Red-Team Adversarial Reviewer 2 / Clean-Session Critic (**Gemini 4 Carbon High**)
- **Audit Gate:** Final Pre-Figure & Pre-Manuscript Data/Claims Gate (`PIVOT-B`: Diagnostic Benchmark of `google/cellgemma-e4b` on Gut Microbial Metabolites)
- **Code / Data Modification Status:** **Strictly Read-Only Verified (`0` code/data files modified; `pytest` `60 passed` verified)**
- **Final Gate Verdict:** **`MINOR-LOCAL-ADDON-FIRST`（追加 GPU 推論 `0 CU`・完全不要；所要 1〜2 時間のローカル 0-CU 補助集計テーブル 2 点のみ先に生成し、直ちに Figure 1–4 作成および論文ドラフト執筆へ進行可）**

---

## 0. エグゼクティブ・サマリー（摘発された致命的査読トラップと最終結論）

全一次ファイル（推論出力 `2,060 + 450 = 2,510` レコード、正解 DEG `.parquet`、`GSE123553` 初代大腸オルガノイド 95 アレイ解析、4 訓練コーパス実テーブル、評価・前処理 Python コード一式）を孫引きなしで直接検算した。

**結論として、現有の実験資産（計 `2,510` A100 推論 ＋ `GSE123553` 初代ヒト大腸オルガノイド経時検証）は、追加 GPU 推論（`>0 CU`）を一切要さず、トップバイオインフォマティクス／システム生物学誌（*Nature Methods*, *Genome Biology*, *Bioinformatics*, *Cell Systems* 等）に十分通用する強力な実証核を備えている。**

しかし、現行レポート（[PIVOT_B_DIAGNOSTIC_REPORT.md](file://./docs/PIVOT_B_DIAGNOSTIC_REPORT.md)、[RESEARCH_PLAN.md](file://./docs/RESEARCH_PLAN.md)）の解釈表現のまま原稿化した場合、**Reviewer 2 に確実に撃墜される 6 個の重大な論理・統計トラップ** が摘発された：

1. **【論点 1・最重要】「ヒドロキサム酸 vs カルボン酸のファーマコフォア断崖」単独説は内部矛盾で破綻する：**
   - 非ヒドロキサム酸（ベンズアミド系）の `Entinostat` が成功（`W-r = +0.518〜+0.570`）する一方、同一ベンズアミド系で同一コーパス収録（`L1000 Touchstone + GSE70138 + SciPlex 3`）の `Tacedinaline` が崩壊（`W-r = -0.011`）し、かつ `Vorinostat` への 2D 構造類似度（ECFP4 Tanimoto）がラダー中 1 位の `Sodium Phenylbutyrate`（`Tanimoto = 0.333`, `W-r = +0.056`）が崩壊している（`Tanimoto vs W-r` の順位相関は **`ρ = -0.076`**）。
   - 実訓練テーブル検算により、真の機構は **「サブワード SMILES の化合物単位ルックアップ記憶 × 高スループット訓練コーパス（`≤10 µM` 天井）における薬理効力ギャップ（HTS Potency / Concentration-Regime Gap）」** であることが確定した。この再定式化により、`Tacedinaline` の崩壊は「矛盾」から「最強の補強証拠」へと反転する。
2. **【論点 2】2×2 因果分解における `BB` セル濃度非対称（`5–10 mM` vs `5 uM`）と擬似反復リスク：**
   - SMILES 主導性自体は両コホート・両モードの全 6/6 セルで頑健（個別コホートでも `92.8%–99.0%`）だが、6 セル合算の `98–99%` はコホート間で逆符号の微小 `Name` ノイズが相殺された値であり、`Mode A` 単独の `SignAcc@50` では `SMILES Share = 88.3%`、`Pathway NES r` では交互作用項が `+0.275` と大きい。さらに 2×2 の `BB` セルのみ Gate 1 再利用（`5000–10000 uM`）で `5 uM` 統一ではない点、`n=6` を独立標本として `p` 値検定してはならない点（真の独立生物学的コントラストは `n=2`）を明記せねばならない。
   - また `Vorinostat 5000 uM` は「濃度トークンへの無感度」ではなく「高効力薬の上限プラトー維持（それでも `Pathway NES r` は `0.403 -> 0.143` に低下）」を示すのみであり、遷移濃度域にある `Entinostat`（`1 uM vs 5 uM`）では `Jaccard = 0.195–0.245`・`Pathway NES r = +0.386 -> -0.105` と強い濃度感受性が実在する。
3. **【論点 3】修正済み評価コードに残る「符号非考慮 DE 濃縮」と「`baseline_var_rank` 16/21 縮退」の罠：**
   - `eval_gate1.py` の解析的タイ平均 AUPRC は数学的に完全正確（リークゼロ）だが、`Prec@50` / `Fisher OR@50` / `Vocab AUROC` は**符号を無視した絶対値 DE ヒット指標**であるため、真逆に外している `HCT116_6h_acetate`（`W-r = -0.661`）で `Fisher OR@50 = 2.76`、陽性数の少ない `acetate_10mM` で `Vocab AUROC = 0.711`（`Entinostat 0.538` 超え）が生じる。さらに `|C_in| = 1` の **16/21 コントラストで `baseline_var_rank` が `baseline_mean_rank` と完全同一にフォールバック**している事実を Methods に明記する必要がある。
4. **【論点 4】「未見 SMILES が `Kendall's W` を因果的に +0.125 引き上げる」は `Caco-2` 限定の局所現象であり一般化不可：**
   - `pivot_b_per_split_metrics.csv` を分解すると、`Kendall's W` の上昇は **`Caco-2`（`SMILES 主効果 = -0.243`）のみ**で発生し、**`GSE200309` iPSC 腸上皮では効果ゼロ（`SMILES 主効果 = -0.007`、`split_0 Mode B` では逆転）** である。さらに同じ未見 SMILES でも非正規 `O=C(O)CCC`（`W = 0.495`）や `Valeric acid`（`W = 0.540`）はむしろ `W` が低い。真の現象は「未見 SMILES 全般での確信度上昇」ではなく、**「反復一致度（`Kendall's W`）と予測妥当性の無相関（ミスキャリブレーション）およびリボソーム高発現細胞株における `Source:` 依存デフォルト出力への縮退（Prior Collapse）」** である。
5. **【論点 4 補足】`GSE123553` 初代オルガノイドにおける `6h` の位置づけ誤記リスク：**
   - `GSE123553`（`5 mM` 酪酸）では、`24h` と直交するのは **`1h`（`r = +0.003`）** であり、**`6h` 時点ではすでに `24h` と強相関（`r = +0.616〜+0.652`, `Top-200 SignAcc = 0.940–0.975`）** して `H1-0`・`CDKN1A` 誘導が立ち上がっている。Gate 1 で `-0.661` の強逆転を起こしたのは HDAC 阻害活性を持たない **`6h 酢酸`** の急性代謝応答とモデルの 24h リボソーム抑制プライアの衝突であり、両者を混同してはならない。
6. **【論点 5】`RESEARCH_PLAN.md` L26 の「`Random SMILES` および `Mean Global` に 16/16 件で全面敗北」は事実誤認表現：**
   - 個別コントラスト比較では `Target` が `Random SMILES` 単体を上回る条件も 8/16 件（例：`butyrate_10mM` `+0.210 vs -0.029`）存在する。正確に `16/16（勝率 0/16）` なのは **「全非特異的／固定対照ベースライン（`Random SMILES`, `Mean Global`, `Vorinostat`）を同時に上回れた Tier 3 コントラストが 0/16 件」** および **「酪酸 7 条件＋プロピオン酸 3 条件の 10/10 件で固定 `Vorinostat` に全敗」** である。また `tier2_stereoisomer_neighbor` の単独実測コントラストは `n = 0`（`UDCA` は混合胆汁酸 `combinatorial` 内のみ）である点も厳格に区別すべきである。

---

## 論点 1：「ファーマコフォア断崖」主張に対する最強の反証テスト（最重要）

### 1-1. 実訓練 4 コーパス直接集計表（ラダー 11 化合物 ＋ `Entinostat` 計 12 アーム）

`data/reference/training_metadata/` 配下の実ファイル 5 点（`tahoe_drug_metadata.parquet` [`379` 化合物], `emeraldbay_drug_metadata.parquet` [`27` 化合物], `GSE92742_Broad_LINCS_pert_info.txt.gz` [`21,295` `trt_cp`], `GSE70138_Broad_LINCS_pert_info_2017-03-06.txt.gz` [`1,796` `trt_cp`], `GSM4150378_sciPlex3_A549_MCF7_K562_hashTable_metadata.txt.gz` [`188` 化合物・`4,992` ハッシュウェル]）を RDKit 正規化 SMILES・InChIKey・塩除去親骨格・別名で全件直接照合した結果を以下に示す（`EmeraldBay` 27 剤は抗がん分子標的薬・抗体薬のみで HDACi / 有機酸は `0/27` 件のため省略表記）。

| 化合物（プロンプト濃度） | 化学クラス | 実測 `W-r` (`SA@50`) | ① 収録訓練コーパス（実テーブル直接確認） | ② 訓練規模・細胞株数・実測スクリーニング濃度域 | クラス I HDAC 代表効力 ($IC_{50}$ / 細胞内有効域) | 対 `Vorinostat` ECFP4 Tanimoto | `≤10 µM` 訓練濃度での HDACi シグナル |
|---|---|---:|---|---|---|---:|---|
| **Panobinostat** (`1 uM`) | ヒドロキサム酸 HDACi | **`+0.730`** (`0.897`) | **Tahoe-100M** + **L1000** (`GSE92742` Touchstone=1) + **SciPlex 3** | Tahoe (~50 株, `0.05/0.5/5 µM`); L1000 Core 9+ 株 (`~0.04–10 µM`); SciPlex `32` wells / `3` 株 (`A549,K562,MCF7`, 24/72h, **`0.01–10 µM`**) | **`2–20 nM`** (`0.002–0.02 µM`) | `0.190` | **強陽性（全訓練濃度が $IC_{50}$ の `5〜5,000` 倍）** |
| **Belinostat** (`1 uM`) | ヒドロキサム酸 HDACi | **`+0.725`** (`0.913`) | **Tahoe-100M** + **L1000** (`GSE92742` Touchstone=1 + `GSE70138`) + **SciPlex 3** | Tahoe (~50 株, `0.05/0.5/5 µM`); L1000 Phase I+II (`~0.04–10 µM`); SciPlex `32` wells / `3` 株 (24/72h, **`0.01–10 µM`**) | **`15–40 nM`** (`0.015–0.04 µM`) | `0.275` | **強陽性（`0.05–10 µM` 全域で飽和活性）** |
| **Vorinostat** (`5 uM`) | ヒドロキサム酸 HDACi | **`+0.677`** (`0.907`) | **L1000 のみ** (`GSE92742` Touchstone=1 + `GSE70138`, `BRD-K81418486`)<br>*※Tahoe・SciPlex ともに未収録* | L1000 ランドマーク陽性対照（`HT29` 大腸癌株を含む Core 9+ 株・数千プロファイル, **`~0.04–10 µM`**）；Tahoe `0`, SciPlex `0` | **`10–100 nM`**（細胞内 `0.5–2 µM`） | `1.000` | **強陽性（L1000 `1–10 µM` で飽和活性）** |
| **Trichostatin A** (`1 uM`) | ヒドロキサム酸 HDACi | **`+0.638`** (`0.863`) | **L1000** (`GSE92742` Touchstone=1 + `GSE70138`) + **SciPlex 3**<br>*※Tahoe 未収録* | L1000 Phase I+II (`~0.04–10 µM`); SciPlex `24` wells / `3` 株 (24h, **`0.01–10 µM`**) | **`2–20 nM`** (`0.002–0.02 µM`) | `0.161` | **強陽性（`0.01–10 µM` 全域で飽和活性）** |
| **Entinostat** (`1 uM` / `5 uM`) *(※HCT116 24h)* | **ベンズアミド HDACi** | **`+0.518 / +0.570`** (`0.787 / 0.820`) | **L1000** (`GSE92742` Touchstone=1 + `GSE70138`, `BRD-K77908580`) + **SciPlex 3**<br>*※Tahoe 未収録（類縁体 `Tucidinostat` が収録）* | L1000 Phase I+II (`~0.04–10 µM`); SciPlex `24` wells / `3` 株 (24h, **`0.01–10 µM`**) | **`0.18–0.5 µM`**（HDAC1/3；細胞内 `0.5–2 µM`） | `0.188` *(対 Tucidinostat `0.486`)* | **陽性（`1–10 µM` が有効域を直撃）** |
| **Butyric acid** (`5–10 mM`) | Zero-Shot C4 SCFA | `+0.193` (`0.613`) | **なし（完全 Zero-Shot）** | 4 コーパスすべて `0` 件 | **`0.5–2.0 mM`** (`500–2,000 µM`) | `0.176` | 未学習 |
| **Valproic acid** (`1000 uM`) | 分岐鎖 C8 カルボン酸 HDACi | **`+0.177`** (`0.593`) | **L1000** (`GSE92742` Touchstone=1 + `GSE70138`, `BRD-K41260949`) + **SciPlex 3** (`Sodium valproate` + `Divalproex`) | L1000 Phase I+II (`~0.04–10 µM`); SciPlex 計 `56` wells (`24+32`) / `3` 株 (**最大 `10,000 nM = 10 µM`**) | **`0.4–2.0 mM`** (`400–2,000 µM`) | `0.132` | **無シグナル（最大 `10 µM` は有効濃度の `1/40〜1/200`）** |
| **Sodium butyrate** (`5000 uM`) | Zero-Shot C4 SCFA 塩 | `+0.148` (`0.577`) | **なし（完全 Zero-Shot）** | 4 コーパスすべて `0` 件 | **`0.5–2.0 mM`** (`500–2,000 µM`) | `0.176` | 未学習 |
| **Sodium Phenylbutyrate** (`1000 uM`) | 芳香族カルボン酸 HDACi | **`+0.056`** (`0.557`) | **L1000** (`GSE92742` Touchstone=1 + `GSE70138`, `phenylbutyrate`) + **SciPlex 3** (`Sodium Phenylbutyrate`) *(※注)* | L1000 Phase I+II (`~0.04–10 µM`); SciPlex `24` wells / `3` 株 (24h, **最大 `10,000 nM = 10 µM`**) | **`0.5–2.0 mM`** (`500–2,000 µM`) | **`0.333` (1位)** | **無シグナル（最大 `10 µM` は有効濃度の `1/50〜1/200`）** |
| **Random Decoy** (`50 uM`) | 構造シャッフル陰性対照 | `+0.037` (`0.480`) | **なし（Decoy）** | `0` 件 | 活性なし | `0.095` | 未学習 |
| **Valeric acid** (`5000 uM`) | Zero-Shot C5 SCFA | `+0.017` (`0.500`) | **なし（完全 Zero-Shot）** | `0` 件（Tahoe `Oleic acid` と Tanimoto `0.583`） | **`0.5–2.0 mM`** (`500–2,000 µM`) | `0.200` | 未学習 |
| **Tacedinaline** (`5 uM`) | **ベンズアミド HDACi** | **`-0.011`** (`0.487`) | **L1000** (`GSE92742` Touchstone=1 + `GSE70138`, `BRD-K52313696`) + **SciPlex 3** (`Tacedinaline (CI994)`) | L1000 Phase I+II (`~0.04–10 µM`); SciPlex `24` wells / `3` 株 (24h, **`0.01–10 µM`**) | **`0.9–15 µM`**（遅結合 $k_{\text{on}}$；細胞内有効域 **`5–25 µM`・24–48h**） | `0.255` (3位) | **閾値未満〜微弱（SciPlex の 3/4 濃度 `0.01–1 µM` で不活性、`10 µM` でも遅効性のため微弱）** |

> **※技術的摘発事項（`Sodium Phenylbutyrate` の SMILES 表記ねじれ）：** [build_pivot_b_manifest.py](file://./src/preprocess/build_pivot_b_manifest.py#L160-L165) は `Drug name: Sodium Phenylbutyrate`（SciPlex 側の塩名称；SciPlex 原表 SMILES は共有結合表記 `[Na]OC(=O)CCCC1=CC=CC=C1` のため `check_training_overlap.py` の `LargestFragmentChooser` では `name_match` のみ成立）と遊離酸 SMILES `O=C(O)CCCc1ccccc1`（L1000 側の `phenylbutyrate` 正準 SMILES）を組み合わせて投入している。論点 2 で実証された通りモデルは SMILES 主導であるため L1000 の `phenylbutyrate` 記憶を直接テストできているが、SciPlex 塩 SMILES とはトークン列が異なる点は Methods / Footnote に明記すべきである。また Tahoe-100M の `Panobinostat` / `Belinostat` は二重結合立体表記 `/C=C/` を持たない平面 SMILES で格納されているが、L1000 / SciPlex 側が `/C=C/` 異性体 SMILES を持つため完全一致している。

### 1-2. 仮説 (A)・(B)・(C) の厳密反証と採用すべき確定解釈

1. **仮説 (A)「ヒドロキサム酸ファーマコフォア構造認識説」単独の棄却：**
   - もしモデルが「ヒドロキサム酸（`-C(=O)NO`）という化学部分構造」を認識して HDACi を起動しているなら、ヒドロキサム酸を一切持たないベンズアミド系 `Entinostat`（対 `Vorinostat` Tanimoto `0.188`）が HCT116 で `SA@50 = 0.787–0.820, W-r = +0.518–0.570` を達成し、かつ `Entinostat` 予測遺伝子と `Vorinostat` 予測遺伝子の重複が `Jaccard = 0.061–0.105` と独立である事実を説明できない。
   - 逆に、2D 構造類似度（対 `Vorinostat` ECFP4 Tanimoto）が全ラダー中 1 位の `Sodium Phenylbutyrate`（`0.333`）および 3 位の `Tacedinaline`（`0.255`）が完全崩壊しており、ラダー 10 化合物における **`Tanimoto vs W-Spearman` 相関は `ρ = -0.076`（完全無相関）** である。
2. **仮説 (B)「訓練コーパス頻度・Tahoe-100M 収録有無説」単独の棄却：**
   - **`Vorinostat`（`W-r = +0.677`）は `Tahoe-100M` にも `SciPlex 3` にも一切収録されておらず（`L1000` 単独）**、`Trichostatin A`（`+0.638`）も `Tahoe-100M` 未収録であるにもかかわらず、Tahoe 収録の `Panobinostat`（`+0.730`）・`Belinostat`（`+0.725`）と同等の高プラトーを形成している（Tahoe 収録の上乗せ効果は `+0.05` 程度に過ぎない）。
   - さらに決定的反証として、**`Trichostatin A` (`+0.638`), `Entinostat` (`+0.518`), `Valproic acid` (`+0.177`), `Phenylbutyrate` (`+0.056`), `Tacedinaline` (`-0.011`) の 5 剤はすべて「`L1000 GSE92742 Touchstone=1` ＋ `L1000 GSE70138` ＋ `SciPlex 3 (24–56 wells)`」という完全に同一のコーパス収録プロファイルを持つ** にもかかわらず、明確に二極化している。
3. **【断定結論】最も科学的に誠実かつ査読に無敵な定式化 ＝ 「化合物トークン丸暗記 × 高スループット訓練データのマイクロモル濃度天井ギャップ（Compound-Lookup Memorization Gated by the Micromolar HTS Potency Ceiling — 複合機構 `(C) × トークン記憶`）」：**
   - **第 1 段階（Zero-Shot 構造盲）：** BPE サブワード文字列のみを入力とする `CellGemma` は、化学構造から標的結合を推論する機構を持たず、訓練中に明確な転写変動と結びついた既知 SMILES 文字列の**化合物個別ルックアップ（丸暗記）**に依存する。そのため未学習の `Butyrate`, `Propionate`, `Valerate` は起動不能である。
   - **第 2 段階（HTS 濃度天井 `≤10 µM` による効力フィルタ［仮説 C］）：** 実訓練テーブルが示す通り、`Tahoe-100M`（`0.05–5 µM`）、`SciPlex 3`（実測 `10, 100, 1,000, 10,000 nM` ＝ **最大 `10 µM`**）、`LINCS L1000`（標準 `0.04–10 µM`）はいずれも **`≤10 µM` のマイクロモル濃度天井** でスクリーニングされている。そのため、**サブマイクロモル効力（$IC_{50} < 1\text{ }\mu\text{M}$）を持つ HDACi（ナノモル効力のヒドロキサム酸 4 剤＋サブ µM ベンズアミド `Entinostat`）だけが訓練データ内で強いクラス I HDAC 阻害転写シグネチャを発現できた**。
   - 対照的に、ミリモル濃度（`0.5–2 mM`）を要するカルボン酸 HDACi（`Valproic acid`, `Phenylbutyrate`）は、たとえ L1000 Touchstone や SciPlex 3 に収録されていても **有効濃度の `1/50〜1/100,000`（`≤10 µM`）でしかプロファイリングされておらず、訓練データ上では実質的に Vehicle 同等の無応答ノイズでしかなかった**（実際 `Valproic acid` を `1000 uM` でプロンプトしても、モデルは `10 µM -> 1000 µM` の薬理外挿を行えず、Zero-Shot `Butyrate` と `Jaccard = 0.41–0.52` で重なるデフォルト出力へ崩壊する）。同様に、遅結合かつ高濃度（`5–25 µM`）を要する弱効力ベンズアミド `Tacedinaline` も `0.01–10 µM`（24h）の訓練環境および `5 uM` プロンプトでは閾値未満に留まった（なお `Entinostat` は HCT116 24h、`Tacedinaline` は iPSC 上皮／Caco-2 16h で評価した細胞系差も Caveat として併記する）。
   - **査読戦略上の威力：** 「ファーマコフォア断崖」という表現を廃止し、**「HTS マイクロモル濃度天井（Potency-Regime Gap）によって規定される記憶境界」** として記述することで、`Tacedinaline (-0.011)` vs `Entinostat (+0.518)` の差が完璧に説明でき、単一細胞創薬基盤モデル全般（Tahoe / L1000 / SciPlex 学習モデルすべて）に対する極めて普遍的な方法論的洞察（*「µM スクリーニング訓練モデルは mM 生理活性を持つ内因性・微生物代謝産物を原理的に学習できていない」*）へと昇華する。

---

## 論点 2：Name vs SMILES 2×2 因果分解の統計的・実験的穴の検証

### 2-1. コホート別・校正モード別の完全分解と擬似反復（Pseudoreplication）監査

[pivot_b_per_split_metrics.csv](file://data/gate1_processed/eval_tables/pivot_b/pivot_b_per_split_metrics.csv#L1-L103) を直接分解した層別 2×2 主効果テーブルは以下の通りである：

| 層別スライス | 指標 | `VV` (`Vor+Vor`) | `VB` (`Vor+But`) | `BV` (`But+Vor`) | `BB` (`But+But`) | `Name` 主効果 | `SMILES` 主効果 | 交互作用 | `SMILES` 相対寄与率 |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **6 セル合算（現行レポート）** | `SignAcc@50` | `0.907` | `0.617` | `0.897` | `0.613` | `+0.007` | `+0.287` | `+0.007` | `97.7%` |
| `GSE200309` 単独（iPSC 腸上皮, 3 セル） | `SignAcc@50` | `0.887` | `0.647` | `0.867` | `0.633` | `+0.017` | **`+0.237`** | `+0.007` | **`93.4%`** |
| `Caco2_16h` 単独（Caco-2, 3 セル） | `SignAcc@50` | `0.927` | `0.587` | `0.927` | `0.593` | `-0.003` | **`+0.337`** | `+0.007` | **`99.0%`** |
| `Mode A` 単独（2 コホート `split_0`） | `SignAcc@50` | `0.900` | `0.590` | `0.890` | `0.670` | `-0.035` | **`+0.265`** | `+0.090` | **`88.3%`** |
| `Mode B Tahoe` 単独（2 コホート×2 split） | `SignAcc@50` | `0.910` | `0.630` | `0.900` | `0.585` | `+0.028` | **`+0.298`** | `-0.035` | **`91.5%`** |
| **6 セル合算（現行レポート）** | `W-Spearman` | `+0.677` | `+0.214` | `+0.684` | `+0.193` | `+0.007` | `+0.477` | `-0.029` | `98.6%` |
| `GSE200309` 単独（3 セル） | `W-Spearman` | `+0.679` | `+0.265` | `+0.678` | `+0.196` | `+0.035` | **`+0.449`** | `-0.068` | **`92.8%`** |
| `Caco2_16h` 単独（3 セル） | `W-Spearman` | `+0.674` | `+0.164` | `+0.690` | `+0.190` | `-0.021` | **`+0.505`** | `+0.011` | **`95.9%`** |
| **6 セル合算（現行レポート）** | `Pathway NES r` | `+0.403` | `-0.021` | `+0.191` | `+0.041` | `+0.075` | `+0.287` | **`+0.275`** | `79.2%` *(※交互作用大)* |

**【摘発された 3 つの実験・統計上の注意点】**
1. **単一データセット偏りはないが、「98–99%」は逆符号ノイズ相殺を含む：** 全 6/6 セルで例外なく `VV > VB`（差 `+0.24〜+0.40` in `SA@50`, `+0.42〜+0.55` in `W-r`）かつ `BV > BB` が成立しており、単一コホートへの引きずりは一切ない。ただし、合算値の `97.7%–98.6%` は `GSE200309` の微小正効果（`Name = +0.035`）と `Caco-2` の微小負効果（`Name = -0.021`）が平均で相殺された結果であるため、本文では **「各コホート個別でも主効果の `93–99%`（Mode A 単独 `SA@50` で `88%`）を SMILES が占め、全 6/6 セルで一貫して方向が再現」** と幅を持たせて記述すべきである。また `Pathway NES r` では交互作用項（`+0.275`）が大きく、`BV` と `VV` のコンセンサス遺伝子重複も `Jaccard = 0.522`（`1.0` ではない）であることから、「主指標（上位 DEG 方向・順位相関）は SMILES が支配するが、下流経路プロファイルの細部には薬剤名との協調項も残る」と正確に書くこと。
2. **擬似反復の厳禁：** 6 セルは **独立生物学的実験コントラストとしては `n = 2`（`GSE200309` と `Caco-2`）** であり、残りは同一データセット内の Split-Control 分割と校正モードである。よって `n=6` を自由度 5 の独立標本とみなした `t` 検定や置換 `p` 値を算出・主張することは**厳禁**とし、コホート別効果量と `6/6` セル完全一致の記述統計として報告すること。
3. **【新規摘発】`BB` セルの濃度非対称（`5–10 mM` vs `5 uM`）：** [eval_pivot_b.py](file://./src/evaluation/eval_pivot_b.py#L41-L60) の 2×2 表において、`VV`, `VB`, `BV` の 3 セルはすべて `Concentration: 5 uM` であるのに対し、**`BB` セルのみプロンプト節約のため Gate 1 の `target`（Caco-2 `5000 uM`、`GSE200309` `10000 uM`）を流用している**。結論自体は濃度厳密一致の単因子比較（`5 uM` 固定での `VV [+0.677] vs BV [+0.684]` および `VV [+0.677] vs VB [+0.214]`、ならびに `5000 uM` での `Vorinostat 5000 uM [+0.690] vs Butyrate 5–10 mM [+0.193]`）でも 100% 成立するため、この `BB` 再利用仕様は隠さず脚注・Methods に明記すること。

### 2-2. `Vorinostat 5000 uM` と `Entinostat 1 uM vs 5 uM` の整合性監査

- **「濃度トークン交絡の完全否定／モデルは濃度に非感受性」と書くのは誤りであり、`Entinostat` 結果と矛盾する。**
- 一次データの事実：
  - **`Entinostat` (`1 uM` vs `5 uM`, HCT116 24h):** 細胞内 $EC_{50}$（`~0.5–2 µM`）を跨ぐ遷移領域にあるため、プロンプトを `5 uM` から実測一致 `1 uM` に下げるとコンセンサス重複は **`Jaccard = 0.195`（Mode A）／`0.245`（Mode B）** まで変化し、`split_0 Mode B` では `Source` 上位 200 遺伝子の `DN` 比率が `0.21 -> 0.83` へ急増、`W-Spearman` は `0.570 -> 0.518`（Mode A `0.517 -> 0.478`）と緩やかに低下しつつも Tier 1 優位を維持する一方、**`Pathway NES r` は `+0.386 -> -0.105`（Mode A `+0.290 -> -0.107`）と正から負へ反転** している（[pivot_b_4c_entinostat_conc_check.csv](file://data/gate1_processed/eval_tables/pivot_b/pivot_b_4c_entinostat_conc_check.csv#L1-L3)）。
  - **`Vorinostat` (`5 uM` vs `5000 uM`):** `5 uM` の時点でナノモル $IC_{50}$ の 50 倍以上の飽和プラトーにあるため、`5000 uM` にしても上位遺伝子の方向精度は飽和維持（`SA@50 = 0.907 -> 0.897`, `W-r = 0.677 -> 0.690`, `Jaccard = 0.537`）される（ただしここでも **`Pathway NES r` は `+0.403 -> +0.143` に低下** している）。
- **正しい記述方針：** ① モデルは既学習薬の遷移濃度域（`Entinostat 1 uM vs 5 uM`）では明確な用量トークン感受性を示す；② `Vorinostat 5000 uM` 対照が棄却したのは「`"5000 uM"` というミリモル表記トークン自体がプロンプト解釈を破壊して酪酸を失敗させた」というアーティファクト仮説に限定される；③ `Entinostat 1 uM` で主指標（`SA@50`, `W-r`）は頑健だが `Pathway NES r` が悪化する事実を隠さず記載すること。

### 2-3. 非正規 SMILES `O=C(O)CCC` 崩壊（`Jaccard = 0.038`）の限定表記ルール

- `CCCC(=O)O` と化学的に完全同一な `O=C(O)CCC` の間でコンセンサス遺伝子集合が **`Jaccard = 0.038`**（`GSE200309`: `0.009–0.027`, `Caco-2`: `0.046–0.086`）まで乖離した事実は、「BPE 文字列トークン化が**未見（Out-of-Distribution）分子に対して SMILES 順列不変性（permutation invariance）を持たない**」ことの直接証明である。
- **必須の限定表記（Caveat）：** 本診断では **既学習陽性対照（`Vorinostat` 等）の非正規 SMILES アブレーションを実施していない**（なお L1000 原表の `ONC(=O)CCCCCCC(=O)Nc1ccccc1` に対し Gate 1 は RDKit 正準形 `O=C(CCCCCCC(=O)Nc1ccccc1)NO` で高精度を得ているが、これは `CellGemma` 学習前処理が RDKit 正準化を採用していたためと整合する）。したがって、「既学習薬でも非正規 SMILES で崩壊するかどうかは未検証であり、本知見は未見 SMILES 入力時のトークン化脆弱性として報告する」と明確にスコープを限定すること。

---

## 論点 3：評価指標修正（AUPRC リーク修正・Vocab AUROC・Fisher OR）のコード再監査

[eval_gate1.py](file://./src/evaluation/eval_gate1.py#L264-L455) および [eval_pivot_b.py](file://./src/evaluation/eval_pivot_b.py#L126-L231) を数理・実装の両面から直接監査し、`pytest` 全 60 件の通過を確認した。

| 監査対象 | 判定 | コード検算結果と論文記載上の必須留意点 |
|---|---|---|
| **1. 解析的タイ平均 AUPRC (`_binary_auroc_auprc`, L285–311)** | **`PASS`（完全健全）** | McSherry & Najork (2008) の厳密期待値式 $\mathbb{E}[\text{TP}_{<k} \mid \text{pos at } k] = p_{\text{prev}} + (k-1)\frac{p_g - 1}{m_g - 1}$ と完全一致し、`deg_df` の `padj` ソート順にビット単位で不変（リーク完全解消）。 |
| **2. Top-K Fisher 濃縮 (`_top_set_enrichment`, L314–352)** | **`PASS`（健全・要注記）** | 2×2 分割表・片側正確検定・ゼロセル時のみの Haldane–Anscombe `+0.5` 補正ともに正確。**ただし下記「符号非考慮（Unsigned）」の性質に要注意。** |
| **3. `Prec@50` / `Fisher OR@50` / `Vocab AUROC` の符号非考慮性（L382, L399）** | **`WARN`（解釈罠あり）** | `compute_de_recovery_metrics` は予測の符号（`+` vs `-`）を無視し、「変動したかどうか（`|score|` vs `padj<0.05 & |LFC|>=0.5`）」のみを評価する。そのため、**符号が真逆に大外れしている `HCT116_6h_acetate`（`SignAcc@50 = 0.127`, `W-r = -0.661`）で `Fisher OR@50 = 2.76`、`acetate_10mM`（正解 DEG わずか ~60 個が高発現遺伝子に集中）で `Vocab AUROC = 0.692–0.711`（`baseline_mean_rank` 単体で `0.831`！）となり、Tier 1 `Entinostat`（`0.538`）より見かけ上高くなる**。本文・図表キャプションで「これらは符号非考慮の変動遺伝子濃縮度であり、高発現バイアスの影響を受けるため、必ず方向指標（`SignAcc@50`, `W-Spearman`）と対で解釈する」と明記すること。 |
| **4. `de_auroc_expressed_vocab` の分母非対称（L422）** | **`WARN`（軽微・方法論注記）** | `vocab_set = (candidate_genes \| active_set) & gt_set` により、各アームが予測したプロンプト外遺伝子（`active_set`）が分母に和集合追加されるため、`Target`（約 1,060〜1,140 遺伝子）と `baseline_var_rank`（1,000 個の分散上位遺伝子が加算され約 1,500+ 遺伝子）で母集団サイズが完全同一ではない。また正解 DEG 基底率が 40–50% に達する条件（`Entinostat`, `Caco-2`）では、約 1,060 語彙中 ~180 遺伝子しか非ゼロスコアを持たないため `Vocab AUROC` も `~0.54–0.61` に頭打ちする。主結論には `SignAcc@50` と `W-Spearman` を据えること。 |
| **5. `baseline_var_rank` の 16/21 コントラスト縮退（[per_contrast_metrics.csv](file://data/gate1_processed/eval_tables/per_contrast_metrics.csv#L2-L30)）** | **`WARN`（Methods 明記必須）** | 対照群 $n=3$ のデータセット（`1 vs 2` Split-Control で入力対照 `|C_in| = 1` となる **21 コントラスト中 16 件**）では単一サンプルの遺伝子間分散が定義不能なため、`gate1_pipeline.py` が自動的に `baseline_mean_rank` へフォールバックし、CSV 上で両ベースラインが小数第 16 位まで完全一致している（真に独立な分散ランクが計算されているのは `|C_in| >= 2` の `GSE198478` と `GSE312490` 計 5 件）。これを説明なしに別々のベースラインとして全 21 件比較表に載せると査読者に疑問視されるため、Methods に必ず明記すること。 |
| **6. 凍結済み `gate1_pipeline.py` / `metabolites.yaml` メタデータ** | **`INFO`** | Gate 1 推論 JSONL 再生成を避ける設計のため、`gate1_pipeline.py` L736（`Entinostat 5 uM`）および `metabolites.yaml`（`isoallolca`, `udca` の Tier 2 未分離）は凍結当時のままであり、Step B1/B2 で追加された `eval_gate1.py` 層別化および `4c`（`1 uM` 検証）で事後補正されている。公開リポジトリの README にこの監査履歴を明記しておけば問題ない。 |

---

## 論点 4：確信的ハルシネーション（`Kendall's W = 0.751`）と 24h ストレスプライアの厳密性

### 4-1. 「未見 SMILES 置換が `Kendall's W` を +0.125 因果的に引き上げる」は棄却・修正せよ

`pivot_b_per_split_metrics.csv` の全 6 セルを個別確認した結果、**この強い因果表現は維持できない（`Caco-2` 固有現象の過大一般化である）**：

- **`Caco-2 16h`（3 セル）：** `VV` (`0.572, 0.552, 0.611`；平均 `0.578`) $\rightarrow$ `VB` (`0.798, 0.836, 0.811`；平均 `0.815`) と全 3 セルで **`+0.200〜+0.284` 急上昇**（`SMILES 主効果 = -0.243`）。
- **`GSE200309` iPSC 腸上皮（3 セル）：** `VV` (`0.669, 0.688, 0.661`；平均 **`0.673`**) vs `VB` (`0.717, 0.653, 0.690`；平均 **`0.686`**)、`BB` (`0.662, 0.636, 0.662`；平均 **`0.653`**) であり、**`SMILES 主効果 = -0.007`（実質ゼロ）**、しかも `split_0 Mode B` では **`VV (0.688) > VB (0.653) > BB (0.636)` と逆転** している！
- さらに同じ 6 セルにおける他の未見 SMILES を見ると、非正規酪酸 `O=C(O)CCC` は **`W = 0.495`**、Zero-Shot `Valeric acid` は **`W = 0.540`**（`GSE200309` では `0.408–0.553`）、`Random Decoy` は `GSE200309` で **`W = 0.365–0.564`** と低く、逆に既学習で高精度の `Panobinostat`（`W = 0.708`）・`Belinostat`（`W = 0.688`）は高い `W` を示す。

### 4-2. トークン検視で裏付けられた真のメカニズム：「反復一致度の無校正性（Uncalibrated Consensus）」と「`Source:` 依存プライア縮退（Prior Collapse）」

推論トークン集合を直接解析した結果、現象の本質は以下の **2 段階のプライア縮退（Prior Collapse）** として記述する方が遥かに正確かつ査読に強い：

1. **リボソーム高発現細胞文脈（`Caco-2`, `HCT116`）における低エントロピー・アトラクタ縮退：**
   - `Caco-2`（`mode_b_tahoe, split_0`）では、`Butyrate` (`W=0.834`)、`Sodium butyrate` (`W=0.821`)、`VorName+ButSMILES` (`W=0.836`)、`Valproic acid` (`W=0.779`)、`Valerate` (`W=0.765`)、`Random Decoy` (`W=0.673`) のいずれを入力しても、**予測 `DN` コンセンサス遺伝子の `61%〜74%` が入力 `Source:` 上位 200 個の高発現ハウスキーピング・リボソーム遺伝子（`-RPS3, -GAPDH, -RPL7A, -EEF1A1, -EPCAM`）からの機械的引き算** で占められる（対して `Vorinostat` では `26%` に留まり `-SLC2A3, -SERPINH1` 等の特異的応答を出力）。この強力な `Source:` アトラクタが 5 シードすべてを同一の ~240 遺伝子へ貼り付かせるため、`Caco-2` では `Kendall's W > 0.80` という見かけの高一致度が生じる。
2. **脂肪族カルボン酸サブ構造（`CCCC(=O)O` / `CCCC(CCC)C(=O)O`）の共有デフォルト出力：**
   - `GSE200309` 内でのコンセンサス重複を見ると、既学習だが無シグナルだった `Valproic acid` と Zero-Shot `Butyrate`・`Sodium butyrate` は互いに **`Jaccard = 0.38–0.52`** で重なる同一のリボソーム抑制テンプレート（`-EEF1A1, -RPS2, -RPL4, -RPLP0`）へ収束しており、異細胞種間（`GSE200309` vs `Caco-2`）でも `Butyrate` の自己重複（`Jaccard = 0.387`）は `Vorinostat`（`0.156`、細胞文脈適応的）の 2.5 倍高い。
3. **論文で主張すべき厳密命題：**
   - 「未見 SMILES が常に `W` を上げる」とは書かない。代わりに、**「`R=5` シード間一致度（`Kendall's W`, `Jaccard`）は予測精度と完全に無相関〜逆相関であり（Gate 1 Tier 3 平均 `W = 0.632–0.640`［11〜14/16 条件で Tier 1 `Entinostat` を上回る］かつ `Entinostat 1 uM` は `W = 0.482–0.496` で `W-r = +0.518` を達成する一方、`Caco-2 Butyrate` は `W = 0.818` で外す）、確率的サンプリング合意は『`Source:` 上位リボソーム遺伝子群への決定論的プライア縮退（Confident Prior Collapse）』を不確実性として検知できない」** と結論づける。

### 4-3. `GSE123553` 初代大腸オルガノイド経時データとの接続における厳密性チェック

- **【要注意トラップ】** [GSE123553_ORGANOID_AUDIT.md](file://./docs/GSE123553_ORGANOID_AUDIT.md#L85-L96) の実測値では、初代オルガノイド `5 mM` 酪酸において `24h` と無相関なのは **`1h` 超急性期（`EpOCs` `r = +0.003`, `Top-200 SignAcc = 0.390`）** であり、**`6h` 時点の酪酸応答はすでに `24h` と強く順相関（`r = +0.616〜+0.652`, `Top-200 SignAcc = 0.940–0.975`）** して `H1-0`（$t = +20.4 / +33.4$）や `CDKN1A`（$t = +10.3 / +13.5$）が強く上昇している。
- したがって、「6h 酪酸と 24h 酪酸が生物学的に逆方向だから 6h で `-0.661` になった」と書いてはならない！
- **正確な事実関係：** ① Gate 1 で `W-r = -0.661` の極端な逆転を示したのは HDAC 阻害能を持たずアセチル CoA 代謝基質として翻訳・ミトコンドリア遺伝子を一過性亢進させる **`6h 酢酸`（`HCT116_6h_acetate`）** であり、モデルの「24h リボソーム低下プライア」と真っ向衝突したためである（6h 酪酸・プロピオン酸でも実測ではリボソーム群がまだ 24h ほど低下していないため `-0.161 / -0.361` の負相関となる一方、`Vorinostat` は `+H1-0 / +CDKN1A / -MYC` を正しく当てるため同 6h 実測に対して `+0.480 / +0.497` を達成する）；② `GSE123553` 初代ヒト大腸オルガノイド（健常 4 ドナー、未分化 `EpOCs`・分化 `d-EpOCs`）の役割は、**非がん初代ヒト腸上皮においても `3h–24h` 酪酸応答の核（`+H1-0`, `+CDKN1A`, `-MYC`, `-CCND1`, 24h 特異的 `-SLC16A1`）が Gate 1 RNA-seq ベンチマークと上位 DEG 符号一致率 `80–96%` で普遍的に保存されており、`CellGemma` が 24h 酪酸で出力した `-H1-0`（減少 1 位）ががん株特有のノイズではなくヒト大腸上皮の保存された基本応答に対する真逆の誤予測であることを証明する点** にある。

---

## 論点 5：論文 4 本柱の「確定的事実（Safe Claims）」vs「必須限定・禁止表現（Required Caveats）」一覧と 0-CU 補強提案

### 5-1. 4 本柱別の主張許容境界マトリクス

| 論文の柱 | そのまま強く主張してよい確定的事実（Safe Claims） | 表現を弱める／Limitation・Methods に明記すべき必須限定（Required Caveats & Forbidden Overclaims） |
|---|---|---|
| **柱①：3 階層リーク認識型ベンチマークでの Strict Zero-Shot 崩壊** | ・公開 6 RNA-seq コホート・21 コントラスト（58 Split-Control 分割、`C_in ∩ C_eval = ∅`、`2,060` 推論）において、Tier 3 Strict Zero-Shot 微生物代謝産物（`n=16`：酪酸・プロピオン酸・酢酸・ILA・ウロリチン A）は全 4 校正モードで `SignAcc@50 = 0.468–0.472`、`W-Spearman = -0.024〜-0.040` とランダム水準以下に崩壊した。<br>・コホート横断の対応置換検定で Tier 3 は `Random SMILES`（`p = 0.20–0.80`）およびパラメータゼロ静的 `Mean Global`（`p = 0.61–0.92`、Tahoe 平均 `0.536 > 0.470`）を一切上回れず、**全対照ベースラインを同時に上回れたコントラストは `0/16` 件** であった。<br>・20 代謝産物の訓練重複監査で「既学習 7 種」のうち `isoalloLCA` と `UDCA` は 14 文字骨格接続のみ一致する立体異性体罠（Tier 2）であり、二次胆汁酸混合実測（`GSE198478`）も `W-r = +0.148–0.153`（非有意）で `Random SMILES` に敗北した。 | ・**【禁止】**「`Random SMILES` および `Mean Global` の両方に個別 16/16 件すべてで負けた」と書いてはならない（`Random SMILES` 単独には 8/16 敗、`Mean Global` 単独には 10/16 敗；16/16 全敗なのは「固定 `Vorinostat` を含む対照群すべてを上回れた件数が `0/16`」）。<br>・**【必須明記】** 21 実測コントラストの内訳は **「ヒト腸上皮／オルガノイド 5 コホート 19 件 ＋ 補助腸–肝 MPS 肝組織 `GSE135428` 2 件」** と正確に記載し、全 21 件を腸オルガノイドと呼ばないこと。<br>・**【必須明記】** 実測 RNA-seq ベンチマークにおいて単独の `tier2_stereoisomer_neighbor` コントラストは **`n = 0`**（`UDCA` は `LCA+DCA+UDCA` 混合 `combinatorial` 内での評価、`isoalloLCA` は公開実測 RNA-seq 不在）であり、`tier1_exact_in_dist` 単独実測は合成陽性対照 `Entinostat`（`n = 1`）であることを隠さず明記する。<br>・`max_new_tokens=512` 打ち切り（最大 256 トークン）で評価しており、`2048` トークン長鎖感度は未実施である点を Methods に記す。 |
| **柱②：表現–機序乖離（Vorinostat 10 戦 10 勝パラドックス）** | ・酪酸 7 条件・プロピオン酸 3 条件の **全 10/10 コントラスト（100%）** において、当該 SCFA 本人 SMILES（酪酸 Mode B 平均 `SA@50 = 0.524, W-r = +0.059`；プロピオン酸 `0.460, -0.075`）よりも、既学習 HDACi `Vorinostat` 固定プロンプト（酪酸平均 **`SA@50 = 0.754, W-r = +0.501`**；プロピオン酸 **`0.656, +0.355`**；`GSE200309__butyrate_10mM` で `0.887/+0.678`、`Caco2_16h` で `0.920/+0.667`）が実測 SCFA DEG に圧勝した（Tier 3 全 16 件でも `p_two_sided = 0.0018–0.0032`）。<br>・これは、モデル重み内部に「ヒト腸上皮のクラス I HDAC 阻害転写プログラム」が保持されているにもかかわらず、未見の脂肪族カルボン酸 SMILES からその機構を起動できない **表現–機序乖離（Representation-to-Mechanism Decoupling）** の直接証拠である。 | ・**【禁止】**「生菌投与や臨床 IBD 治療に Vorinostat が代替できる」といった臨床外挿は厳禁。あくまで in vitro 上皮自律的転写ベンチマークにおける機構プローブとして記述する。<br>・酢酸 `1 mM` や `ILA`（AhR 作動薬）では `Vorinostat` も負相関（`-0.205`, `-0.195`）となることを併記し、「`Vorinostat` が何でも当てる万能ベクトルなのではなく、**HDAC 阻害を主機序とする酪酸・プロピオン酸条件に特異的に高一致する**」という特異性の証拠として活用すること（これがさらに査読防御を強める）。 |
| **柱③：反復合意の無校正性と 24h 汎用ストレスプライア縮退** | ・Tier 3 Zero-Shot 予測の `R=5` 反復一致度（平均 `Kendall's W = 0.632–0.640`）は Tier 1 `Entinostat`（`1 uM`: `0.482–0.496`, `5 uM`: `0.546–0.613`）より高く、複数シード合意フィルタでは OOD 破綻を検知できない。<br>・失敗したカルボン酸入力時、モデル（特に `Caco-2` / `HCT116`）は `Source:` 最上位のリボソーム・解糖系遺伝子群を機械的に `-GENE` 出力する汎用ストレスプライアへ縮退するため、`6h 酢酸` 急性代謝応答と強逆転（`W-r = -0.661`）し、24h 酪酸でも見かけの正相関（`+0.248`）の裏で主要ヒストン標的 `-H1-0` を真逆予測する。<br>・`GSE123553` 初代ヒト大腸オルガノイド（4 ドナー、`1h/3h/6h/24h`）により、非がん初代上皮でも `+H1-0 / +CDKN1A / -MYC` 応答が Gate 1 RNA-seq と `80–96%` 一致することが裏付けられた。 | ・**【禁止】**「未見 SMILES への置換が普遍的に `Kendall's W` を +0.125 上昇させる」という主張は撤回し、`Caco-2`（`-0.243`）と `GSE200309`（`-0.007`）の細胞文脈差および `Source:` 上位遺伝子依存の **Prior Collapse** として正確に記述する。<br>・**【禁止】**「`GSE123553` でも 6h 酪酸が 24h と逆転していた」と誤記しないこと（`GSE123553` で 24h と無相関なのは `1h`［`r=0.003`］であり、`6h` 酪酸はすでに `r=0.62–0.65` で 24h と整合）。 |
| **柱④：450 プロンプト因果切り分け診断（2×2 スワップ・HTS 効力境界・濃度監査）** | ・`Drug name` vs `Drug SMILES` 2×2 スワップにより、上位 DEG 方向・順位相関における `Vorinostat` 起動は両コホートとも `>92%`（個別 `92.8%–99.0%`、6 セル合算 `98–99%`、6/6 セル完全一致）が `Drug SMILES` トークン列に起因し、`Drug name: Vorinostat` 単独（`+ Random SMILES`）では起動不能（`SA@50 = 0.530, W-r = +0.079`）であることが実証された。<br>・実訓練 4 コーパス照合ラダーにより、サブ µM 効力 HDACi（`Panobinostat`, `Belinostat`, `Vorinostat`, `Trichostatin A`、および HCT116 での `Entinostat`：`W-r = +0.518〜+0.730`）と、`≤10 µM` 訓練天井下で不活性な mM カルボン酸 HDACi／遅効性ベンズアミド／未学習 SCFA（`Valproic acid` `+0.177`, `Phenylbutyrate` `+0.056`, `Tacedinaline` `-0.011`, `Butyrate` `+0.193`, `Valerate` `+0.017`）の鋭い境界が特定された。 | ・**【禁止】**「ファーマコフォア断崖（ヒドロキサム酸のみ成功）」と単純化せず、**「化合物個別トークン記憶 × マイクロモル HTS 訓練天井（`≤10 µM`）における効力ギャップ」** として記述する（`Entinostat` vs `Tacedinaline` の細胞系差も注記）。<br>・**【必須明記】** ① 2×2 の `n=6` は 2 生物学的コントラスト由来のため擬似反復 `p` 値を使わない；② `BB` セルは Gate 1（`5–10 mM`）再利用である；③ `Sodium Phenylbutyrate` プロンプトは塩名＋遊離酸 SMILES である；④ 非正規 SMILES `O=C(O)CCC` は未見分子のみで検証しており既学習薬の非正規 SMILES 耐性は未検証；⑤ `Entinostat 1 uM` では `SA@50 (0.767–0.787)` / `W-r (+0.478–0.518)` は維持されるが `Pathway NES r (-0.107/-0.105)` は `5 uM` より低下し、`CellGemma` 自体は遷移濃度域で用量感受性を持つ。 |

### 5-2. 査読防御を盤石にする「0 CU ローカル追加解析（2 点のみ・所要 1〜2h）」の提案

現データ（`2,510` 推論＋`GSE123553`）だけで投稿水準に達しているが、図表スクリプトを書く直前に **GPU 消費 `0 CU` のローカル集計 CSV を 2 枚だけ出力** しておくことで、上記 Reviewer 2 の攻撃軸を **定量グラフで先制粉砕** できる：

1. **Local Addon 1（`pivot_b_4b_potency_tanimoto_audit.csv` — 0 CU / 約 30 分）：**
   - ラダー 11 アーム＋`Entinostat (1 uM / 5 uM)` の計 12 化合物について、① 4 訓練コーパス収録フラグ（`Tahoe`, `L1000 Touchstone`, `L1000 GSE70138`, `SciPlex 3` ハッシュウェル数・最大訓練濃度 `10 µM`）、② 文献既報のクラス I HDAC 代表 $\text{pIC}_{50}$（または `Active at ≤10 µM` 二値分類）、③ RDKit ECFP4 Tanimoto 類似度（対 `Vorinostat` および対 `Tahoe` 最近傍化合物）を 1 テーブルに統合し、**「`W-Spearman` は 2D 構造類似度とは無相関（`ρ = -0.08`）だが、`≤10 µM` 訓練濃度域での薬理活性有無（既学習 × $IC_{50} < 1\text{ }\mu\text{M}$）で完全分離される」** ことを Figure 4 の散布図／パネルとして直接描画可能にする。
2. **Local Addon 2（`pivot_b_stratified_2x2_and_prior_collapse.csv` — 0 CU / 約 30 分）：**
   - `pivot_b_per_split_metrics.csv` および推論 JSONL から、① コホート別（`GSE200309` vs `Caco-2`）・モード別（`Mode A` vs `Mode B`）の 2×2 主効果分解表、および ② 各アームの予測 `DN` 遺伝子に占める `Source:` 上位 200 高発現遺伝子の割合（Prior Collapse Index）と化合物間 Jaccard 行列を CSV 出力し、Figure 3 のパネル裏付けデータとして凍結する。

---

## 論点 6：最終判定と論文 Figure 1–4 確定構成案

### 6-1. 最終ゲート判定：**`MINOR-LOCAL-ADDON-FIRST`**

- **GPU 追加推論：** **`0` プロンプト（`0.00 CU`）— これ以上の Colab GPU 実行は一切不要であり、禁止する。**
- **アクション順序：** 上記 **Section 5-2 の 0-CU ローカル補助集計 CSV 2 枚（計 1〜2 時間）** を出力した直後に、承認待ちなしでそのまま **出版品質 Figure 1–4 作成および論文ドラフト執筆へ直進** することを承認する。

### 6-2. 採用すべき論文タイトルと Figure 1–4 確定構成案

- **推奨最終タイトル案（論点 1 の発見を反映しさらに強化）：**
  > *Representation-to-Mechanism Decoupling in Single-Cell Perturbation Foundation Models: A Leakage-Aware Diagnostic Benchmark of Gut Microbial Metabolites*
  > （副題／要旨核：*Compound-lookup memorization bounded by the micromolar high-throughput screening potency ceiling prevents zero-shot generalization to millimolar host–microbial metabolites*）

- **Figure 1 — Leakage-Aware Split-Control Benchmark Architecture & Strict Zero-Shot Collapse (柱①)**
  - **Panel A:** 3 階層リーク認識型ベンチマーク設計図（4 訓練コーパス `Tahoe-100M / EmeraldBay / L1000 / SciPlex 3` の SMILES・InChIKey・親骨格照合による 20 腸内代謝産物の Tier 1 / Tier 2［立体異性体罠 `isoalloLCA, UDCA`］/ Tier 3 分類 ＋ 偽相関を排除する排他 Split-Control $C_{\text{in}} \cap C_{\text{eval}} = \emptyset$ プロトコル）。
  - **Panel B:** 全 21 コントラスト（腸上皮 19 件＋補助肝 MPS 2 件を視覚的に区別）における Tier 1 `Entinostat`（`1 uM` および `5 uM` 併記）vs Combinatorial vs Tier 3 Strict Zero-Shot（`n=16`）の `SignAcc@50` および `W-Spearman` 分布（Mode A & Mode B 4 モード比較）。
  - **Panel C:** Tier 3 における対ベースライン直接比較（`Target` vs `Random SMILES`, `Cell-Context-Null`, パラメータゼロ静的 `Mean Global`）— コホート平均でランダム期待値（`0.50` / `0.00`）を超えず、全ベースライン同時勝利が `0/16` 件であることを明示。

- **Figure 2 — Representation-to-Mechanism Decoupling (`Vorinostat` 10/10 Paradox) & Primary Organoid Temporal Grounding (柱②・柱③前半)**
  - **Panel A:** 酪酸 7 条件・プロピオン酸 3 条件・酢酸 3 条件・UroA/ILA 3 条件の計 16 Tier 3 コントラストにおける **`Target (Metabolite SMILES)` vs `Vorinostat Positive Control` ペアスロープ／ダンベルプロット**（酪酸・プロピオン酸 **10/10 全勝** と、非 HDACi である酢酸 1 mM・ILA での非作動の対比＝機構特異性の証明）。
  - **Panel B:** 代表腸上皮コントラスト（`GSE200309` iPSC 腸上皮、`Caco-2 16h`、`HCT116 24h`）における古典的 HDACi／腸上皮センチネル遺伝子（`H1-0`, `CDKN1A`, `DHRS2`, `MYC`, `CCND1`, `MKI67`）の実測 `stat` vs `Vorinostat` 予測 vs `Butyrate` 予測（`-H1-0` 真逆予測の可視化）。
  - **Panel C:** `GSE123553` ヒト初代大腸オルガノイド（4 ドナー、`EpOCs` vs `d-EpOCs`、`1h -> 3h -> 6h -> 24h`）における経時モジュール動態（`1h` 即時応答と `3h–24h` 保存 HDACi 波の分離、および Gate 1 RNA-seq 実測との上位 DEG 符号一致率 `80–96%` ヒートマップ）＋ `6h 酢酸` 急性代謝応答に対する 24h リボソーム抑制プライア衝突（`W-r = -0.661`）の機構図解。

- **Figure 3 — Causal 2×2 Lexical-vs-Structural Dissection & Uncalibrated Prior Collapse (柱④前半・柱③後半)**
  - **Panel A:** `Drug name:` × `Drug SMILES:` 2×2 クロススワップ＋純語彙（`Vorinostat名 + Random SMILES`）・純構造（`Unknown名 + Vorinostat SMILES`）・高濃度統制（`Vorinostat 5000 uM`）・塩形／非正規 SMILES（`O=C(O)CCC`, `Jaccard = 0.038`）の **コホート別（`GSE200309` / `Caco-2` 個別ドット＋平均）パフォーマンス＆対 `Vorinostat`/`Butyrate` コンセンサス Jaccard マトリクス**。
  - **Panel B:** 全コントラスト横断での **`Kendall's W`（`R=5` シード間一致度）vs `W-Spearman`（実測精度）散布図**（高精度な `Entinostat 1 uM`［`W=0.48`］より大外れの Tier 3 / `Caco-2 Butyrate`［`W=0.82`］の方が合意度が高い「反復合意のミスキャリブレーション」を可視化）。
  - **Panel C:** **Prior Collapse 定量指標**（予測 `DN` 遺伝子に占める `Source:` 上位 200 リボソーム・ハウスキーピング遺伝子の比率：`Vorinostat` `~20–26%` vs 失敗カルボン酸／乱数 SMILES `61–74%` in `Caco-2`）。

- **Figure 4 — The Micromolar HTS Potency Ceiling Explains the In-Distribution HDACi Boundary (柱④後半・論点 1 の決定的証明)**
  - **Panel A:** 構造・効力境界ラダー 12 アーム（`Panobinostat`, `Belinostat`, `Vorinostat`, `Trichostatin A`, `Entinostat [1 & 5 uM]`, `Butyric acid`, `Valproic acid`, `Sodium butyrate`, `Sodium Phenylbutyrate`, `Random Decoy`, `Valeric acid`, `Tacedinaline`）のコホート別 `W-Spearman` & `SignAcc@50` ランキング（収録コーパス `Tahoe / L1000 / SciPlex` アイコン併記）。
  - **Panel B:** **対 `Vorinostat` 2D 構造類似度（ECFP4 Tanimoto）vs 実測 `W-Spearman` 散布図**（`ρ = -0.08`；構造最近傍の `Phenylbutyrate [0.333]` と `Tacedinaline [0.255]` が崩壊し、`Trichostatin A [0.161]` と `Panobinostat [0.190]` が成功する「2D 類似度非依存性」の証明）。
  - **Panel C:** **訓練コーパスのスクリーニング濃度上限（`Tahoe ≤5 µM`, `SciPlex ≤10 µM`, `L1000 ≤10 µM` シェード領域）vs 各化合物のクラス I HDAC 有効濃度域（$IC_{50} / EC_{50}$：nM〜サブ µM 域 vs mM 域）のレジームマップ** — なぜ µM 創薬スクリーニングで学習された基盤モデルが mM 微生物代謝産物（ポストバイオティクス）やカルボン酸 HDACi で構造的に盲目となるのかを一目で納得させる概念＋定量統合図。
