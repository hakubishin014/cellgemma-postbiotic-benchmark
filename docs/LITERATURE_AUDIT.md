# Systematic Literature, Competitor & Benchmark Audit (Phase 0 / Task 0.3.5)

- **Audit Date:** 2026-12-04
- **Synthesis Model:** Gemini 4 Carbon (High) (following programmatic API retrieval on Gemini 4 Neon Medium)
- **Verification Policy:** **100% API-Verified Citations Only.** Every publication cited in this document was retrieved programmatically via `src/audit/literature_search.py` from **PubMed E-utilities**, **Europe PMC REST API** (including bioRxiv/medRxiv), and **OpenAlex API** (136 deduplicated records with verified Title, Authors, Year, Venue, PMID/DOI, and Abstract stored in external scratch JSON). Zero memory-based citations are used.

---

## 0. Programmatic Retrieval Provenance

| Audit Axis | Deduplicated Verified Records | Primary Focus |
|---|---:|---|
| **Axis 1 (`axis1_competitors_scfm`)** | 21 | `CellGemma` audits & single-cell foundation models (`Geneformer`, `scGPT`, `GEARS`, `EVA`) in IBD / gut microbial metabolites |
| **Axis 2 (`axis2_benchmarks_critiques`)** | 35 | 2024–2026 perturbation prediction benchmarks, linear/mean-shift baseline critiques, spurious correlation & leakage |
| **Axis 3 (`axis3_organoid_metabolites`)** | 41 (36 + 5 targeted PubMed) | Human intestinal organoid / colonoid / epithelial transcriptomics under butyrate, indoles, Urolithin A, bile acids & TNF-α inflammation |
| **Axis 4 (`axis4_fibrostenotic_cd_metabolites`)** | 48 (43 + 5 targeted PubMed) | Human stricturing CD single-cell/spatial/proteomic atlases & SCFA / AhR / GPBAR1 / FXR / RORγt antifibrotic mechanisms |

---

## 1. Axis 1: Direct Competitors & Single-Cell Foundation Models

### 1-1. Direct Audits & Applications of `google/cellgemma-e4b`
1. **Mane PN (2026), *Zenodo*, `DOI: 10.5281/zenodo.24750050`** — *"Modality Siloing, Linear Subspace Rescue, and Multi-Cell Immuno-Sensitizing Drug Repurposing in CellGemma"*
   - First systematic diagnostic stress-test of `google/cellgemma-e4b` (665 simulations across A549 and K562).
   - **Critical findings directly impacting our architecture:**
     - **Strong intra-modal pharmacology vs. cross-modality siloing:** Within drug-trained contexts, target pathway recovery is strong (A549 mTOR `AUROC = 0.9624`, MEK `0.8560`, CDK4/6 `0.8186`, DNMT `0.7782`), **but zero-shot unsupervised cross-modality CRISPR-knockdown-to-drug alignment collapses to chance** (`AUROC = 0.5026` Stage-1 rank / `0.5156` Stage-2 residual, `p = 0.718` in A549; `0.5169`, `p = 0.702` in K562).
     - **`mean_delta_global` Stage-2 inflation trap:** Unfiltered Stage-2 `ExpressionDecoder` outputs suffer from a `mean_delta_global` inflation artifact affecting **44% (11/25)** of naive top hits; restricting analysis to **Stage-1 active emitted tokens (`+GENE` / `-GENE`)** eliminates this artifact.
     - **Low-dose non-monotonicity & single-seed artifacts:** Only 2/10 tested drugs were monotonic across `0.05–5.0 uM` (`Wilcoxon p = 0.0137`), NR3C1 exhibited agonist–antagonist polarity blindness, and 1-seed runs produced non-replicating hits (`GPNMB` `0/10`), whereas multi-seed (`temperature = 0.7`, mean cosine `0.873`) + multi-sample consensus filtered out stochastic noise.
2. **Open Science Release (2026), *Zenodo*, `DOI: 10.5281/zenodo.24730453`** — *"A Zero-Cosine Pan-Cancer Metabolomic, Genomic, and Therapeutic Atlas..."*
   - Used `CellGemma` strictly in-domain on HepG2 CRISPR synthetic lethality (`SOAT1+ABCD1`, `ELOVL1`, `FA2H`) in oncology, not gut microbial metabolites or IBD.

### 1-2. Other Foundation Models in Perturbation & Immuno-Inflammation
3. **Fouché A et al. (2025), *bioRxiv*, `DOI: 10.1101/2025.05.02.651839`** — *"EVA: a Foundation Model Advancing Translational Drug Development in Immuno-Inflammation"*
   - Pre-trained on millions of immune/inflammatory scRNA-seq and bulk RNA-seq profiles to predict **cohort/patient clinical response to anti-TNF biologics in UC** via few-shot fine-tuning. Does not model SMILES-conditioned small-molecule or microbial metabolite perturbations.
4. **Meng F et al. (2026), *Frontiers in Immunology*, `PMID: 42305533` / `DOI: 10.3389/fimmu.2026.1859310`** — *"Multi-layered functional genomics prioritizes candidate effectors and regulatory mechanisms of ankylosing spondylitis"*
   - Applied **Geneformer V2** *genetic* in silico perturbation for post-GWAS effector gene prioritization (noting cross-trait LDSC correlation with IBD), without chemical/metabolite perturbation.
5. **Liu X et al. (2025), *bioRxiv*, `DOI: 10.1101/2025.05.11.653338`** (*"Evaluating Foundation Models for In-Silico Perturbation"*, `scISP`) & **Velez-Arce A, Caraballo J, Žitnik M (2025), *ICML / arXiv*, `DOI: 10.48550/arxiv.2505.05577`** (`PyTDC`):
   - Benchmarked `Geneformer`, `scGPT`, and `GEARS` on genetic perturbations (`scISP`, introducing Mean Reciprocal Rank `MRR` and cell-state separation) and showed that current graph/deep models fail to generalize to unseen cell types on single-cell drug-target nomination (`PyTDC`).

> **Axis 1 Audit Conclusion:** Across PubMed, Europe PMC, and OpenAlex through 2026, **zero published or preprinted studies** apply `CellGemma`, `Geneformer`, `scGPT`, `GEARS`, or `CPA` to predict **gut microbial metabolite (postbiotic) responses across human IBD cell states (UC, inflammatory CD, fibrostenotic CD)**.

---

## 2. Axis 2: Single-Cell Perturbation Benchmarks & Critiques (2024–2026)

Recent high-impact benchmarks establish rigorous standards that any credible *in silico* perturbation study must satisfy to survive peer review:

| Study (Verified PMID / DOI) | Core Critique / Finding | Mandatory Safeguard for Our Project |
|---|---|---|
| **Ahlmann-Eltze C, Huber WK, Anders S (2025)**, *Nature Methods*, `PMID: 40759747` / `DOI: 10.1038/s41592-025-02772-6` (cited=495) | Benchmarked 5 foundation models + 2 deep learning models on single/double genetic perturbations; **none outperformed deliberately simple linear baselines**. | Must benchmark `CellGemma` directly against `Mean Global`, `Random SMILES`, `Cell-Context-Null`, and a zero-parameter gene-level baseline in Gate 1. |
| **Viñas R et al. (2025)**, *Nature Biotechnology*, `PMID: 40854979` / `DOI: 10.1038/s41587-025-02777-8` (`Systema`, cited=174) | Standard metrics (`Pearson Δ` vs. control) are heavily inflated by **shared systematic variation** (generic perturbation/selection stress); models struggle to capture **perturbation-specific** directions. | Evaluate **compound-demeaned / cross-compound specificity** (verify cognate metabolite matches its own ground-truth DEGs better than non-cognate metabolites). |
| **Csendes G et al. (2025)**, *BMC Genomics*, `PMID: 40269681` / `DOI: 10.1186/s12864-025-11600-2` (cited=113) & **Wong DR et al. (2025)**, *Bioinformatics*, `PMID: 40407144` / `DOI: 10.1093/bioinformatics/btaf317` | Training-mean baselines outperform `scGPT` and `scFoundation` when perturbation-specific variance is low. | `CellGemma` already conditions on `Mean Global prediction:` and outputs **residuals (`+GENE`/`-GENE`)**; Gate 1 must prove residual ranks beat `Mean Global` (`p < 0.05`). |
| **Nicol PB, Shivakumar S, Irizarry RA (2026)**, *bioRxiv*, `PMID: 42182243` / `DOI: 10.64898/2026.05.07.723486` | Reusing the **same control cells** to construct both model input and observed ground-truth `Δ` induces **mathematical spurious correlation**, inflating uninformative models when control `n` is small. | Enforce **Control-Splitting** (`C_in` for `Source:` prompt vs. disjoint `C_eval` for ground-truth DESeq2/limma DEG calculation) in Gate 1. |
| **Zhou H et al. (2026)**, *Research Square*, `DOI: 10.21203/rs.3.rs-11119348/v1` (`Refara`) | Reallocating control reference cells reversed **10 of 28** model comparisons across 8 model families without changing weights or metrics. | Pre-specify deterministic control-replicate splits and assess sensitivity across balanced splits. |
| **Miller HE et al. (2026)**, *Nature Biotechnology*, `PMID: 42823510` / `DOI: 10.1038/s41587-026-03307-w` | Across 14 datasets and 18 metrics, raw `MSE` and uncalibrated `Pearson Δ` lose sensitivity; **positive-control baselines and calibrated DE metrics** are essential. | Include `Vorinostat` (HDACi positive control) alongside `GSE298547` (SCFAs + HDACi) to anchor positive-control ceiling sensitivity. |
| **Li L et al. (2026)**, *Science Advances*, `PMID: 42715312` / `DOI: 10.1126/sciadv.aed3414` & **Sun J et al. (2026)**, *bioRxiv*, `DOI: 10.64898/2026.07.20.739620` | Across 13 methods and 25 datasets, foundation models compress variance and struggle in cross-cell-type transfer; **DE-recovery / classification metrics** better reflect biological signal than global expression error. | Prioritize **DE recovery / rank concordance** (Sign Accuracy@K, AUROC/AUPRC of true DEGs, GSEA NES concordance) over continuous expression MSE. |
| **Lin D et al. (2026)**, *Research Square*, `DOI: 10.21203/rs.3.rs-10446347/v1` | Random drug splits retain **98.9% same-drug** and **97.4% same-scaffold** neighbors; scaffold holdouts still retain **42.7% same-mechanism** neighbors, dropping Ridge accuracy from `0.362` to `0.118` under joint cell + scaffold holdout. | Strictly stratify reporting into **In-Distribution**, **Stereoisomer/Scaffold-Neighbor**, and **True Zero-Shot** (per `docs/METABOLITE_OVERLAP_AUDIT.md`). |
| **Kendiukhov I (2026)**, *BMC Genomics*, `PMID: 42482180` / `DOI: 10.1186/s12864-026-12965-8` & **Sun B et al. (2026)**, *Genes*, `PMID: 42510856` / `DOI: 10.3390/genes17070816` | Trivial gene-level features (baseline mean, variance, dropout rate; `AUROC 0.81–0.88`) beat scFM attention edges (`0.70`) for predicting which genes are differentially expressed; analytic moment-matching (`AMM-SimWMag`) rivals `scGen`/`CPA` under LOCO. | Include a **Baseline Gene-Variance / Mean Predictor** in Gate 1 to prove `+GENE`/`-GENE` reflects compound-specific directionality rather than generic gene variability. |

*(Additional retrieved benchmarks corroborating these principles: `Radig et al. 2026, Genome Biol, PMID: 42121287` [`scArchon`]; `Schäfer et al. 2026, bioRxiv, DOI: 10.64898/2026.07.23.740433` [`scPertEval`]; `Song et al. 2026, bioRxiv, DOI: 10.64898/2026.06.13.732013` [`PertDiffBench`]).*

---

## 3. Axis 3: Human Intestinal Organoid / Epithelial × Microbial Metabolite Experimental Literature & Accessions

### 3-1. Key Mechanistic Papers Establishing Context-Dependent & Paradoxical Metabolite Responses
1. **Ferrer-Picón E et al. (2020), *Inflammatory Bowel Diseases*, `PMID: 31211831` / `DOI: 10.1093/ibd/izz119`** (Companion GEO: **`GSE123553`**)
   - Demonstrated in differentiated human colonic epithelial organoids (`d-EpOCs`) from IBD and control donors that quiescent IBD epithelium has **normal intrinsic responsiveness to butyrate**, **whereas `TNF-α` downregulates `SLC16A1` (MCT1), `ABCG2`, and `FFAR2` (GPR43)**, reducing butyrate uptake/oxidation and blunting the epithelial transcriptional response during active inflammation.
2. **Vancamelbeke M et al. (2019), *Journal of Crohn's and Colitis*, `PMID: 30919886` / `DOI: 10.1093/ecco-jcc/jjz064`**
   - In primary human colonic epithelial monolayers from UC (`n=10`) and control (`n=10`) donors, `8 mM` sodium butyrate improved barrier resistance in uninflamed monolayers **but failed to protect—and further increased `IL8` mRNA and inflammatory protein secretion—under `TNF-α + IFN-γ` co-stimulation** (targeted barrier qPCR + OLINK; no genome-wide RNA-seq deposited).
3. **Parada-Venegas D et al. (2025), *FEBS Journal*, `PMID: 41110099` / `DOI: 10.1111/febs.70289`**
   - Resolved the cell-type divergence in human IBD mucosa: in cytokine-exposed colonic organoids, butyrate restored `SLC16A1` and `IL18` but showed **limited anti-inflammatory cytokine suppression**, whereas in **monocytes/macrophages butyrate suppressed `TNF-α`, `IL-6`, `CD40`, and `CD80` by >50% via `HDAC3` inhibition** (increasing H3K9ac >5-fold, mimicking Vorinostat/SAHA, independent of `GPR109A`/`HCAR2`).
4. **Trapečar M et al. (2020), *Cell Systems*, `PMID: 32191873` / `DOI: 10.1016/j.cels.2020.02.008`** (Companion GEO: **`GSE135428`**)
   - Connected human UC gut-liver microphysiological cultures with/without circulating `CD4+` Treg/Th17 cells: **SCFAs reduced innate immune activation without T cells, but paradoxically exacerbated `CD4+` T-cell effector inflammation and barrier disruption during acute T-cell-mediated inflammation**.
5. **Grouls M et al. (2022), *Scientific Reports*, `PMID: 35977967` / `DOI: 10.1038/s41598-022-17296-8`** (Companion GEO: **`GSE200309`**)
   - Exposed human iPSC-derived intestinal epithelial layers to `1 mM` and `10 mM` **butyrate, propionate, and acetate** (24h RNA-seq), demonstrating concentration-dependent transcriptional magnitude (**butyrate > propionate > acetate**) and noting a crucial caveat: **immortalized Caco-2 cells fail to oxidize butyrate as a primary fuel source**, unlike primary/iPSC intestinal epithelium.
6. **Additional Verified Mechanistic Pillars Across Our 20-Metabolite Panel:**
   - **Hinrichsen F et al. (2021), *Cell Metabolism*, `PMID: 34847376` / `DOI: 10.1016/j.cmet.2021.11.004`:** Butyrate represses colitis-upregulated epithelial `HK2` via `HDAC8` in intestinal organoids and Caco-2 cells.
   - **Eshleman EM et al. (2024), *Immunity*, `PMID: 38295798` / `DOI: 10.1016/j.immuni.2024.01.002`:** Succinate promotes tuft-cell expansion whereas butyrate restricts stem-to-tuft differentiation via epithelial `HDAC3` in human intestinal organoids.
   - **Fellows R et al. (2018), *Nature Communications*, `PMID: 29317660` / `DOI: 10.1038/s41467-017-02651-5`:** Microbiota-derived SCFAs/butyrate inhibit class I `HDAC1/2/3` decrotonylase activity in colonic epithelium.
   - **Singh R et al. (2019), *Nature Communications*, `PMID: 30626868` / `DOI: 10.1038/s41467-018-07859-7`:** Urolithin A activates **AhR–Nrf2** signaling to upregulate epithelial tight junctions and attenuate colitis.
   - **Bansal T et al. (2010), *PNAS*, `PMID: 19966295` / `DOI: 10.1073/pnas.0906112107`** & **Teng Y et al. (2018), *Cell Host & Microbe*, `PMID: 30449315` / `DOI: 10.1016/j.chom.2018.10.001`:** Indole and `I3A` strengthen tight junctions, attenuate `TNF-α`–driven `NF-κB`/`IL-8`, and induce `AhR–IL-22` barrier protection.
   - **Fu T et al. (2019), *Cell*, `PMID: 30794774` / `DOI: 10.1016/j.cell.2019.01.036`:** `DCA` antagonizes intestinal `FXR` (`NR1H4`) in `Lgr5+` stem cells whereas FXR agonism restricts proliferation, illustrating opposing structure-activity polarity within bile acids.

### 3-2. Verified Open GEO / ArrayExpress Accession Inventory for Gate 1

| Accession | Associated Study / Model | Perturbations & Inflammation Axis | Data Format & Gate 1 Suitability |
|---|---|---|---|
| **`GSE200309`** | Grouls et al. (2022, `PMID: 35977967`) — Human iPSC intestinal epithelial layers (`n=21`) | Butyrate, Propionate, Acetate (`1 mM`, `10 mM`, 24h) vs. control | **Raw counts** (`GSE200309_TxImport.GeneLevel.counts.GEO.txt.gz`) — **Core Gate 1 SCFA dose & rank benchmark (non-cancer epithelium)** |
| **`GSE198478`** | Human colonic T84 (`n=24`, 6 replicates/arm) | Butyrate (`5 mM`), Secondary Bile Acids (`LCA+DCA+UDCA`, `50 uM`), Combination vs. control | **Raw counts** (`GSE198478_gene_id_featureCounts_copy.tsv.gz`) — **Core Gate 1 SCFA vs. Bile Acid specificity benchmark** |
| **`GSE312490`** | Primary human neonatal intestinal enteroids (`n=44`) | Urolithin A (`100 uM`) vs. `0.1%` DMSO ± dysbiotic bacterial inflammation | **Raw counts** (`GSE312490_raw_counts_all_samples.txt.gz`) — **Core Gate 1 primary organoid + inflammation benchmark** |
| **`GSE298547`** | Human Caco-2 & HCT116 (`n=87`) | Butyrate, Propionate, SCFAs (6h/24h), **HDAC & p300/CBP inhibitors** | **Raw counts** (`figS4`, `fig3`, `fig4` `.csv.gz`) — **Core Gate 1 HDACi positive-control calibration** *(note Caco-2 oxidation caveat)* |
| **`GSE135428`** | **Trapečar et al. (2020, `PMID: 32191873`) — Human UC gut-liver MPS (`n=26`)** | **SCFAs ± effector CD4+ Treg/Th17 acute inflammation** | **RPKM matrix** (`GSE135428_MPS_samples_RPKMs.txt.gz`) — **Recommended Gate 1 addition for inflammatory SCFA paradox (`limma-trend`)** |
| **`GSE123553`** | Ferrer-Picón & Salas (2020, `PMID: 31211831`) — Primary human colonic organoids (`EpOCs` & `d-EpOCs`, `n=95`) | Butyrate (`0.5 mM`, `5 mM`) across 1h, 3h, 6h, 24h | **Affymetrix CEL** (`GSE123553_RAW.tar`) — **Recommended Gate 1 stem-vs-differentiated colonoid calibration (`limma`)** |
| **`GSE228409`** | Human colonic SW480 (`n=9`) | Indole-3-lactic acid (`ILA`) + LPS inflammation | Processed/count table (`GSE228409_IHL.xls.gz`) — Secondary indole + LPS benchmark |

---

## 4. Axis 4: Fibrostenotic Crohn's Disease × Gut Microbial Metabolites

### 4-1. Human Stricturing CD Stromal & Niche Architecture (2017–2026)
1. **Clinical Failure of Anti-Inflammatory Therapy Against Strictures:**
   - **Kugathasan S et al. (2017), *Lancet*, `PMID: 28259484` / `DOI: 10.1016/s0140-6736(17)30317-3`** (`RISK` cohort, `n=913`): Early anti-TNFα therapy reduced penetrating complications (`HR = 0.30, p = 0.0296`) **but failed to reduce stricturing complications (`HR = 1.13, p = 0.76`)**; baseline ileal ECM gene upregulation predicted stricturing (`HR = 1.70`).
   - **Ta AD et al. (2021), *Inflamm Bowel Dis*, `PMID: 33452801` / `DOI: 10.1093/ibd/izaa339`:** Pediatric CD patients with baseline luminal narrowing exhibited elevated ECM/myeloid gene programs coupled with **depletion of butyrate-producing `Lachnospiraceae` / `Roseburia`** and loss of epithelial respiratory electron-transport signatures.
2. **Single-Cell, Spatial, Epigenetic & Proteomic Dissection of Strictures:**
   - **Mukherjee PK, Rieder F et al. (2023), *Gastroenterology*, `PMID: 37507073` / `DOI: 10.1053/j.gastro.2023.07.014`:** Full-thickness scRNA-seq (`409,001` cells) across non-involved, inflamed non-strictured, and strictured CD resections identified stricture-selective `CXCL14+` and `MMP/WNT5A+` fibroblasts and profibrotic `CDH11` predominantly in mucosa/submucosa.
   - **Kong L, Subramanian S, Smillie CS, Xavier RJ et al. (2025), *Nature Genetics*, `PMID: 40562913` / `DOI: 10.1038/s41588-025-02225-y`** (Open cohort **`SCP2959`**): Paired scRNA-seq and spatial transcriptomics across 61 samples mapped stricture-enriched **inflammatory fibroblasts, `IgG+` plasma cells, and `CCR7-hi CD4+` T cells** colocalized in discrete spatial modules enriched for CD genetic risk loci.
   - **Koplev S, Pohin M et al. (2026), *Nature Immunology*, `PMID: 42587037` / `DOI: 10.1038/s41590-026-02617-0`:** ~2.5M-cell spatial/scRNA/scATAC atlas of human full-thickness CD bowel revealed 18 stromal states: ulcer-resident **inflammatory fibroblasts (`IFs`, stabilized by `GLI3`, `TWIST1`, `ETV4`, `PRDM1`, `RELB`) do not spontaneously revert, yet HDAC inhibition destabilizes the IF chromatin state**, whereas **fibrotic contractile stroma occupy adjoining immune-depleted submucosal niches with a distinct open-chromatin landscape**.
   - **Alfredsson J et al. (2026), *JCI Insight*, `PMID: 41665933` / `DOI: 10.1172/jci.insight.202461`:** Microdissected stricture proteomics confirmed submucosal enrichment of **`CTHRC1`, `TNC`, `IL-16`, `TXNDC5`** and muscularis propria enrichment of **`POSTN` and mast-cell `CPA3`**.
   - **Chandra J, Mukherjee PK, Rieder F et al. (2026), *Gastroenterology*, `PMID: 42869257` / `DOI: 10.1053/j.gastro.2026.09.026`:** Human intestinal myofibroblast (`HIMF`)-derived **`TGM2` (transglutaminase 2)** drives collagen I/III/VI and fibronectin accumulation and **inflammation-independent fibrosis progression** in stricturing CD.

### 4-2. Microbial Metabolite Antifibrotic Mechanisms (Preclinical / Ex Vivo) & Unmet Gaps
- **SCFAs / Butyrate:**
  - **Jurickova I et al. (2022), *Inflamm Bowel Dis*, `PMID: 35259271` / `DOI: 10.1093/ibd/izac037`:** In CD patient iPSC-derived human intestinal organoids (`HIOs`), butyrate suppressed stricture-associated ECM transcripts, myofibroblast `ACTA2` (α-SMA), and type I collagen while remodeling epithelial mitochondrial respiration.
  - **Yang M et al. (2026), *Phytomedicine*, `PMID: 42019125` / `DOI: 10.1016/j.phymed.2026.158207`:** Endogenous/supplemented butyrate suppresses **FAK–Src–YAP mechanotransduction** to inhibit murine colonic fibroblast activation.
  - **Cavalcanti E et al. (2024), *Nutrients*, `PMID: 39683547` / `DOI: 10.3390/nu16234153`:** 12-month pilot RCT (`n=20`) of sodium butyrate + essential amino acids in stricturing CD improved skeletal muscle mass (`p = 0.02`), without mucosal/stromal transcriptomic readout.
- **Tryptophan / AhR Ligands:**
  - **Monteleone I et al. (2016), *Eur J Immunol*, `PMID: 26786786` / `DOI: 10.1002/eji.201445228`:** AhR activation (`FICZ`) in isolated human CD intestinal fibroblasts suppressed `TGF-β1`/`TNF-α`–induced `COL1A1`, `COL3A1`, and `ACTA2` via p38/ERK inhibition (`AHR`-siRNA reversible).
  - **Wu X et al. (2024), *J Agric Food Chem*, `PMID: 38809951` / `DOI: 10.1021/acs.jafc.4c00976`:** AhR activation suppresses intestinal fibrosis (`Col1`, `Fn1`) by inhibiting `miR-193a-3p–HDAC3–FASN` lipogenesis.
- **Secondary Bile Acids (`GPBAR1`/TGR5 & `RORγt`):**
  - **Biagioli M et al. (2026), *Gut Microbes*, `PMID: 41851067` / `DOI: 10.1080/19490976.2026.2645125`:** Microbiota-derived secondary bile acid `GPBAR1` agonists (including `3-oxo-DCA`) **directly attenuate intestinal fibroblast activation in vitro** and abrogate chronic murine intestinal fibrosis in a `Gpbar1`-dependent manner.
  - **Kabil A et al. (2025), *J Exp Med*, `PMID: 40434419` / `DOI: 10.1084/jem.20241671`:** Secondary bile acid `isoLCA` (`RORγt` inverse agonist) suppresses `ILC3/Th17` `IL-17` production and attenuates murine CD-like fibrosis.
- **Synthesis Reviews Highlighting the Translational Bottleneck:**
  - **Pan Y et al. (2026), *Frontiers in Microbiology*, `PMID: 42746440` / `DOI: 10.3389/fmicb.2026.1893651`** & **Liu Y et al. (2026), *Cells*, `PMID: 43082777` / `DOI: 10.3390/cells15222118`:** Emphasize that human studies remain correlative while mechanistic metabolite data come from bulk animal models or uniform 2D fibroblast cultures—leaving **direct links between defined human stromal/immune states and specific microbial metabolites unresolved**.

---

## 5. Strategic Synthesis & Actionable Conclusions

### 5-1. Three Clear Differentiation Points (Research Gaps) of Route B
1. **First Cell-Context-Resolved *In Silico* Postbiotic Perturbation Atlas in Human IBD (Zero Prior Foundation-Model Coverage):**
   - Existing foundation-model studies either benchmark oncology cell lines (`CellGemma` Tahoe/SciPlex/L1000; `Mane 2026`), predict patient-level clinical response to anti-TNF biologics (`EVA`, `Fouché et al. 2025`), or perform genetic GWAS knockouts (`Geneformer V2`, `Meng et al. 2026`). **No prior study has mapped chemically defined gut microbial metabolites across primary human IBD donor × lesion-state × cell-type pseudobulks**, nor separated **True Zero-Shot metabolites (13/20, including all 4 SCFAs and Urolithin A)** from **In-Distribution compounds (7/20)**.
2. **Quantitative Resolution of the Human "Butyrate / SCFA Inflammation Paradox" Across Coupled Lineages:**
   - Experimental literature demonstrates sharp lineage and inflammatory-state divergence: `TNF-α`/`IFN-γ` downregulates `SLC16A1`/`FFAR2` and blunts or reverses butyrate's benefit in human colonic epithelium (`Ferrer-Picón et al. 2020`; `Vancamelbeke et al. 2019`), effector `CD4+` T cells drive paradoxical SCFA responses (`Trapečar et al. 2020`), yet `HDAC3` inhibition by butyrate potently suppresses `TNF-α`/`IL-6` in IBD monocytes/macrophages (`Parada-Venegas et al. 2025`). Route B systematically tests whether `CellGemma` captures—and predicts donor-level biomarkers for—this **epithelial resistance vs. myeloid sensitivity** split across matched `HC`, `UC`, and `CD` cohorts (`SCP259`, `SCP1884`, `GSE214695`, `GSE266616`).
3. **State-Specific Antifibrotic Mapping Across the `Non-Inflamed → Inflamed → Stricturing CD` Continuum (`SCP2959`):**
   - Because anti-TNF biologics fail to prevent CD strictures (`Kugathasan et al. 2017`) and human strictures harbor distinct **HDACi-sensitive ulcer inflammatory fibroblasts (`IFs`; `Koplev et al. 2026`)** alongside **immune-depleted contractile `CTHRC1+`/`POSTN+`/`TGM2+`/`CDH11+` myofibroblasts (`Kong et al. 2025`; `Mukherjee et al. 2023`; `Alfredsson et al. 2026`; `Chandra et al. 2026`)**, Route B is the first framework to test **differential susceptibility of inflammatory vs. contractile fibrotic stromal states** (and `RORγt+` Th17/ILC3 niches) to **SCFAs (HDACi), indoles/Urolithin A (AhR), and secondary bile acids (GPBAR1/FXR/RORγt)**.

---

### 5-2. Recommended Gate 1 (Phase 1) Benchmark Additions
Alongside the 4 raw-count GEO RNA-seq benchmarks already registered in `configs/cohorts.yaml` (`GSE200309`, `GSE198478`, `GSE312490`, `GSE298547`), we recommend incorporating two targeted datasets into Gate 1 to directly test **inflammation-dependent response modulation** and **primary human colonoid differentiation state**:
1. **`GSE135428` (`Trapečar et al., 2020, Cell Systems, PMID: 32191873`) — Inflammatory Paradox Benchmark:**
   - Human UC gut-liver microphysiological cultures (`n=26`, triplicates) profiling **SCFAs ± acute effector `CD4+` Treg/Th17 inflammation**.
   - *Technical handling:* Uses `GSE135428_MPS_samples_RPKMs.txt.gz` (`limma-trend` on `log2(RPKM + 1)` for ground-truth DEG/GSEA ranking; do not pass RPKM to raw-count `DESeq2`).
2. **`GSE123553` (`Ferrer-Picón et al., 2020, IBD, PMID: 31211831`) — Primary Human Colonoid Dose & Differentiation Calibration:**
   - Already listed as orthogonal reference in `configs/cohorts.yaml` (`n=95` Affymetrix CEL files); promote to active Gate 1 evaluation (`limma` RMA) comparing `0.5 mM` vs. `5 mM` butyrate across stem/proliferative `EpOCs` vs. differentiated `d-EpOCs`, plus directional audit of the `SLC16A1`/`ABCG2`/`ACADS`/`FFAR2` butyrate-handling module.

---

### 5-3. Proposed Evaluation Metric & Baseline Reinforcements for `docs/RESEARCH_PLAN.md`
To preempt Reviewer 2 objections grounded in the 2025–2026 perturbation benchmark critiques, we propose adding the following **5 concrete protocol reinforcements** to `docs/RESEARCH_PLAN.md` (Phase 1 / Phase 4 / Section 5):

1. **Mandatory Split-Control Protocol (Eliminating `Nicol et al. 2026` & `Zhou et al. 2026` Spurious Correlation):**
   - In every Gate 1 dataset with $n \ge 4$ control replicates (`GSE200309`, `GSE198478`, `GSE312490`, `GSE298547`), partition control replicates into disjoint **Input Controls ($C_{\text{in}}$)** (used exclusively to build `Source:`) and **Evaluation Controls ($C_{\text{eval}}$)** (used exclusively with treated samples $P$ to compute ground-truth DEGs $\Delta_{\text{true}}$), reporting metrics averaged across balanced control-split permutations.
2. **`Systema`-Style Cross-Compound Specificity & MRR (`Viñas et al. 2025`; `Liu et al. 2025`):**
   - On multi-compound benchmarks (`GSE200309` 3 SCFAs; `GSE198478` butyrate vs. secondary bile acids; `GSE298547` SCFAs vs. HDACi), compute **perturbation-demeaned residual concordance** and **off-diagonal specificity margin / Mean Reciprocal Rank (MRR)**—verifying that predicted residual DEGs match the *cognate* compound significantly better than *non-cognate* compounds in the same cell model.
3. **Zero-Parameter Gene-Variance / Baseline-Rank Control (`Kendiukhov 2026`; `Ahlmann-Eltze 2025`):**
   - Add a **Trivial Gene-Level Baseline** (ranking genes solely by baseline expression mean or across-replicate variance in $C_{\text{in}}$) alongside `Mean Global`, `Random SMILES`, and `Cell-Context-Null` to prove `+GENE`/`-GENE` predictions are not driven by generic high-variance genes.
4. **Three-Tier Leakage-Aware Reporting (`Lin et al. 2026`):**
   - Mandate separate reporting across **Tier 1 (`Exact/Salt In-Distribution`: `ipa`, `lca`, `dca`, `l_lactate`, `spermidine`, `vorinostat`)**, **Tier 2 (`Stereoisomer/Scaffold-Neighbor`: `isoallolca`, `udca`)**, and **Tier 3 (`Strict Zero-Shot`: 13 metabolites including `butyrate`, `propionate`, `acetate`, `valerate`, `urolithin_a`, `iaa`, `i3a`, `ila`, `kynurenic_acid`, `3_oxolca`, `succinate`, `putrescine`, `gaba`)**.
5. **Stage-1 Active-Token Gating & Within-Prompt Combinatorial KD Rule (`Mane 2026`):**
   - Explicitly forbid ranking candidate genes from unfiltered Stage-2 `ExpressionDecoder` vectors (preventing the 44% `mean_delta_global` inflation artifact).
   - In Phase 4 Task 4.1 (Receptor Knockdown validation), evaluate **within-prompt combinatorial attenuation** (`Metabolite SMILES + Receptor KD` vs. `Metabolite SMILES + Non-Target KD` on the same `Source:` pseudobulk) rather than naive unsupervised cosine similarity between standalone CRISPR and standalone drug predictions (which collapses to `AUROC ≈ 0.50` due to modality siloing).
