# Verified Citations & Primary-Source Audit Supplement (`PIVOT-B`)

- **Verification Date (UTC):** `2026-12-08`
- **Verification Method:** Automated live API retrieval via `src/audit/verify_citations_supplement.py` querying NCBI GEO SOFT (`geo/query/acc.cgi`), NCBI PubMed E-utilities (`esearch`/`efetch`), NCBI PMC ID Converter & Open-Access Full-Text XML (`efetch?db=pmc`), Europe PMC REST, OpenAlex Works API, and Hugging Face Hub API (`google/cellgemma-e4b`). Zero citations or identifiers were transcribed from memory.
- **Purpose:** Resolves all missing citations, fabricated/mismatched identifiers, Table 2 `IC50` attribution discrepancies, and suspected in-text misattributions flagged in [CLAUDE_PEER_REVIEW.md](CLAUDE_PEER_REVIEW.md).

---

## 1. Missing GEO Dataset Primary Publications (All 4 Resolved)

All four previously uncited external RNA-seq benchmark cohorts (`GSE298547`, `GSE198478`, `GSE312490`, `GSE228409`) have verified primary literature records (3 peer-reviewed journal articles + 1 *bioRxiv* preprint with posted Review Commons peer reviews):

| GEO Accession | Publication Status | Primary Authors & Year | Title | Venue (Vol, Issue, Pages) | PMID / PMCID | DOI | Verification Notes |
|---|---|---|---|---|---|---|---|
| **`GSE298547`** | Preprint (*bioRxiv*; Review Commons peer reviews posted 2026, journal publication pending as of 2026-12-08) | Kabir, T., Connamacher, C. A., Nadeem, Z., Paul, M. R., Smutny, M. R., Lawler, Z. K., Djomo, A. M., Carroll, T. S., & Gates, L. A. (2025) | *Short chain fatty acids regulate the chromatin landscape and distinct gene expression changes in human colorectal cancer cells* | *bioRxiv* `2025.05.07.652677` | `PMID: 40463142` | `10.1101/2025.05.07.652677` | Directly linked via GEO SOFT `!Series_pubmed_id = 40463142` (contact: Leah Gates, Case Western Reserve University; public Jun 24, 2025). Cite as `@misc` preprint. |
| **`GSE198478`** | Peer-reviewed article | Foley, S. E., Dente, M. J., Lei, X., Sallis, B. F., Loew, E. B., Meza-Segura, M., Fitzgerald, K. A., & McCormick, B. A. (2022) | *Microbial Metabolites Orchestrate a Distinct Multi-Tiered Regulatory Network in the Intestinal Epithelium That Directs P-Glycoprotein Expression* | *mBio*, `13(4):e01993-22` | `PMID: 35968955` | `10.1128/mbio.01993-22` | Directly linked via GEO SOFT `!Series_pubmed_id = 35968955` (contact: Beth McCormick, UMass Chan Medical School). |
| **`GSE312490`** | Peer-reviewed article | Sami, A. S., Mozes, G., Jania, C. M., Maldonado-Rosado, E., Hepperla, A. J., Ghetie, N., Puri, V., Bolzan, L., Yamaguchi, Y., Frazer, L. C., et al. (14 authors) (2026) | *Urolithin A attenuates inflammation and enhances barrier integrity in an experimental NEC-in-a-Dish model* | *Pediatric Research* (2026, ahead of print) | `PMID: 42204364` / `PMC13641196` | `10.1038/s41390-026-05124-y` | GEO SOFT `!Series_pubmed_id` is blank as of 2026-12-08 (public May 27, 2026; contact: Austin J. Hepperla, UNC Chapel Hill), but Europe PMC full-text accession index & PubMed confirm exact match (100 µM UroA in human neonatal enteroids ± NEC bacteria). |
| **`GSE228409`** | Peer-reviewed article | Yu, K., Li, Q., Sun, X., Peng, X., Tang, Q., Chu, H., Zhou, L., Wang, B., Zhou, Z., Deng, X., et al. (17 authors) (2023) | *Bacterial indole-3-lactic acid affects epithelium–macrophage crosstalk to regulate intestinal homeostasis* | *Proc Natl Acad Sci U S A*, `120(45):e2309032120` | `PMID: 37903267` / `PMC10636326` | `10.1073/pnas.2309032120` | GEO SOFT `!Series_pubmed_id` is blank as of 2026-12-08 (submitted Mar 28, 2023; public Dec 30, 2025; contact: Kaiyuan Yu, Tianjin Medical University). Exact match to first author `Yu, Kaiyuan`, title, and LPS+ILA SW480 RNA-seq design confirmed via PubMed & OpenAlex. |

*(Existing cited GEO cohorts confirmed intact: `GSE200309` -> Grouls et al. 2022, `PMID: 35977967`; `GSE135428` -> Trapecar et al. 2020, `PMID: 32191873`; `GSE123553` -> Ferrer-Picón et al. 2020, `PMID: 31211831`.)*

---

## 2. Training Corpora, Model Card, and Core Methods Primary References

| Resource | Authors & Year | Title | Venue / Hosting | Identifier(s) | Key Verification Details |
|---|---|---|---|---|---|
| **Tahoe-100M** | Zhang, J., Ubas, A. A., Svensson, V., Thomas, N., Subramanyam, V., Carpenter, C., et al. (40 authors) (2026) | *Tahoe-100M: Mapping drug-induced molecular phenotypes at single-cell resolution* | *Cell*, `189(19):5945–5961.e8` (superseding *bioRxiv* `10.1101/2025.02.20.639398`) | `PMID: 42753697`; `DOI: 10.1016/j.cell.2026.08.035` | **Reconciles `379` vs. `1,100`:** Abstract specifies `100 million transcriptomes from 50 diverse cancer cell lines treated with 1,100 drug-dose conditions`. Direct audit of `tahoebio/Tahoe-100M` `metadata/drug_metadata.parquet` confirms `379` unique drug compounds profiled across ~3 concentrations (`0.05–5 µM`), yielding ~1,100 drug-dose conditions. |
| **LINCS L1000** | Subramanian, A., Narayan, R., Corsello, S. M., Peck, D. D., Natoli, T. E., Lu, X., et al. (56 authors) (2017) | *A Next Generation Connectivity Map: L1000 Platform and the First 1,000,000 Profiles* | *Cell*, `171(6):1437–1452.e17` | `PMID: 29195078`; `PMC5990023`; `DOI: 10.1016/j.cell.2017.10.049` | Primary reference for `GSE92742` / `GSE70138` (`21,295` `trt_cp` compounds; primary screening dose ≤10 µM). |
| **SciPlex 3** | Srivatsan, S. R., McFaline-Figueroa, J. L., Ramani, V., Saunders, L., Cao, J., Packer, J., et al. (14 authors) (2020) | *Massively multiplex chemical transcriptomics at single-cell resolution* | *Science*, `367(6473):45–51` | `PMID: 31806696`; `PMC7289078`; `DOI: 10.1126/science.aax6234` | Primary reference for `GSE139944` (`188` compounds across `4` doses `0.01, 0.1, 1, 10 µM` in A549, MCF7, K562). |
| **`google/cellgemma-e4b`** | Google DeepMind (2026) | *CellGemma-E4B Model Card & Official Documentation* | Hugging Face Hub (`google/cellgemma-e4b`); Gemma AI Docs | HF Revision SHA: `6212145e0131d3744171739ea5232afc6aaa7c76` (`lastModified: 2026-12-01T13:21:17.000Z`, `gated: false`, License: `Apache-2.0`, base model: `google/gemma-4-E4B-it`) | Official URLs verified from HF README: `https://huggingface.co/google/cellgemma-e4b`, `https://gemma.ai/models/cellgemma/model-card/`, `https://blog.google/innovation-and-ai/models-and-research/google-deepmind/cellgemma/`. Note: `Mane2026` (`10.5281/zenodo.24750050`) is an independent external audit preprint, NOT the primary CellGemma model citation. |
| **Gemma Family Tech Report** | Gemma Team, Mesnard, T., Hardin, C., Dadashi, R., Bhupatiraju, S., Pathak, S., et al. (2024) | *Gemma: Open Models Based on Gemini Research and Technology* | *arXiv* `2403.08295` | `DOI: 10.48550/arXiv.2403.08295` | Primary architectural family technical report. |
| **PyDESeq2** | Muzellec, B., Teleńczuk, M., Cabeli, V., & Andreux, M. (2023) | *PyDESeq2: a python package for bulk RNA-seq differential expression analysis* | *Bioinformatics*, `39(9):btad547` | `PMID: 37669147`; `DOI: 10.1093/bioinformatics/btad547` | Primary reference for count-matrix differential expression. |
| **limma** | Ritchie, M. E., Phipson, B., Wu, D., Hu, Y., Law, C. W., Shi, W., & Smyth, G. K. (2015) | *limma powers differential expression analyses for RNA-sequencing and microarray studies* | *Nucleic Acids Research*, `43(7):e47` | `PMID: 25605792`; `PMC4402510`; `DOI: 10.1093/nar/gkv007` | Primary reference for empirical-Bayes moderated-$t$ / `limma-trend`. |
| **Brainarray CDF** | Dai, M., Wang, P., Boyd, A. D., Kostov, G., Athey, B., Jones, E. G., et al. (12 authors) (2005) | *Evolving gene/transcript definitions significantly alter the interpretation of GeneChip data* | *Nucleic Acids Research*, `33(20):e175` | `PMID: 16284200`; `PMC1283542`; `DOI: 10.1093/nar/gni179` | Primary reference for Affymetrix `GSE123553` Entrez custom CDF annotation. |

---

## 3. Table 2 (`table_hdaci_potency_regime.csv`) Class I HDAC `IC50` Audit & Purged Erroneous Identifiers

### 3.1 Three Erroneous Identifiers Caught and Purged via Live API Verification

| Previously Cited (Erroneous) | What That Identifier Actually Points To (API Verified) | Corrected Verified Primary Source |
|---|---|---|
| `PMID: 18562149` (labeled `Waldecker et al., Toxicol Lett 2008`, DOI `10.1016/j.toxlet.2008.05.003`) | **WRONG PAPER:** Xu, J., Zhang, Y., & Hu, Y. (2008), *"Isolation and structure elucidation of the major photodegradation products of seratrodast"*, *J Pharm Biomed Anal* `48(1):78–84`, DOI `10.1016/j.jpba.2008.05.002`. | **Waldecker, M., Kautenburger, T., Daumann, H., Busch, C., & Schrenk, D. (2008)**, *"Inhibition of histone-deacetylase activity by short-chain fatty acids and some polyphenol metabolites formed in the colon"*, *The Journal of Nutritional Biochemistry*, `19(9):587–593`, **`PMID: 18061431`**, **`DOI: 10.1016/j.jnutbio.2007.08.002`** (abstract verbatim: *"In nuclear extracts from HT-29 human colon carcinoma cells, butyrate was found to be the most potent HDAC inhibitor (IC50=0.09 mM)"*). |
| `PMID: 18076639` (labeled `Khan et al., Biochem J 2008`, DOI `10.1042/BJ20070779`) | **WRONG PAPER:** Lemmens, E. M. P., Schijns, O. E. M. G., Beuls, E. A. M., & Hoogland, G. (2008), *"Cytogenesis in the dentate gyrus after neonatal hyperthermia-induced seizures: what becomes of surviving cells?"*, *Epilepsia* `49(5):853–860`, DOI `10.1111/j.1528-1167.2007.01476.x`. | **Khan, N., Jeffers, M., Kumar, S., Hackett, C., Boldog, F., Khramtsov, N., et al. (17 authors) (2008)**, *"Determination of the class and isoform selectivity of small-molecule histone deacetylase inhibitors"*, *Biochemical Journal*, `409(2):581–589`, **`PMID: 17868033`**, **`DOI: 10.1042/BJ20070779`**. |
| `PMC4548981` (labeled `Kusaczuk et al., 2015`) | **WRONG PAPER:** `PMID: 21168284` (*Int J Radiat Oncol Biol Phys* 2010, DOI `10.1016/j.ijrobp.2010.04.015`). | **Kusaczuk, M., Krętowski, R., Bartoszewicz, M., & Cechowska-Pasko, M. (2016; Epub Aug 2015)**, *"Phenylbutyrate—a pan-HDAC inhibitor—suppresses proliferation of glioblastoma LN-229 cell line"*, *Tumour Biology*, `37(1):931–942`, **`PMID: 26260271`**, **`PMC4841856`**, **`DOI: 10.1007/s13277-015-3781-8`** (PMC full-text verbatim: *"The estimated IC50 values [HDAC-Glo I/II assay] for LN-229 and LN-18 cells were 1.21 and 1.92 mmol/L, respectively"*). |

### 3.2 Misplaced Citations Removed from Table 2 `IC50` Provenance
- **`Fellows et al. (2018)` (`PMID: 29317660`, `PMC5760624`):** Full-text PMC XML confirms this study investigates microbiota-derived SCFAs promoting histone crotonylation via Class I HDACs (quantifying `IC50` only for TSA: `~5 nM` deacetylation, `~50 nM` decrotonylation). It does **not** report `IC50` values for butyrate or valerate and has been removed from Table 2 `IC50` provenance.
- **`Bradner et al. (2010)` (`PMID: 20139990`, `PMC2822059`):** Full-text PMC XML confirms biochemical profiling of hydroxamates (`SAHA`/vorinostat, `TSA`, `panobinostat`/LBH589) and benzamides (`MS-275`/entinostat, `CI-994`/tacedinaline). Removed from `Sodium Phenylbutyrate` and `Butyric acid` / `Sodium butyrate` rows in favor of primary SCFA/carboxylic-acid enzymatic sources (`Waldecker2008`, `Sekhavat2007`, `Davie2003`, `Phiel2001`, `Gurvich2004`, `Kusaczuk2016`, `Yuille2018`).

### 3.3 Verified Biochemical vs. Cellular Potency Provenance Matrix (100% Synced with `table_hdaci_potency_regime.csv`)

| Compound | Biochemical Cell-Free HDAC1 / Extract `IC50` (`µM`) | Biochemical Primary Reference (Verified PMID / DOI) | Cellular Effective HDAC-Inhibition Range (`µM`) | Cellular Primary Reference (Verified PMID / DOI) | Biochem `IC50 ≤ 10 µM` |
|---|---|---|---|---|---|
| **Panobinostat** | `0.002–0.005` | Khan et al. 2008 (`PMID: 17868033`, `10.1042/BJ20070779`); Bradner et al. 2010 (`PMID: 20139990`, `10.1038/nchembio.313`) | `0.005–0.1` | Khan et al. 2008 (`PMID: 17868033`) | `True` |
| **Belinostat** | `0.015–0.041` | Khan et al. 2008 (`PMID: 17868033`, `10.1042/BJ20070779`) | `0.1–1.0` | Khan et al. 2008 (`PMID: 17868033`) | `True` |
| **Vorinostat** | `0.01–0.089` | Khan et al. 2008 (`PMID: 17868033`); Bradner et al. 2010 (`PMID: 20139990`); Lauffer et al. 2013 (`PMID: 23897821`) | `0.5–5.0` | Khan et al. 2008 (`PMID: 17868033`); Lauffer et al. 2013 (`PMID: 23897821`) | `True` |
| **Trichostatin A** | `0.002–0.02` | Bradner et al. 2010 (`PMID: 20139990`); Lauffer et al. 2013 (`PMID: 23897821`) | `0.05–1.0` | Lauffer et al. 2013 (`PMID: 23897821`) | `True` |
| **Entinostat** (`1 & 5 µM`) | `0.2–0.51` | Khan et al. 2008 (`PMID: 17868033`); Bradner et al. 2010 (`PMID: 20139990`); Lauffer et al. 2013 (`PMID: 23897821`) | `0.5–5.0` | Lauffer et al. 2013 (`PMID: 23897821`) | `True` |
| **Tacedinaline (CI-994)** | `0.41–1.54` *(overlaps Entinostat biochemically)* | Bradner et al. 2010 (`PMID: 20139990`); Lauffer et al. 2013 (`PMID: 23897821`, `10.1074/jbc.M113.490706`) | `5–25` *(slow-binding kinetics)* | Lauffer et al. 2013 (`PMID: 23897821`) | **`True`** *(transparently separated from slow-binding cellular range)* |
| **Valproic acid** | `400–700` (`0.4 mM` Phiel; `0.7 mM` Gurvich) | Phiel et al. 2001 (`PMID: 11473107`, `10.1074/jbc.M101287200`); Gurvich et al. 2004 (`PMID: 14871841`, `10.1158/0008-5472.can-03-0799`) | `500–2,000` | Phiel et al. 2001 (`PMID: 11473107`); Gurvich et al. 2004 (`PMID: 14871841`) | `False` |
| **Sodium Phenylbutyrate** | `1,210–1,920` (`1.21–1.92 mM`, HDAC-Glo I/II cell extract) | Kusaczuk et al. 2016 (`PMID: 26260271`, `PMC4841856`, `10.1007/s13277-015-3781-8`) | `1,000–5,000` | Kusaczuk et al. 2016 (`PMID: 26260271`) | `False` |
| **Butyric acid / Sodium butyrate** | `90–800` (`0.09 mM` HT-29 nuclear extract; sub-mM/mM competitive) | Waldecker et al. 2008 (`PMID: 18061431`, `10.1016/j.jnutbio.2007.08.002`); Sekhavat et al. 2007 (`PMID: 18059533`, `10.1139/o07-145`) | `500–5,000` | Waldecker et al. 2008 (`PMID: 18061431`); Davie 2003 (`PMID: 12840228`); Yuille et al. 2018 (`PMID: 30052654`) | `False` |
| **Valeric acid (Pentanoate)** | `1,000–4,000` *(mM lysate/isoform regime; no single canonical recombinant HDAC1 IC50)* | Waldecker et al. 2008 (`PMID: 18061431`); Yuille et al. 2018 (`PMID: 30052654`, `PMC6063406`, `10.1371/journal.pone.0201073`) | `1,000–5,000` *(>2 mM toxic in HT-29 whole cells)* | Yuille et al. 2018 (`PMID: 30052654`); Luu et al. 2021 (`PMID: 34210970`, `10.1038/s41467-021-24331-1`) | `False` |
| **Random Decoy** | `N/A` | N/A (structure-shuffled negative control) | `N/A` | N/A | `N/A` |

---

## 4. Abstract-Level Audit of Suspected Misattributions

| Citation Key (PMID) | Claim in `draft.md` | Verbatim Abstract Evidence (PubMed API) | Verdict & Corrected Placement |
|---|---|---|---|
| **`Kugathasan2017`** (`PMID: 28259484`, *Lancet* `389(10080):1710–1718`) | L13: *"stricturing Crohn's disease develops anti-TNF-refractory mesenchymal niches whose aberrant chromatin states remain sensitive to HDAC modulation"*<br>L101: *"ulcerative colitis and stricturing Crohn's disease mucosal atlases"* | RISK pediatric CD inception cohort (`n=913`): early anti-TNFα reduced penetrating complications (`HR 0.30, p=0.0296`) **but NOT stricturing complications (`HR 1.13, p=0.76`)**; ileal ECM genes predicted stricturing (`HR 1.70, p=0.0120`). Does **not** test HDAC inhibition and is **not** a UC mucosal scRNA-seq atlas. | **CONFIRMED MISATTRIBUTION (partial).** Retain `Kugathasan2017` *only* for clinical anti-TNF refractoriness and ileal ECM signature in stricturing Crohn's disease; attribute HDAC-sensitive inflammatory fibroblast chromatin niches solely to **`Koplev2026`** (`PMID: 42587037`, *Nat Immunol* `27(9):1954–1968`, which explicitly demonstrates HDAC inhibition destabilizes CD inflammatory fibroblasts). Remove `Kugathasan2017` from L101 UC/CD atlas claim. |
| **`Grouls2022`** (`PMID: 35977967`, *Sci Rep* `12(1):13988`) | L109: *"immortalized Caco-2 cells exhibit impaired mitochondrial butyrate oxidation compared with primary colonocytes"* | Abstract verbatim: *"Studying the effects of SCFAs and especially butyrate in intestinal epithelial cell lines like Caco-2 cells has been proven problematic. In contrast to the in vivo intestinal epithelium, Caco-2 cells do not use butyrate as an energy source, leading to a build-up of butyrate."* | **VERIFIED SUPPORTED IN ABSTRACT (strengthen with primary Warburg paper).** `Grouls2022` explicitly makes this Caco-2 energy-metabolism contrast in its abstract. To cite the primary biochemical mechanism (Warburg effect / impaired mitochondrial butyrate oxidation in malignant colonocytes), pair `Grouls2022` with **Donohoe et al. (2012)** (*Molecular Cell* `48(4):612–626`, `PMID: 23063526`, `DOI: 10.1016/j.molcel.2012.08.033`). |
| **`Li2026`** (`PMID: 42715312`, *Sci Adv* `12(37):eaed3414`) | L17: *"oncology HTS corpora profile synthetic drugs almost exclusively below a 10 µM ceiling, leaving model generalization to millimolar endogenous and microbial carboxylic acids empirically untested"* | Benchmarks 13 single-cell perturbation prediction methods across 25 datasets and 24 metrics; highlights conservative variance compression and metric sensitivity. Does **not** audit the ≤10 µM HTS screening concentration ceiling of L1000/SciPlex/Tahoe. | **CONFIRMED MISATTRIBUTION.** Remove `Li2026` from the ≤10 µM HTS ceiling sentence; cite the three primary screening-corpus papers directly (**Subramanian et al. 2017** `PMID: 29195078`, **Srivatsan et al. 2020** `PMID: 31806696`, **Zhang et al. 2026** `PMID: 42753697`). Keep `Li2026` where discussing systematic perturbation model comparisons and metric sensitivity (L13/L15/L17). |
| **`Vancamelbeke2019`** (`PMID: 30919886`, *J Crohns Colitis* `13(10):1351–1361`) | L13: *"TNF-α downregulates the monocarboxylate transporter SLC16A1 (MCT1) and blunts epithelial butyrate oxidation"* | Primary UC/non-UC epithelial monolayers treated with 8 mM butyrate ± TNFα/IFNγ: butyrate failed to protect against inflammation-induced barrier dysfunction and increased IL-8 secretion. Does **not** report MCT1 downregulation or butyrate oxidation measurements. | **CONFIRMED MISATTRIBUTION at L13.** Cite **`FerrerPicon2020`** (`PMID: 31211831`) and **`ParadaVenegas2025`** (`PMID: 41110099`, abstract explicitly reports reduced `MCT1` in inflamed epithelium and cytokine-exposed organoids) for `MCT1` / inflammation modulation; cite `Vancamelbeke2019` strictly for butyrate failing to rescue TNFα/IFNγ barrier loss and exacerbating IL-8 in primary UC monolayers (appropriate at L101). |
| **`Kendiukhov2026`** (`PMID: 42482180`, *BMC Genomics* `27(1):634`) | L17/L45: *"baseline gene expression mean or variance alone predicts differential expression susceptibility better than model attention weights"* | Abstract verbatim: *"On Objective B, however, attention-derived edge scores add no incremental value beyond trivial gene-level features (variance, mean expression, dropout rate): gene-level baselines outperform both attention and correlation edges (AUROC 0.81–0.88 versus 0.70)"*. | **VERIFIED ACCURATE.** Directly supported by the primary abstract. |
| **`ParadaVenegas2025`** (`PMID: 41110099`, *FEBS J* `292(22):6134–6157`) | L101: *"opposing epithelial, myeloid, and effector T-cell dynamics documented in experimental IBD models"* | Abstract: ex vivo human IBD biopsies, colonic organoids, and primary human monocytes/THP-1 macrophages; butyrate restores epithelial `MCT1`/`IL-18` with limited epithelial anti-inflammatory effect while strongly suppressing TNF/IL-6 via HDAC3 in monocytes/macrophages. | **QUALIFY WORDING.** Accurately describes divergent epithelial vs. myeloid butyrate responses in human ex vivo IBD tissues and organoids/monocytes (not murine models). |

---

## 5. Verified Ready-to-Use BibTeX Entries (New & Corrected)

```bibtex
@misc{Kabir2025,
  author       = {Kabir, Tohfa and Connamacher, Charlotte A. and Nadeem, Zara and Paul, Matthew R. and Smutny, Matthew R. and Lawler, Zoe K. and Djomo, Annaelle M. and Carroll, Thomas S. and Gates, Leah A.},
  title        = {Short chain fatty acids regulate the chromatin landscape and distinct gene expression changes in human colorectal cancer cells},
  year         = {2025},
  howpublished = {bioRxiv preprint (GEO accession GSE298547)},
  doi          = {10.1101/2025.05.07.652677},
  pmid         = {40463142}
}

@article{Foley2022,
  author       = {Foley, Sage E. and Dente, Michael J. and Lei, Xuqiu and Sallis, Benjamin F. and Loew, Ethan B. and Meza-Segura, Mario and Fitzgerald, Katherine A. and McCormick, Beth A.},
  title        = {Microbial Metabolites Orchestrate a Distinct Multi-Tiered Regulatory Network in the Intestinal Epithelium That Directs {P}-Glycoprotein Expression},
  journal      = {mBio},
  volume       = {13},
  number       = {4},
  pages        = {e01993-22},
  year         = {2022},
  doi          = {10.1128/mbio.01993-22},
  pmid         = {35968955}
}

@article{Sami2026,
  author       = {Sami, Ahmad Salah and Mozes, Gergely and Jania, Corey M. and Maldonado-Rosado, Erika and Hepperla, Austin J. and Ghetie, Nadia and Puri, Vikram and Bolzan, Lauren and Yamaguchi, Yukihiro and Frazer, Lauren C. and others},
  title        = {Urolithin {A} attenuates inflammation and enhances barrier integrity in an experimental {NEC}-in-a-Dish model},
  journal      = {Pediatric Research},
  year         = {2026},
  doi          = {10.1038/s41390-026-05124-y},
  pmid         = {42204364}
}

@article{Yu2023,
  author       = {Yu, Kaiyuan and Li, Qianqian and Sun, Xuan and Peng, Xianping and Tang, Qiang and Chu, Hongyu and Zhou, Lu and Wang, Bangmao and Zhou, Zhemin and Deng, Xueqin and others},
  title        = {Bacterial indole-3-lactic acid affects epithelium--macrophage crosstalk to regulate intestinal homeostasis},
  journal      = {Proceedings of the National Academy of Sciences of the United States of America},
  volume       = {120},
  number       = {45},
  pages        = {e2309032120},
  year         = {2023},
  doi          = {10.1073/pnas.2309032120},
  pmid         = {37903267}
}

@article{Zhang2026Tahoe,
  author       = {Zhang, Jesse and Ubas, Airol A. and Svensson, Valentine and Thomas, Nicole and Subramanyam, Vishvak and Carpenter, Christopher and Winters, Aidan and de Borja, Richard and Teyssier, Noam and Thakar, Neha and others},
  title        = {{Tahoe-100M}: Mapping drug-induced molecular phenotypes at single-cell resolution},
  journal      = {Cell},
  volume       = {189},
  number       = {19},
  pages        = {5945--5961.e8},
  year         = {2026},
  doi          = {10.1016/j.cell.2026.08.035},
  pmid         = {42753697}
}

@article{Subramanian2017,
  author       = {Subramanian, Aravind and Narayan, Rajiv and Corsello, Steven M. and Peck, David D. and Natoli, Ted E. and Lu, Xiaodong and others},
  title        = {A Next Generation Connectivity Map: {L1000} Platform and the First 1,000,000 Profiles},
  journal      = {Cell},
  volume       = {171},
  number       = {6},
  pages        = {1437--1452.e17},
  year         = {2017},
  doi          = {10.1016/j.cell.2017.10.049},
  pmid         = {29195078}
}

@article{Srivatsan2020,
  author       = {Srivatsan, Sanjay R. and McFaline-Figueroa, Jos{\'e} L. and Ramani, Vijay and Saunders, Lauren and Cao, Junyue and Packer, Jonathan and others},
  title        = {Massively multiplex chemical transcriptomics at single-cell resolution},
  journal      = {Science},
  volume       = {367},
  number       = {6473},
  pages        = {45--51},
  year         = {2020},
  doi          = {10.1126/science.aax6234},
  pmid         = {31806696}
}

@misc{CellGemma2026,
  author       = {{Google DeepMind}},
  title        = {{CellGemma-E4B} Model Card ({google/cellgemma-e4b}, revision 6212145e0131d3744171739ea5232afc6aaa7c76)},
  year         = {2026},
  howpublished = {Hugging Face Hub and Gemma Documentation},
  url          = {https://huggingface.co/google/cellgemma-e4b}
}

@misc{GemmaTeam2024,
  author       = {{Gemma Team} and Mesnard, Thomas and Hardin, Cassidy and Dadashi, Robert and Bhupatiraju, Surya and Pathak, Shreya and others},
  title        = {Gemma: Open Models Based on Gemini Research and Technology},
  year         = {2024},
  eprint       = {2403.08295},
  archivePrefix = {arXiv},
  doi          = {10.48550/arXiv.2403.08295}
}

@article{Waldecker2008,
  author       = {Waldecker, Markus and Kautenburger, Tanja and Daumann, Heike and Busch, Cordula and Schrenk, Dieter},
  title        = {Inhibition of histone-deacetylase activity by short-chain fatty acids and some polyphenol metabolites formed in the colon},
  journal      = {The Journal of Nutritional Biochemistry},
  volume       = {19},
  number       = {9},
  pages        = {587--593},
  year         = {2008},
  doi          = {10.1016/j.jnutbio.2007.08.002},
  pmid         = {18061431}
}

@article{Kusaczuk2016,
  author       = {Kusaczuk, Magdalena and Kr{\k{e}}towski, Rafa{\l} and Bartoszewicz, Marek and Cechowska-Pasko, Marzanna},
  title        = {Phenylbutyrate---a pan-{HDAC} inhibitor---suppresses proliferation of glioblastoma {LN-229} cell line},
  journal      = {Tumour Biology},
  volume       = {37},
  number       = {1},
  pages        = {931--942},
  year         = {2016},
  doi          = {10.1007/s13277-015-3781-8},
  pmid         = {26260271}
}

@article{Gurvich2004,
  author       = {Gurvich, Nadia and Tsygankova, Oxana M. and Meinkoth, Judy L. and Klein, Peter S.},
  title        = {Histone deacetylase is a target of valproic acid-mediated cellular differentiation},
  journal      = {Cancer Research},
  volume       = {64},
  number       = {3},
  pages        = {1079--1086},
  year         = {2004},
  doi          = {10.1158/0008-5472.CAN-03-0799},
  pmid         = {14871841}
}

@article{Sekhavat2007,
  author       = {Sekhavat, Anahita and Sun, Jian-Min and Davie, James R.},
  title        = {Competitive inhibition of histone deacetylase activity by trichostatin {A} and butyrate},
  journal      = {Biochemistry and Cell Biology},
  volume       = {85},
  number       = {6},
  pages        = {751--758},
  year         = {2007},
  doi          = {10.1139/O07-145},
  pmid         = {18059533}
}

@article{Davie2003,
  author       = {Davie, James R.},
  title        = {Inhibition of histone deacetylase activity by butyrate},
  journal      = {The Journal of Nutrition},
  volume       = {133},
  number       = {7 Suppl},
  pages        = {2485S--2493S},
  year         = {2003},
  doi          = {10.1093/jn/133.7.2485S},
  pmid         = {12840228}
}

@article{Yuille2018,
  author       = {Yuille, Samantha and Reichardt, Nicole and Panda, Suchita and Dunbar, Hayley and Mulder, Imke E.},
  title        = {Human gut bacteria as potent class {I} histone deacetylase inhibitors in vitro through production of butyric acid and valeric acid},
  journal      = {PLoS ONE},
  volume       = {13},
  number       = {7},
  pages        = {e0201073},
  year         = {2018},
  doi          = {10.1371/journal.pone.0201073},
  pmid         = {30052654}
}

@article{Donohoe2012,
  author       = {Donohoe, Dallas R. and Collins, Leonard B. and Wali, Aminah and Bigler, Rebecca and Sun, Wei and Bultman, Scott J.},
  title        = {The {Warburg} effect dictates the mechanism of butyrate-mediated histone acetylation and cell proliferation},
  journal      = {Molecular Cell},
  volume       = {48},
  number       = {4},
  pages        = {612--626},
  year         = {2012},
  doi          = {10.1016/j.molcel.2012.08.033},
  pmid         = {23063526}
}

@article{Muzellec2023,
  author       = {Muzellec, Boris and Tele{\'n}czuk, Maria and Cabeli, Vincent and Andreux, Mathieu},
  title        = {{PyDESeq2}: a python package for bulk {RNA-seq} differential expression analysis},
  journal      = {Bioinformatics},
  volume       = {39},
  number       = {9},
  pages        = {btad547},
  year         = {2023},
  doi          = {10.1093/bioinformatics/btad547},
  pmid         = {37669147}
}

@article{Ritchie2015,
  author       = {Ritchie, Matthew E. and Phipson, Belinda and Wu, Di and Hu, Yifang and Law, Charity W. and Shi, Wei and Smyth, Gordon K.},
  title        = {{limma} powers differential expression analyses for {RNA}-sequencing and microarray studies},
  journal      = {Nucleic Acids Research},
  volume       = {43},
  number       = {7},
  pages        = {e47},
  year         = {2015},
  doi          = {10.1093/nar/gkv007},
  pmid         = {25605792}
}

@article{Dai2005,
  author       = {Dai, Manhong and Wang, Pinglang and Boyd, Andrew D. and Kostov, Georgi and Athey, Brian and Jones, Edward G. and others},
  title        = {Evolving gene/transcript definitions significantly alter the interpretation of {GeneChip} data},
  journal      = {Nucleic Acids Research},
  volume       = {33},
  number       = {20},
  pages        = {e175},
  year         = {2005},
  doi          = {10.1093/nar/gni179},
  pmid         = {16284200}
}
```
