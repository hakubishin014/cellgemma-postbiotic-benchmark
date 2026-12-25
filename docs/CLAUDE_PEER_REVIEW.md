# Adversarial Peer Review (Reviewer 2): PIVOT-B / CellGemma Gut-Metabolite Diagnostic Benchmark

**Scope.** I inspected only `manuscript/draft.md` (D), `manuscript/references.bib`, `docs/MANUSCRIPT_VERIFIED_NUMBERS.md` (VN) and `table_hdaci_potency_regime.csv` (CSV). I did not open the figures, the `source_data` CSVs or the cited papers. Where I question a citation, I base it on internal inconsistency or on my recollection of the literature, and the authors must check it against the full text. Line numbers refer to D.

**Recommendation: Major revision.** The negative result for Tier 3 is useful and the Split-Control hygiene is commendable. The headline mechanistic claims go well beyond the evidence. These are the "HTS potency ceiling *explains*" claim, "representation-to-mechanism decoupling", and "causal" 2×2 dissection. Several are confounded by design.

---

## 1. Major Scientific & Methodological Flaws

### 1(a). The "≤10 µM HTS potency ceiling" is a post-hoc correlational story, not an explanation (L83–89, L97, L115, Table 2, Fig 4C)

1. **The training-data claim is asserted, not measured.** The key sentence is that millimolar acids render the L1000 and SciPlex training profiles "indistinguishable from vehicle noise" (L89). No training profile of valproate or phenylbutyrate was analysed. The "ceiling" values (Tahoe 0.05–5, SciPlex 0.01–10, L1000 ~0.04–10 µM) have no citation. Tahoe-100M, SciPlex and L1000 are not in `references.bib`. The Introduction attributes the "almost exclusively below 10 µM" claim to `Li2026` (L17). That paper is a model-comparison study and is unlikely to audit training doses. Please also reconcile "Tahoe-100M (379 compounds)" (L33) with the publicly reported ~1,100 compounds, i.e. state which subset the model saw.
2. **No dissociating arm exists.** Every "successful" compound (Panobinostat, Belinostat, Vorinostat, TSA, Entinostat) is a potent *and* memorised drug. Every "failed" compound is either millimolar, or a slow benzamide, or unseen. Potency and training membership are therefore perfectly confounded.
   - Missing arm 1: a *potent* HDACi absent from all four corpora (a true unseen nM compound).
   - Missing arm 2: an unseen or seen acid prompted at µM doses.
   - Without these, "compound-lookup memorization gated by a ceiling" is not distinguishable from the alternatives below.
3. **Inconsistent potency metrics rescue the hypothesis.** The CSV mixes biochemical HDAC1 IC50 with "cellular effective range" in one column.
   - Tacedinaline has `hdac1_ic50_uM_low = 0.41` and a range of 0.41–1.54 µM. This overlaps Entinostat's 0.2–0.51 µM.
   - By the paper's own rule ("IC50 = 0.002–0.51 µM ⇒ active", L89), Tacedinaline should be *active*. It is reclassified as `borderline_slow_binding` by switching to a 5–25 µM cellular range.
   - The `active_at_le_10uM` column is not boolean (`yes`/`no`/`no_untrained`/`borderline_slow_binding`/`inactive_decoy`).
   - "Resolved every compound without exception" (L89) is therefore achieved by compound-specific rule choice. Midpoints are also inconsistent: Tacedinaline 5 µM is the lower cellular edge, butyrate 500 µM sits within 90–2000, and others are arithmetic means.
4. **Alternative confounders are not addressed.**
   - Carboxylic acids are largely inert in cell assays, so the model may simply have learned "aliphatic acid ⇒ null/stress" (consistent with `Valproic acid` Jaccard 0.474 vs `Butyric acid`, L85).
   - SMILES novelty and tokenisation could also explain the failures.
   - Prompt dose tokens (`5000 uM`, `10000 uM`) are out of range for any training example. Dose OOD and structure OOD are fully confounded for Tier 3 (see 1(b)).
   - Assay time, cell line and L1000 core-line membership (HCT116 is an L1000 line) are also uncontrolled.
5. **The ECFP4 null (rho = −0.200, n = 9, p = 0.606)** is severely underpowered. Its Tanimoto-to-Vorinostat metric also does not test a hydroxamate-pharmacophore hypothesis, because ECFP4 similarity is not a pharmacophore test. I recomputed rho from Table 2 and it is arithmetically correct, but 9 points cannot "refute" anything (L87). "Explains" in the §3.4 title and "cleanly separating" in the Fig 4C legend should be softened to "is consistent with".
6. **"Strict zero-shot" is defined only by exact InChIKey/name matching.** The CSV shows that near neighbours exist in training: butyrate's nearest Tahoe compound is oleic acid (0.44), valerate's is 0.58, and valproate and phenylbutyrate are in L1000/SciPlex. Report nearest-neighbour similarity for all 16 Tier 3 compounds.

### 1(b). The 2×2 swap (L53, L77–79, Fig 3A, VN §4)

1. **The "BB" arm is a dose-confounded cell.**
   - VV, VB and BV were run at 5 µM. BB reuses Gate 1 runs at 5000/10000 µM.
   - Name effect = (BV+BB) vs (VV+VB), and SMILES effect likewise. Each main effect therefore mixes name, SMILES and a 1000–2000-fold dose change.
   - The interaction terms are uninterpretable. The missing cell is *Butyric acid name + butyrate SMILES at 5 µM*. That cell alone would separate "butyrate structure fails" from "mM dose token fails". I regard this as the most important missing experiment in the paper.
2. **n = 2 contrasts, and they are not independent in the design.** The 6 "cells" are 2 cohorts × {Mode B split_0, Mode B split_1, Mode A split_0}. Modes A and B and the two splits share controls and ground truth. The authors correctly avoid p-values, but then headline `92.8%–99.0%` "causal" attribution in the Abstract (L5). With n = 2 (and n = 1 per cohort slice) this is a descriptive observation, not a causal estimate.
3. **"SMILES Share" is undefined in the manuscript.** From VN I can reproduce it as |SMILES|/(|Name|+|SMILES|), which *excludes the interaction term*. For Pathway NES the interaction (+0.275) is as large as the SMILES effect (+0.287), so the quoted 79.2% is inflated. Define the formula, and report shares with the interaction included.
4. **Pooled vs per-cohort explanation mismatch (L77).** The "opposite-sign lexical noise cancellation" example quotes W-Spearman name effects (+0.035, −0.021), but it is used to explain SignAcc shares (97.7%/98.6%).
5. **Vorinostat's own success is not independent evidence about butyrate.** Any VB/BV pattern mainly shows that the Vorinostat SMILES token string drives the Vorinostat signature, which is expected for a memorised drug. It says little about butyrate.
6. **Reconcile the 450 inferences.** 90 conditions only reconcile if VV is reused from Gate 1 (4a: 7 new + 4b: 7 new = 14 × 6 = 84, plus 4c: 3 splits × 2 modes = 6). L53 says only BB is reused. State this explicitly, and add a table of inference counts per arm and mode that sums to 2,060 and 450.

### 1(c). Entinostat (HCT116) vs Tacedinaline (iPSC/Caco-2): not a like-for-like comparison (L55–57, L85–87, L109, Table 2)

1. **The two compounds are scored against different ground truths.**
   - §3.4 says compounds are ranked "against epithelial butyrate ground-truth DEGs" (L85). The CSV says Entinostat's `eval_context` is `HCT116_24h`. Per Table 1, this is Entinostat's *own* wet-lab DEGs.
   - Tacedinaline is scored against *butyrate* DEGs in iPSC/Caco-2. Table 2 and Fig 4A therefore place a self-truth score (+0.52/+0.57) and cross-compound scores (−0.01 to +0.73) on one axis.
   - The bimodal "split" mixes two different tasks.
2. **Mechanistic confound.** Entinostat and Tacedinaline are Class I-selective, slow-binding benzamides. They are not expected to reproduce a pan-HDAC butyrate/hydroxamate program at 5 µM by 16–24 h, even with a perfect model. A "failure" of Tacedinaline against butyrate DEGs may be biology rather than model failure.
3. **The "accounting" in the Methods is a disclosure, not a control** (L57, L109). The benzamide contrast (Entinostat succeeds, Tacedinaline fails) is used to refute the pharmacophore hypothesis (L87). The cell-model mismatch means this contrast cannot do that work. Run Entinostat against butyrate truth in iPSC/Caco-2 and Tacedinaline in HCT116 against its own truth, or drop the argument.
4. **HCT116 may be in-distribution** for the model, whereas iPSC epithelium and Caco-2 are not. This is another uncontrolled difference.

### 1(d). Is the Vorinostat 10/10 rescue framed fairly? Not yet. (Abstract, L71–73, L101, Table 1B)

1. **The fixed Vorinostat prompt is an oracle baseline.** The experimenter chose an HDACi because the ground-truth biology (butyrate = HDACi) is known. It is not a zero-shot competitor. A 10/10 win over a metabolite prompt scoring about 0 (butyrate +0.059, propionate −0.075) is a low bar. The "0/16 simultaneously beat Random SMILES, Mean Global *and* Vorinostat" conjunction (Abstract, Table 1 note) is dominated by the oracle condition. Report pairwise counts against each baseline separately (only "8/16 vs Random SMILES" is given).
2. **There is no negative-control drug.** The specificity claim ("rescue segregated strictly by mechanism", L71) rests on 3–6 non-HDACi contrasts and no comparison drug.
   - Add a fixed prompt for a potent in-distribution non-HDAC drug (e.g. a generic cytotoxic or kinase inhibitor). This would test whether *any* in-distribution drug prompt rescues, i.e. a generic "drug-response prior".
   - **Derived from VN (Mode B Tahoe):**
     - Vorinostat mean over the 10 butyrate/propionate contrasts is about +0.46.
     - By subtraction, over the remaining 6 contrasts, Vorinostat averages about −0.08 against target about −0.14. Vorinostat therefore *still beats the target prompt on average* in the non-HDACi group.
     - For `HCT116_6h_acetate`, target is −0.661 and Vorinostat −0.205 (L71, L73), so Vorinostat "wins" there too.
     - "Segregated strictly by mechanism" holds for the *sign* of the correlation, not for the win rate. Report the full 16-row win table.
3. **Two non-HDACi values look duplicated.** `1 mM acetate` and `6 h acetate` are both quoted as exactly `−0.205` (L71). Check for a copy error.
4. **"The model stores an accurate mechanism-specific representation in its weights" (L73) is not demonstrated.** No representation-level analysis was done (no probes, embeddings or attributions). What is shown is behavioural: a memorised drug string emits a memorised HDACi-like signature that resembles butyrate's signature because butyrate is an HDACi. That is lookup, not evidence that the model "knows" butyrate's mechanism. "Representation-to-Mechanism Decoupling" in the title and Abstract is overreach. Also, "recovers 66%–92% of top-50 directional changes" (L101) mixes a propionate mean (65.6%) with a single-cell maximum (92%) and misuses "recovers" for sign accuracy.
5. **Butyrate and propionate effects are not exclusively HDAC-mediated** (GPR109A, metabolism, HIF, PPARγ). The sentence at L71 citing `Hinrichsen2021` and `Eshleman2024` for "primary transcriptional activity mediated by Class I HDAC inhibition" is too strong. `Eshleman2024` is about butyrate and HDAC3 in tuft cells, and there is no propionate-specific support.

### 1(e). Additional methodological concerns

- **"Chance" is not 0.5.** The paper says collapse "to chance" (0.468–0.472; chance = 0.500, L45), yet baselines range from 0.393 (Cell-Context Null) through 0.445–0.466 (Random SMILES) to 0.536 (Mean Global), and W-Spearman baselines range −0.124 to +0.056. The sign-accuracy reference depends on DEG up/down asymmetry. Use empirical nulls (label/gene permutation) per contrast.
- **Non-significance is not equivalence.** n = 16 with p = 0.17–0.89 against Mean Global/Random SMILES cannot establish "indistinguishable", and the Mean Global gap of about 0.07 W-Spearman may be real. Provide CIs or an equivalence test.
- **Tier 3 contrasts are not independent.** They come from 5 cohorts and share controls (7 butyrate contrasts from 4 cohorts, 6 from one GEO series). The paired sign-flip test across 16 contrasts is the very pseudoreplication the manuscript criticises elsewhere. Use cohort-level clustering or mixed models, and apply multiplicity correction. The Mode A/B tests at p = 0.011–0.013 are uncorrected.
- **Prior Collapse Index evidence is selective and partly contradicts the narrative.**
  - Caco-2: `diag_4b__sodium_phenylbutyrate` has PCI 0.178, which is low like Vorinostat, yet it failed (W = +0.056).
  - GSE200309: Vorinostat (successful) has PCI 0.455 vs target 0.181 (VN §5). This is the opposite of the "high PCI ⇒ failure" story, and it is not mentioned in the main text.
  - There is no null expectation for PCI (removing top-expressed genes is expected after normalisation/log-fold-change). Also, "ribosomal-rich" Caco-2 is asserted without a figure for the baseline fraction. The Abstract (L5) reports `62.1%–75.4%` as "housekeeping ribosomal transcripts", but that range is the Source top-200 fraction. The ribosomal fraction is 45.8%–50.9%.
- **Post-hoc framing of "pre-registered".** Metrics were changed after Gate 1 (L47), and the potency-ceiling hypothesis and the 4a–c experiments were designed *after* seeing the Gate 1 failure. No registry URL or timestamp is given. State clearly which hypotheses and analyses were pre-specified and which are exploratory. The Gemini-driven "Critic" gate is an internal LLM audit, and it should be described as such rather than as independent review.
- **Decoding choices:** `temperature = 0.7` sampling, `max_new_tokens = 512` and no 2,048 sensitivity run (L41, L109). Truncation could bias against compounds whose first emitted tokens are generic. This is listed as a limitation but not tested.
- **GSE123553 is not model-evaluated.** The Abstract's "2,510 GPU inferences spanning … 95 primary colon organoid microarrays" implies it is. It is used only as external biological grounding, with n = 3–4 donors per paired test. The organoid data also do not "verify" that the `−H1-0` call is a true inversion (L101), because HCT116 ground truth already shows +H1-0 (stat +33).
- **Tier design is thin.** Tier 1 is n = 1 (a synthetic drug in HCT116 at µM). Tier 2 is n = 0. No in-distribution *metabolite* (LCA, DCA, IPA, lactate) is tested standalone. Tier 1 vs Tier 3 is therefore confounded with compound class, dose (µM vs mM), cell line and assay, and the "three-tier" framing overstates what was tested.

---

## 2. Citation, Value-Attribution & Supplementary-Table Audit

### 2.1 Table 2 / CSV value-to-reference attribution

| Row (Table 2, L175–187) | Draft cites | CSV cites | Issue |
|---|---|---|---|
| Panobinostat, Belinostat, Vorinostat | Khan2008 (+Bradner2010) | same | Plausible. Please verify per-compound HDAC1 numbers against each paper's tables. |
| TSA, Entinostat (×2) | Bradner2010; Lauffer2013 | same | Plausible, but confirm both papers report Entinostat HDAC1 IC50 of 0.2–0.51 µM. |
| **Butyric acid, Sodium butyrate** | Bradner2010; Fellows2018 | Bradner2010; **Waldecker 2008 (PMID 18562149)** | **Draft and CSV disagree.** Waldecker is missing from `references.bib`. The PMID/DOI in the CSV (Toxicol Lett, `10.1016/j.toxlet.2008.05.003`) does not match my recollection of Waldecker's butyrate-HDAC paper, which I believe is J Nutr Biochem 2008. Verify. I doubt `Bradner2010` reports butyrate IC50 (90–1000 µM) at all. `Fellows2018` is a crotonylation paper, not an IC50 source. |
| Valproic acid | Phiel2001; Bradner2010 | same | Phiel reports about 0.4 mM inhibition. The range 400–2000 µM labelled "IC50" needs a source for the upper bound. |
| **Sodium Phenylbutyrate** | **Bradner2010** | **PMC4548981 (Kusaczuk 2015)** | **Draft and CSV disagree.** `Kusaczuk2015` is not in the bib, and its identifier is a PMC ID, not a PMID, unlike the other rows. Bradner2010 cannot support 1000–4000 µM "cellular/nuclear". |
| **Valeric acid** | **Fellows2018** | Waldecker 2008 | **Draft and CSV disagree.** Range 500–2000 µM for C5 is a "regime", not an IC50. |
| Tacedinaline | Lauffer2013 | same | The 5–25 µM "cellular" range and the 0.41–1.54 µM biochemical range are mixed in one cell. See 1(a). |
| Random Decoy | N/A | N/A | Fine. |

- **Fix for the "Verified Primary Reference" column.** Make draft, CSV and bib identical. Add `Waldecker2008` (confirm journal) and `Kusaczuk2015` to `references.bib`, or delete the claims. The "lingering mismatched PMIDs/DOIs" are the two Waldecker/Kusaczuk entries (wrong or unverifiable identifiers, and missing from the bib).
- **Mixed quantities in one column.** "Class I HDAC IC50 / Effective Range (µM)" combines cell-free HDAC1 IC50, cellular effective concentration and "mM SCFA regime". Split into three columns and cite each one.
- **Table 2 title** says "Class I HDAC IC50" while the CSV column is `hdac1_ic50_*`. HDAC1 alone is not "Class I" (HDAC1/2/3/8).

### 2.2 In-text citation mismatches (likely)

- **`Kugathasan2017`** (L13, L101). This is the pediatric Crohn's RISK-cohort course-prediction paper. It does not support "anti-TNF-refractory mesenchymal niches … sensitive to HDAC modulation" or a "UC and stricturing CD mucosal atlas". Replace it with an atlas or stromal-niche citation (`Koplev2026` alone may suffice).
- **`Grouls2022`** (L109) is cited for "immortalized Caco-2 cells exhibit impaired mitochondrial butyrate oxidation". That paper is on iPSC-derived epithelium. Cite a Caco-2 metabolism source.
- **`Li2026`** (L17) for HTS ceiling: see 1(a). **`Kendiukhov2026`** (L17, L45) is about attention-derived edge scores, which is a poor fit for "baseline mean/variance predicts DE susceptibility". **`VelezArce2025`** (PyTDC, L15) is a poor fit for virtual-cell foundation models.
- **`Vancamelbeke2019`** (L13) is about barrier function and cytokines. I doubt it supports "TNF-α down-regulates MCT1 and blunts butyrate oxidation". **`ParadaVenegas2025`** (L101, "experimental IBD models") describes human monocyte/macrophage work.
- **`Liu2025`** is cited for Geneformer/scGPT/GEARS (L15). Cite the primary papers.
- **`Mane2026`** (a Zenodo record on "Modality Siloing … Drug Repurposing") is the only citation for CellGemma, its architecture, its mean-delta vectors and its Stage-2 decoder (L15, L45). Cite the model card, the Google technical report and Gemma, and give the HF revision hash.

### 2.3 Missing primary citations

- **Datasets.** Only 3 of 7 GEO series have primary papers in the bib (GSE200309 `Grouls2022`, GSE135428 `Trapecar2020`, GSE123553 `FerrerPicon2020`). **GSE298547, GSE198478, GSE312490 and GSE228409 have no citation.** `Grouls2022; Trapecar2020` are attached to all six cohorts at L27.
- **Training corpora.** Tahoe-100M, SciPlex 3 (Srivatsan 2020), LINCS L1000 (Subramanian 2017) and EmeraldBay.
- **Methods.** PyDESeq2, limma/limma-trend, RDKit, Brainarray/GC-RMA, Benjamini–Hochberg, Morgan/ECFP, and Kendall's W / Jaccard. Mode B `mean_delta_global` is also uncited.

### 2.4 BibTeX hygiene (`references.bib`)

- Header comment (L1–3) references internal files. Delete it.
- **Truncated author lists** (`and others`) in Zhou2026, Hinrichsen2021, Fellows2018, Singh2019, Fu2019, Kugathasan2017, Koplev2026, Lauffer2013. Expand all of them for the final version.
- **Missing volume/pages/article numbers:** Fellows2018 (Nat Commun 9:105), Singh2019 (10:89), Fu2019 (Cell 176), Hinrichsen2021 (Cell Metab 33), Eshleman2024 (Immunity 57), Vancamelbeke2019, Kugathasan2017, Miller2026, Li2026, Koplev2026. `Khan2008` has no `pmid` although the CSV gives 18076639.
- **Preprints typed as `@article`** with `journal = {bioRxiv}/{Research Square}`. Use `@misc` or `@unpublished`, or add `eprint`/`archivePrefix`. Check whether any 2025–26 preprints (Fouché, Liu, Nicol, Zhou, Lin) have since been published.
- `Kugathasan2017`: DOI is lowercase and the title braces are fine. Some entries use `{\\"e}` escapes, so run a `biber`/`bibtex` pass to confirm there are no warnings. The bib was not compiled in this review.

---

## 3. Statistical & Numerical Consistency Check

**Verified as matching VN (no action):** Table 1 Part A and Part B (all rows). The Tier 3 means in the Abstract. Vorinostat 10/10 means (butyrate 0.524→0.754, +0.059→+0.501; propionate 0.460→0.656, −0.075→+0.355). The 2×2 pooled and per-cohort effect sizes and shares. The PCI and ribosomal fractions. The Entinostat 1 vs 5 µM table. Table 2 SignAcc, W-Spearman and Kendall's W (against the CSV). Rho = −0.200. The control-split arithmetic (16/21, 5/21, 58 splits) and the contrast tallies (7+3+3+3 = 16 Tier 3).

**Discrepancies and risks:**

| # | Location | Issue |
|---|---|---|
| 1 | Abstract L5 | `62.1%–75.4%` is described as ribosomal housekeeping transcripts. It is the Source top-200 fraction. Ribosomal is 45.8%–50.9% (L81). |
| 2 | Abstract L5 | "2,510 GPU inferences spanning … 95 primary colon organoid microarrays": microarrays were not inferred on. |
| 3 | Abstract L5; L77 | `92.8%–99.0%` blends W-Spearman (92.8, 95.9) and SignAcc (93.4, 99.0) shares into one range. State the metric. |
| 4 | L198 vs L73/VN §8 | Supp. S4 says **64** cross-platform pairs. Results and VN say **n = 16**. |
| 5 | L71 | Two different contrasts both given as `−0.205` (check copy error). |
| 6 | L65 | The 1 µM Entinostat was run in 2 modes (A, Tahoe), but the sentence reads as if all four modes applied to both doses. Say so. |
| 7 | Table 1 B, VN, L67–L79 | Sign prefix `+` on **accuracies** (`+0.470`) is meaningless. Accuracies should be unsigned (Part A already is). Remove `+` for SignAcc/Jaccard/W and `nan`/`+nan` from VN. |
| 8 | L67, "identical null outcomes across Mode A, L1000, SciPlex" | Table 1B lists only 15 selected rows. Mode A vs Mean Global, L1000/SciPlex vs Random SMILES and Cell-Context Null are missing. Present the complete 4 modes × baselines × metrics grid, or reword. |
| 9 | L67 | `Cell-Context Null` W-Spearman in Mode B Tahoe is p = 0.076 (n.s.). The text says "outperformed" using only SignAcc. State both. |
| 10 | L101 | "66%–92%": see 1(d)(4). Provide the definition and the denominator. |
| 11 | L81 vs VN | Kendall's W for Caco-2 butyrate takes three values: 0.818 (L81, Fig 3B), 0.809 (VN §5 target), 0.828 (BB, §4). Clarify what each averages over. |
| 12 | L55, Fig 4 | "12 compounds" counts butyric acid and sodium butyrate (same molecule) separately. The count is 11 unique molecules (or 13 arms). Make it consistent in L55, L85, L226, L228 and Table 2's title. |
| 13 | Table 2 L181 | Prompt dose `7500`† is a mean of 5000 and 10000, not a dose anyone prompted. Show both rows or "5000/10000". |
| 14 | Undefined | SignAcc@50 denominator. If fewer than 50 genes are emitted or GT-significant genes are fewer than 50, how is the denominator defined? ("interleaved" is not defined.) Confirm ties and zero-GT-stat genes. |
| 15 | L77–81, L71–73 | Many cited numbers do not appear in VN despite its "ALL numbers MUST match" header: Jaccards (0.522, 0.046, 0.582, 0.038, 0.016, 0.061), Systema margins and MRR, GSE312490 values, Fig 2B sentinel stats, Vor 5000 µM Pathway NES, 61–74% single-split PCI, organoid t-ranges, 54.5–94.5% sub-ranges and the `Fisher OR@50 = 2.76` example. Extend VN so every in-text number is traceable. |
| 16 | L65 | "collapsed slightly *below* random expectation" while Random SMILES (Mode A) has SignAcc 0.466 and the Tier 3 value is 0.470. The wording is inconsistent with the table. |
| 17 | L67, L89 | Stray backticks (`$p = 0.1998`$ in L67 and `$p = 0.0233`$) break math/code rendering. |
| 18 | Units | `uM`, `µM`, `5000 uM` vs `5 mM` are mixed throughout. Use one convention (µM, or mM for ≥1 mM). |
| 19 | Terminology | `W-Spearman`, `W-r` (VN) and `Kendall's W` all abbreviate to "W". Rename (e.g. wρ and Kendall's W). |
| 20 | L53 | "No pseudoreplicated p-values … were computed" vs "paired permutation across n = 16 contrasts" for Tier 3 (see 1(e)). Apply one consistent standard. |

---

## 4. Prose, Readability, and "AI-Draft" Artifacts

1. **Backtick overuse is pervasive.** Numbers, units, ordinary words and drug names are all in code font: `` `2,510` ``, `` `24 h` ``, `` `1 mM` ``, `` `Vorinostat` ``, `` `Caco-2` ``, `` `Tier 3` ``, `` `R = 5` ``. Roughly 90% of the backticks in D must be removed before PDF compilation. Reserve code font only for software identifiers, SMILES, gene symbols if desired, and prompt field names (`Source:`, `Drug SMILES:`). Also fix the HTML-escaped sequences (`\u003cturn|\u003e`, `&`, `\u0026`) in L41 and L47 and write the literal characters.
2. **Over-dense parentheticals.** Examples are L27 (cohort inventory), L55 (Sub-Experiment 4b), L65, L67, L71, L79, L81, L89 and Table 2's "Training Corpora (Max Dose)" cell. Split these into short sentences, move the cohort inventory to a table (cohort × cell line × metabolite × dose × time × n contrasts), and move the sentinel-gene statistics to the supplement.
3. **Abstract (L5) is ~270 words of nested numbers.** Reduce to: question, design, 3–4 headline numbers, two caveats, conclusion. Remove "paradoxically", "tokens drive 92.8%–99.0%" and the ceiling claim as a causal statement.
4. **Redundant hedging and intensifiers.** "Crucially", "Notably", "Moreover", "Strikingly"-type openers appear in most paragraphs (L17, L47, L71, L81, L87, L97). Phrases such as "stark contrast", "head-on collision", "shattered", "sobering translational safeguard", "forensic audit", "demonstrates zero SMILES permutation invariance" and "deterministic attractor degeneration" are rhetorical, and "demonstrates/establishes/proves" outruns the n = 1/n = 2 evidence. Replace with neutral, quantified statements.
5. **Repetition.** The same facts (n = 1 Tier 1, n = 0 Tier 2, `16/21` fallback, `0/16`, the 5000 µM reuse of BB, the Entinostat/Tacedinaline mismatch) are restated in Methods, Results, Limitations, Table notes and Conclusion. State each once, and keep the full caveat in the Limitations.
6. **Internal project jargon leaks.** "Gate 1", "PIVOT-B", "Stage-Gate", "NO-GO", "Critic", "Mode A/Mode B Tahoe", "mode_b_tahoe", `tier1_exact_in_dist`, "Table A/Table B", `deg_df`, `baseline_var_rank` and repo paths in figure titles and supplementary tables mean nothing to outside readers. Define or remove. Table 1 Part A should use human labels ("Mode B, Tahoe shift"), not code identifiers.
7. **Narrative scope.** The unrealised 51,000-inference IBD atlas (Abstract-adjacent L19, L101, §4.2) is project history, not a result. Reduce to one sentence in Discussion. The "Future Directions" paragraph (L117) prescribes 3D graph encoders and "mandatory" benchmark rules that the data do not test.
8. **Unclear or odd phrases:** "compound two-stage bottleneck" (L97); "mathematical spurious correlation" (L17); "consensus … mechanically subtracting" (L105); "unsigned DE-magnitude metrics" explained twice (L47, L105). Fix the remaining `Mode`, `Tier`, `Tier 1` formatting inconsistencies (e.g. bold used mid-sentence in L35, L53, L71, L89).
9. **Length.** Methods §2.3–2.5 and Results §3.3 carry far more detail than a reader needs in the main text. Move the metric definitions, the baseline-fallback details and the tokenisation probes to the supplement.

---

## 5. bioRxiv Submission Readiness Gaps

- **Title page:** no authors, affiliations, ORCIDs, corresponding author or e-mail. The Acknowledgments say "The authors thank…" with no authors listed.
- **Competing interests:** none stated. Disclose relationships to Google/CellGemma/Gemma. Disclose the use of LLM tools (Antigravity/Gemini Critic audits and any drafting assistance) per bioRxiv/ICMJE guidance.
- **Funding statement** and **author contributions** (CRediT) are absent. Compute (Colab A100, 3.19 CU for diagnostics) should be acknowledged.
- **Ethics / data-use statement:** public human data (GEO). State consent and IRB handling as reported by the source studies, and the Gemma/CellGemma licence terms and gating.
- **Code and data URLs:** "this open repository" has no URL, tag, commit hash or archived DOI (Zenodo). Provide a persistent DOI and a release tag. Specify the model revision (HF commit hash), package versions, seeds, and the exact CellGemma prompt files.
- **Inference outputs are not public as described.** Project rules keep JSONL outputs out of Git (Drive/SSD only). If readers cannot obtain the 2,510 inference outputs and the per-contrast metric tables, the quantitative claims are not reproducible. Deposit them (Zenodo/Figshare) and say so in Data Availability.
- **Supplementary files:** S1–S6 point to repo `docs/*.md` and CSVs, not to submittable files. Provide numbered PDF/XLSX/CSV supplements with legends. S2 and S3 cite `manuscript/source_data/*.csv`, and S1 (`docs/METABOLITE_OVERLAP_AUDIT.md`) is a Markdown audit file. Add a data dictionary for every column (e.g. the CSV's `potency_regime`, `active_at_le_10uM`). Fix the 16 vs 64 pair count (S4).
- **Pre-registration:** provide the registry URL/OSF DOI, timestamp and the list of deviations (metric corrections after Gate 1, post-hoc 4a–c).
- **Figures:** legends carry repo file paths, "displayed 0.47" rounding notes and colour codes. Move colour/marker descriptions into the figure, give panel letters and units, and embed figures in the PDF (the review did not inspect them).
- **Reference list:** see §2 (missing primary citations, the CellGemma model reference, expanded authors).
- **Reporting:** add a compute/seed table, the exact subsets used in Tahoe-100M/L1000, and a statement of limitations on generalisation to other foundation models (this is a single-model study of CellGemma). The title should say "CellGemma", not "Single-Cell Perturbation Foundation Models".

---

## 6. Prioritized Actionable Fix List

### Must-Fix Before bioRxiv

1. **Add the missing 2×2 cell (butyric acid name + butyrate SMILES at 5 µM), or remove the "causal" language and the `92.8%–99.0%` figure from the Abstract** (Abstract L5; §2.5 L53; §3.3 L77; Fig 3A; Limitations L109). Define "SMILES Share" and report it with the interaction term included.
2. **Reframe the potency-ceiling claim as a hypothesis consistent with a post-hoc ladder.**
   - Retitle §3.4 and Fig 4, and soften L89, L97, L115 and the Abstract final sentence.
   - Either add a potent unseen HDACi and/or a µM-dosed acid arm, or state that potency and corpus membership are confounded.
   - Provide direct analysis of the L1000/SciPlex valproate/phenylbutyrate training profiles, or delete "indistinguishable from vehicle noise" (L89).
3. **Fix the Entinostat/Tacedinaline comparison.**
   - Rank every compound against the same ground truth, or remove the Entinostat-vs-Tacedinaline argument (L85–87, Table 2, Fig 4A).
   - Correct the §3.4 claim "against epithelial butyrate ground-truth DEGs" (L85) to match the CSV `eval_context` (Entinostat vs its own HCT116 truth).
   - Apply a consistent potency metric: Tacedinaline's HDAC1 IC50 (0.41–1.54 µM) overlaps Entinostat's, so the classification rule at L89 and the CSV column must be redefined.
4. **Reframe the Vorinostat 10/10 result as an oracle-prompt comparison.**
   - Add a negative-control in-distribution non-HDAC drug prompt.
   - Report the full 16-contrast win table (including the 6 non-HDACi contrasts) and per-baseline pairwise counts.
   - Check the duplicated `−0.205` (L71).
   - Remove "stores an accurate mechanism-specific representation in its weights" (L73, L101) and "Representation-to-Mechanism Decoupling" from the title unless a representation-level analysis is added.
5. **Correct factual attribution errors:**
   - Abstract L5: ribosomal vs Source top-200 range.
   - Abstract L5: "inferences spanning … microarrays".
   - L198: 64 vs 16 pairs.
   - Table 2 and CSV reference columns (Waldecker, Kusaczuk, Fellows2018, Bradner2010) must match, and the missing bib entries must be added (§2.1).
   - Replace `Kugathasan2017`, `Grouls2022` (Caco-2 claim) and `Li2026` (HTS ceiling) at L13, L17, L101 and L109.
6. **Statistics:** replace the "chance = 0.5" framing with empirical nulls. Cluster by cohort or apply a mixed model for the n = 16 tests, and add multiplicity correction and CIs/equivalence bounds. Present the full baseline grid (Table 1B, L67) and state the SignAcc@50 denominator.
7. **Add the inference-accounting table** (2,060 + 450 = 2,510 by arm and mode; explicitly state VV is reused). Reconcile "90 conditions" (L53).
8. **Add the missing primary citations** for 4 of 7 GEO series, the training corpora, CellGemma/Gemma, PyDESeq2, limma, RDKit and Brainarray (§2.3).
9. **State exactly what was pre-registered vs post hoc,** with a registry link (Abstract L5, L19, §2.4 L47, §4.2 L101).
10. **Supply title-page metadata, COI/LLM-use disclosure, funding, contributions, code and data DOIs, and public deposition of inference outputs** (§5).

### Strongly Recommended

11. Reframe or add an analysis of the Prior Collapse Index: provide a null expectation, discuss that GSE200309 Vorinostat has PCI 0.455 vs target 0.181, and discuss Caco-2 sodium phenylbutyrate (PCI 0.178, failed) (L81, L105, Fig 3C, VN §5).
12. Report nearest-neighbour Tanimoto and in-corpus analogues (valproate, phenylbutyrate, oleic acid) for all Tier 3 compounds, and qualify "strict zero-shot" (L35, Abstract).
13. Add a short decoding sensitivity (greedy, or `max_new_tokens = 2048` on a subset) or cut the "sparse token generation" claims to what was tested (L41, L47, L109).
14. Rename the Tier 1/2/3 framing or add standalone in-distribution *metabolite* contrasts. At minimum, acknowledge that Tier 1 vs Tier 3 is confounded with class, dose, cell line and assay (L65, Table 1).
15. Qualify claims from the organoid data (n = 3–4 donors; microarray; L73, L101). Delete "verifying that the −H1-0 call represents a true mechanistic inversion rather than a malignant cell-line artifact".
16. Soften the HDAC attribution for SCFAs (L71) and add alternative pathways. Add propionate-specific evidence or drop it.
17. Split the Table 2 IC50 column into biochemical IC50 / cellular effective range / literature regime, each with a citation. Make the `active_at_le_10uM` column boolean and add a separate regime column.
18. Make VN comprehensive (see §3, item 15) and regenerate D numbers from it.
19. Reduce the Abstract to about 200 words (L5). Move the cohort inventory (L27) into a table. Reduce the Methods/Results volume as in §4.
20. Cut the narrative around the cancelled 51,000-inference atlas to one sentence (L19, L101), and temper the Future Directions (L117).

### Minor Polish

21. Strip backticks from ordinary numbers, units, drug names, cohorts and tier names throughout. Fix the escaped characters (`\u003c`, `\u0026`) in L41/L47 and the stray backticks in L67 and L79.
22. Normalise units (µM/mM) and remove `+` signs from accuracies, Jaccards and Kendall's W (Table 1B, L65–67, VN).
23. Replace code identifiers (`mode_b_tahoe`, `tier1_exact_in_dist`) with readable labels in Tables 1–2; define or remove "Gate 1", "PIVOT-B" and "Table A/B".
24. Rename the three "W" metrics (W-Spearman / W-r / Kendall's W).
25. Remove the repo paths from figure titles. Remove the "[displayed 0.47]" rounding notes from legends L209–221.
26. Fix the unique-compound counts (11 vs 12 vs 13 arms) at L55, L85, L226, L228 and the Table 2 title.
27. Clean `references.bib`: remove the header comment, expand `and others`, add volume/pages, convert preprints to `@misc`/`@unpublished` with eprint fields, and check whether preprints have since been published.
28. Remove duplicated Limitations/Methods text (e.g. L53 vs L109; L49 vs L109).
29. Replace rhetorical phrasing ("sobering", "head-on collision", "shattered", "forensic", "Crucially") with neutral wording, and reduce use of bold mid-sentence.
30. Make the title and keywords match the scope: one model (CellGemma), one class of metabolites, one organ.
