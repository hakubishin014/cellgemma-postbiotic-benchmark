# Metabolite Training-Distribution Overlap Audit (In-Distribution vs Zero-Shot)

- **Audit Date:** 2026-12-04
- **Model Audited:** `google/cellgemma-e4b` (small-molecule fine-tuning datasets: Tahoe-100M, EmeraldBay, LINCS L1000, SciPlex 3)
- **Matching Criteria:** RDKit Canonical Isomeric SMILES, full 27-char InChIKey, 14-char InChIKey connectivity block (including salt/counterion-stripped parent fragment to catch sodium/HCl salts), and normalized compound name.

## 1. Reference Training Datasets Checked

| Dataset | Source | Unique Compound Records Parsed |
|---|---|---:|
| **Tahoe-100M** | `tahoebio/Tahoe-100M` (`metadata/drug_metadata.parquet`) | 379 |
| **EmeraldBay** | `tahoebio/EmeraldBay` (`metadata/drug_metadata.parquet`) | 27 |
| **LINCS L1000** | NCBI GEO `GSE92742` + `GSE70138` (`pert_info.txt.gz`, `trt_cp`) | 21295 |
| **SciPlex 3** | NCBI GEO `GSE139944` (`GSM4150378_sciPlex3_A549_MCF7_K562_hashTable_metadata.txt.gz`) | 188 |

## 2. Summary (20 Gut Microbial Metabolites)

- **In-Distribution (present in ≥1 CellGemma small-molecule training dataset):** 7 / 20
- **True Zero-Shot (absent from all 4 CellGemma small-molecule training datasets):** 13 / 20
- **Critic Audit Implication:** Per `RESEARCH_PLAN.md` Section 5 (Audit Item #2), Gate 1 and Phase 3–5 analyses MUST report performance separately for **In-Distribution** vs **Zero-Shot** metabolites so accuracy is never confounded by training-set memorization.

## 3. Complete Overlap Matrix (20 Metabolites + 4 Controls)

| ID | Name | Role / Category | InChIKey | Status | Matched Datasets | Match Evidence (Reference Names) |
|---|---|---|---|---|---|---|
| `butyrate` | Butyric acid | metabolite / SCFA | `FERIUCNNQQJTOY-UHFFFAOYSA-N` | **zero_shot** | None | — |
| `propionate` | Propionic acid | metabolite / SCFA | `XBDQKXXYIPTUBI-UHFFFAOYSA-N` | **zero_shot** | None | — |
| `acetate` | Acetic acid | metabolite / SCFA | `QTBSBXVTEAMEQO-UHFFFAOYSA-N` | **zero_shot** | None | — |
| `valerate` | Valeric acid | metabolite / SCFA | `NQPDZGIKBAWPEJ-UHFFFAOYSA-N` | **zero_shot** | None | — |
| `ipa` | Indole-3-propionic acid | metabolite / tryptophan_metabolite | `GOLXRNDWAUTYKT-UHFFFAOYSA-N` | **in_distribution** | l1000 | **l1000** (exact_inchikey/exact_smiles/inchikey_connectivity/parent_connectivity: VP-20629) |
| `iaa` | Indole-3-acetic acid | metabolite / tryptophan_metabolite | `SEOVTRFCIGRIMH-UHFFFAOYSA-N` | **zero_shot** | None | — |
| `i3a` | Indole-3-carboxaldehyde | metabolite / tryptophan_metabolite | `OLNJUISKUQQNIM-UHFFFAOYSA-N` | **zero_shot** | None | — |
| `ila` | Indole-3-lactic acid | metabolite / tryptophan_metabolite | `XGILAAMKEQUXLS-UHFFFAOYSA-N` | **zero_shot** | None | — |
| `kynurenic_acid` | Kynurenic acid | metabolite / tryptophan_metabolite | `HCZHHEIFKROPDY-UHFFFAOYSA-N` | **zero_shot** | None | — |
| `lca` | Lithocholic acid | metabolite / secondary_bile_acid | `SMEROWZSTRWXGI-HVATVPOCSA-N` | **in_distribution** | l1000 | **l1000** (exact_inchikey/exact_smiles/inchikey_connectivity/name_match/parent_connectivity: lithocholic-acid) |
| `3_oxolca` | 3-Oxolithocholic acid | metabolite / secondary_bile_acid | `KIQFUORWRVZTHT-OPTMKGCMSA-N` | **zero_shot** | None | — |
| `isoallolca` | Isoallolithocholic acid | metabolite / secondary_bile_acid | `SMEROWZSTRWXGI-XBESLWPFSA-N` | **in_distribution** | l1000 | **l1000** (inchikey_connectivity/parent_connectivity: lithocholic-acid) |
| `dca` | Deoxycholic acid | metabolite / secondary_bile_acid | `KXGVEGMKQFWNSR-LLQZFEROSA-N` | **in_distribution** | l1000 | **l1000** (exact_inchikey/exact_smiles/inchikey_connectivity/name_match/parent_connectivity: deoxycholic-acid) |
| `udca` | Ursodeoxycholic acid | metabolite / secondary_bile_acid | `RUDATBOHQWOJDD-UZVSRGJWSA-N` | **in_distribution** | l1000 | **l1000** (inchikey_connectivity/parent_connectivity: chenodeoxycholic-acid, chenodiol, urosiol) |
| `l_lactate` | L-Lactic acid | metabolite / organic_acid | `JVTAAEKCZFNVCJ-REOHCLBHSA-N` | **in_distribution** | tahoe | **tahoe** (parent_connectivity: Lactate (calcium)) |
| `succinate` | Succinic acid | metabolite / organic_acid_proinflammatory_comparator | `KDYFGRWQOYBRFD-UHFFFAOYSA-N` | **zero_shot** | None | — |
| `putrescine` | Putrescine | metabolite / polyamine | `KIDHWZJUCRJVML-UHFFFAOYSA-N` | **zero_shot** | None | — |
| `spermidine` | Spermidine | metabolite / polyamine | `ATHGHQPFGPMSJY-UHFFFAOYSA-N` | **in_distribution** | l1000 | **l1000** (exact_inchikey/exact_smiles/inchikey_connectivity/name_match/parent_connectivity: spermidine) |
| `gaba` | Gamma-aminobutyric acid | metabolite / neuroactive_metabolite | `BTCSSZJGUNDROE-UHFFFAOYSA-N` | **zero_shot** | None | — |
| `urolithin_a` | Urolithin A | metabolite / polyphenol_metabolite | `RIUPLDUFZCXCHM-UHFFFAOYSA-N` | **zero_shot** | None | — |
| `vorinostat` | Vorinostat (SAHA) | control / control | `WAEXFXRVDQXREF-UHFFFAOYSA-N` | **in_distribution** | l1000 | **l1000** (exact_inchikey/exact_smiles/inchikey_connectivity/name_match/parent_connectivity: vorinostat) |
| `dmso` | Dimethyl sulfoxide | control / control | `IAZDPXIOMUYVGZ-UHFFFAOYSA-N` | **zero_shot** | None | — |
| `random_smiles_control` | N,N,2,4-Tetramethylpentanamide (Structure-Shuffle Decoy) | control / control | `HAEIQODCCIRPHL-UHFFFAOYSA-N` | **zero_shot** | None | — |
| `cell_context_null` | Cell-Context-Null (Source Gene Rank Shuffle) | control / control | — | **not_applicable** | None | — |
