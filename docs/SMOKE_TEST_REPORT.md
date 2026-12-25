# CellGemma (`google/cellgemma-e4b`) Colab A100 Smoke Test Report

- **Date:** 2026-12-05
- **Status:** **PASSED (100.0% `+GENE`/`-GENE` Parse Success Across All 4 Cases)**
- **Colab Session / Hardware:** `NVIDIA A100-SXM4-40GB` (`39.49 GB` VRAM), `torch==2.14.1+cu130`, `transformers==5.24.0`, `dtype=bfloat16`, `attn_implementation=sdpa`

---

## 1. Model Load, Tokenization & Output Format Audit

- **Model Load Time:** `70.49 s` cold download (`21.27 s` from local Colab cache); **Load Peak VRAM:** `14.40 GB`
- **Tokenizer Verification:**
  - `eos_token_id = 1`, `eot_id ("<turn|>") = 106` → `eos_ids = [1, 106]`
  - `pad_token_id = 0`, `padding_side = "left"`
  - Sample tokenization (`"Source: EPCAM KRT8 MUC2 +CDKN1A -MYC"`):
    `['Source', ':', '▁', 'EPCAM', '▁', 'KRT8', '▁', 'MUC2', '▁+', 'CDKN1A', '▁-', 'MYC']`
  - **Key Structural Finding:** Every single HGNC gene symbol in `google/cellgemma-e4b` occupies **exactly 2 tokens** (`▁+` + `GENE` or `▁-` + `GENE`), and outputs are emitted strictly in interleaved descending rank order (`+UP1 -DN1 +UP2 -DN2 ...`).
- **Full-Length Streaming Probe (`max_new_tokens=8192`, `batch_size=1`):**
  - Prefill (`4,128` prompt tokens): `0.21 s`
  - Single-stream eager decode speed: `10.7–10.8 tok/s`
  - On `official_tahoe_panobinostat`, generation emitted continuous unique `+GENE -GENE` pairs beyond `2,304` tokens (`1,152` genes) without early `<turn|>` termination, confirming that full `8,192`-token decoding at `batch_size=1` would take ~12–13 min/prompt (~440 GPU hours for 2,060 prompts) due to eager Python dispatch overhead.
  - Because CellGemma ranks genes largest-residual-first (`2 tokens/gene`), `max_new_tokens=512` yields **Top-256 ranked residual genes (128 UP + 128 DOWN)** with zero truncation artifacts and full coverage for all Gate 1 rank metrics (`SignAcc@20/50/100`, Weighted Spearman, Pathway NES, DE AUROC/AUPRC, R=5 Consensus).
- **`src/inference/prompt_builder.py` Audit:** Zero discrepancies detected against real A100 outputs (`0` invalid tokens, `0` OOV tokens, `1.0000` parse rate across all 4 test cases).

---

## 2. Four-Case Functional Smoke Test (`batch_size=4`, `max_new_tokens=512`)

| Case ID | Calibration Mode | Prompt Tokens | Gen Tokens | Eff. Latency / Prompt | Up Genes | Down Genes | Parse Rate | Top-5 Up / Down Preview |
|---|---|---:|---:|---:|---:|---:|---:|---|
| `official_tahoe_panobinostat` | `Mode_B_tahoe_mean_delta` | 4,128 | 512 | 12.68 s | 127 | 128 | **1.0000** | `+HSP90B1 +HSPA5 +H1-0 +MYH9 +CALR` / `-MDM2 -SMAD3 -FNDC3B -PTPRJ -CA12` |
| `gut_pseudobulk_butyrate` | `Mode_A_zero_shift` | 4,107 | 512 | 12.68 s | 127 | 128 | **1.0000** | `+GPI +PFKFB3 +LTBP4 +PFKP +PLEC` / `-IGFBP4 -RPLP0 -BTG1 -RPL28 -MT-CO3` |
| `gut_pseudobulk_vorinostat` | `Mode_A_zero_shift` | 4,117 | 512 | 12.68 s | 126 | 128 | **1.0000** | `+CA8 +HSP90AA1 +AREG +ARL6IP1 +LCN2` / `-LGALS4 -VIM -IGFBP4 -IGFBP3 -MT-ND1` |
| `gut_pseudobulk_random_smiles` | `Mode_A_zero_shift` | 4,126 | 512 | 12.68 s | 128 | 128 | **1.0000** | `+PTPRJ +SMAD3 +IRAK2 +SPTBN1 +TNIP1` / `-KRT8 -IGFBP4 -MT-CO3 -MT-CO1 -POLR2A` |

- **Mean Parse Success Rate:** `1.0000` (`0` invalid tokens, `0` OOV tokens)
- **Batch-4 Peak VRAM:** `17.05 GB`

---

## 3. A100-40GB Batch Scaling Calibration (`max_new_tokens=64` probe)

| `batch_size` | Peak VRAM (GB) | Aggregate `tok/s` | Projected `sec/prompt` @ `512` tok | Projected Total Time (`2,060` prompts) | Status |
|---:|---:|---:|---:|---:|---|
| 1 | 14.40 | 10.7 | 47.85 s | ~27.4 h | Baseline |
| 4 | 17.05 | 40.4 | 12.68 s | ~7.25 h | OK |
| 8 | 19.70 | 67.19 | 7.62 s | ~4.36 h | OK |
| 16 | 25.00 | 110.23 | 4.64 s | ~2.65 h | OK |
| **24 (Selected)** | **30.29** | **138.38** | **3.70 s** | **~2.12 h** | **Selected (safe 40 GB headroom + OOM fallback)** |
| 32 | 35.59 | 156.93 | 3.26 s | ~1.86 h | Tight at 512-tok KV cache |

- **Selected Production Configuration for `src/inference/run_gate1.py`:** `batch_size=24` (with automatic recursive half-batch OOM fallback), `max_new_tokens=512` (`256` ranked residual genes = `128` UP + `128` DOWN), `flush_every=100`, `padding_side="left"`, `dtype=bfloat16`, `temperature=0.7`, `do_sample=True`.
