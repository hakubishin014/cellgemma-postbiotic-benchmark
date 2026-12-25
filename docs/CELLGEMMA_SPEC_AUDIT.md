# CellGemma (`google/cellgemma-e4b`) Official Specification Audit

- **Audit Date:** 2026-12-04
- **Primary Sources Verified Directly from Hugging Face:**
  - `https://huggingface.co/api/models/google/cellgemma-e4b`
  - `https://huggingface.co/google/cellgemma-e4b/raw/main/README.md`
  - `https://huggingface.co/google/cellgemma-e4b/raw/main/config.json`
  - `https://huggingface.co/google/cellgemma-e4b/raw/main/generation_config.json`

---

## 1. Repository & Model Architecture Metadata
- **Model ID:** `google/cellgemma-e4b`
- **License / Access:** `apache-2.0`, `gated: false`, `private: false` (no gated HF agreement required)
- **Architecture:** `Gemma4ForCausalLM` (`model_type: gemma4_text`, base: `google/gemma-4-E4B-it`)
- **Parameters & Precision:** 4.5B effective / 8B total (with Per-Layer Embeddings), 42 layers, sliding window 512, context length 16K, `dtype: bfloat16`
- **Vocabulary Size:** `282,240` (base Gemma 4 tokenizer extended with ~20K single-token human protein-coding gene symbols)
- **Transformers Version Note:** `config.json` and `generation_config.json` record `"transformers_version": "5.18.0.dev0"`. Colab runners must upgrade `transformers` (and install from latest release / git if needed for `gemma4_text` support) before loading the checkpoint.

---

## 2. Bundled Repository Files & Decoders
- **Model weights:** `model-00001-of-00003.safetensors` through `model-00003-of-00003.safetensors` + `model.safetensors.index.json`
- **Reference JSONs:**
  - `controls_sample.json`: official sample control cells keyed by dataset name (e.g., `tahoe`, `k562`)
  - `kg_sentences.json`: WikiCrow / knowledge-graph gene descriptions required for `Gene knockdown:` and cytokine perturbation descriptions
- **Pretrained Stage-2 `ExpressionDecoder` Directories (`decoders/<dataset>/`):**
  Each directory contains `config.json`, `mean_delta_global.json`, and `model.safetensors`:
  - **Small molecules (4):** `tahoe`, `l1000`, `emeraldbay`, `sciplex`
  - **CRISPR genetic perturbations (6):** `hepg2`, `jurkat`, `k562`, `rpe1`, `vcc`, `norman`
  - **Cytokines & clinical cohorts (3):** `parse`, `dong`, `tisch`

---

## 3. Character-Level Diff Audit Against Previous `configs/cellgemma_prompt.yaml`

| Item | Previous `configs/cellgemma_prompt.yaml` | Official `google/cellgemma-e4b` `README.md` | Resolution |
|---|---|---|---|
| **Section delimiters** | Single newline (`\n`) between Preamble, Perturbation, `Source:`, and `Mean Global prediction:` | **Double newline (`\n\n`)** (`f"{PREAMBLE}\n\n{perturbation_text}\n\nSource: ...\n\nMean Global prediction: ...\nTarget: "`) | **Fixed** to exact `\n\n` delimiters |
| **`Target:` termination** | `Target: <turn|>` (exact) inside YAML block scalar | `Target: ` directly followed by `<turn|>\n<|turn>model\n` with **no newline** between `Target: ` and `<turn|>` | **Fixed** using explicit quoted string templates (`prompt_body_template` + `turn_wrapper_template`) |
| **EOS / PAD token IDs** | Omitted `<turn|>` EOS token | Explicitly sets `eot_id = tokenizer.convert_tokens_to_ids("<turn|>")`, `eos_token_id=[tokenizer.eos_token_id, eot_id]`, `pad_token_id=tokenizer.pad_token_id` | **Fixed** in `configs/cellgemma_prompt.yaml` and `src/inference/` |
| **Gene knockdown format** | `Gene knockdown: {gene_symbol}\n{kg_description}` | `Gene knockdown: {kg_sentence}` (from `kg_sentences.json`, no bare symbol line) | **Fixed** |
| **Cytokine format** | Not specified | `{gene_symbol} {kg_sentence}` (gene symbol + knowledge-graph sentence from `kg_sentences.json`) | **Added** |
| **`generation_config.json` vs Eval** | Listed `temperature: 0.7` only | `generation_config.json` has `temperature=1.0, top_k=64, top_p=0.95`; official evaluation overrides `do_sample=True, temperature=0.7, max_new_tokens=8192` | **Documented** & enforced in runner |
| **`Mean Global prediction:` formula** | Not explicitly written | `baseline = np.maximum(0.0, ctrl_expr + mean_vec)` using `decoders/<dataset>/mean_delta_global.json`, then top-1,000 expressed genes (`v[i] > 0`, descending) | **Added** (`mean_global_formula`, `exclude_zero_expression_genes: true`) |
| **Small-molecule training sets** | Referenced Tahoe / L1000 / SciPlex | Actually 4 datasets: **Tahoe-100M, SciPlex 3, EmeraldBay, LINCS L1000** | **Added `emeraldbay`** to bundled decoders and Task 0.3 overlap audit |

---

## 4. Official Reference Code Verified
- **Preamble (verbatim):**
  > `Examine how the single-cell sample, captured in 'Source:', responds transcriptionally to the perturbation under the stated experimental conditions. You are given the dataset-wide average prediction in 'Mean Global prediction:' and you need to predict the residual from that mean to the true final expression.`
- **Tokenization:** `tokenizer(f"<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n", return_tensors="pt", add_special_tokens=False)`
- **Output Parsing:** Split generated text on whitespace; tokens starting with `+` are upregulated genes and `-` are downregulated genes, converted to uppercase, filtered to dataset gene list while strictly preserving predicted rank order.
