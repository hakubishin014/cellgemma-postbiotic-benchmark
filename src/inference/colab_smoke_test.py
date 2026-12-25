"""Standalone Google Colab CLI L4 GPU smoke test for google/cellgemma-e4b.

Run via:
    colab run --gpu L4 --timeout 0 src/inference/colab_smoke_test.py

Loads google/cellgemma-e4b in BF16, runs:
  1. Official Tahoe Panobinostat sample (from bundled controls_sample.json & decoders/tahoe/mean_delta_global.json)
  2. Synthetic gut epithelial pseudobulk (1,000 HGNC protein-coding genes) under Mode A (Mean Global == Source)
     across 3 conditions: Butyric acid (metabolite), Vorinostat (positive control), and Random SMILES decoy.

Outputs a delimited JSON block (__SMOKE_TEST_JSON_START__ ... __SMOKE_TEST_JSON_END__) to stdout
without printing any secret environment variables.
"""

from __future__ import annotations

import json
import os
import re
import subprocess
import sys
import time
from typing import Any


MODEL_ID = "google/cellgemma-e4b"
OFFICIAL_PREAMBLE = (
    "Examine how the single-cell sample, captured in 'Source:', responds "
    "transcriptionally to the perturbation under the stated experimental "
    "conditions. You are given the dataset-wide average prediction in 'Mean "
    "Global prediction:' and you need to predict the residual from that mean "
    "to the true final expression."
)
GENE_SYMBOL_RE = re.compile(r"^[A-Z][A-Z0-9-]*$")


def ensure_dependencies() -> None:
    """Install/upgrade transformers with Gemma 4 support before importing it into this process."""
    check_cmd = [
        sys.executable,
        "-c",
        f"import transformers; from transformers import AutoConfig; "
        f"cfg = AutoConfig.from_pretrained({MODEL_ID!r}); "
        f"print(f'[setup] transformers {{transformers.__version__}} supports {{cfg.model_type}}', flush=True)",
    ]
    if subprocess.call(check_cmd) == 0:
        return

    print("[setup] Installing latest transformers, accelerate, safetensors, huggingface_hub from PyPI...", flush=True)
    subprocess.check_call(
        [
            sys.executable,
            "-m",
            "pip",
            "install",
            "-q",
            "-U",
            "transformers",
            "accelerate",
            "safetensors",
            "huggingface_hub",
        ]
    )
    if subprocess.call(check_cmd) != 0:
        print("[setup] PyPI transformers lacks gemma4_text; installing transformers from GitHub main...", flush=True)
        subprocess.check_call(
            [
                sys.executable,
                "-m",
                "pip",
                "install",
                "-q",
                "-U",
                "git+https://github.com/huggingface/transformers.git",
            ]
        )
        subprocess.check_call(check_cmd)


def parse_residual_output(text: str, valid_genes: set[str] | None = None) -> dict[str, Any]:
    tokens = text.split()
    if not tokens:
        return {
            "n_total_tokens": 0,
            "n_up": 0,
            "n_down": 0,
            "n_invalid": 0,
            "n_out_of_vocab": 0,
            "parse_success_rate": 0.0,
            "top_up": [],
            "top_down": [],
        }

    up: list[str] = []
    down: list[str] = []
    seen_up: set[str] = set()
    seen_down: set[str] = set()
    n_invalid = 0
    n_oov = 0
    n_valid = 0

    for tok in tokens:
        if len(tok) < 2 or tok[0] not in ("+", "-"):
            n_invalid += 1
            continue
        gene = tok[1:].upper()
        if not GENE_SYMBOL_RE.match(gene):
            n_invalid += 1
            continue
        if valid_genes is not None and gene not in valid_genes:
            n_oov += 1
            continue
        n_valid += 1
        if tok[0] == "+":
            if gene not in seen_up:
                seen_up.add(gene)
                up.append(gene)
        else:
            if gene not in seen_down:
                seen_down.add(gene)
                down.append(gene)

    return {
        "n_total_tokens": len(tokens),
        "n_up": len(up),
        "n_down": len(down),
        "n_invalid": n_invalid,
        "n_out_of_vocab": n_oov,
        "parse_success_rate": round(n_valid / len(tokens), 4),
        "top_up": up[:15],
        "top_down": down[:15],
    }


def build_prompt_text(perturbation_text: str, source_genes: list[str], mean_global_genes: list[str]) -> str:
    body = (
        f"{OFFICIAL_PREAMBLE}\n\n"
        f"{perturbation_text}\n\n"
        f"Source: {' '.join(source_genes[:1000])}\n\n"
        f"Mean Global prediction: {' '.join(mean_global_genes[:1000])}\n"
        "Target: "
    )
    return f"<bos><|turn>user\n{body}<turn|>\n<|turn>model\n"


def main() -> int:
    ensure_dependencies()

    import numpy as np
    import torch
    import transformers
    from huggingface_hub import hf_hub_download
    from transformers import AutoModelForCausalLM, AutoTokenizer

    assert torch.cuda.is_available(), "CUDA GPU is required for Colab L4 smoke test."
    gpu_name = torch.cuda.get_device_name(0)
    gpu_total_gb = round(torch.cuda.get_device_properties(0).total_memory / (1024**3), 2)
    print(f"[env] GPU={gpu_name} ({gpu_total_gb} GB) torch={torch.__version__} transformers={transformers.__version__}", flush=True)

    torch.cuda.reset_peak_memory_stats()
    t0 = time.perf_counter()
    print(f"[load] Loading tokenizer and model {MODEL_ID} in bfloat16...", flush=True)
    tokenizer = AutoTokenizer.from_pretrained(MODEL_ID)
    model = AutoModelForCausalLM.from_pretrained(
        MODEL_ID,
        device_map="auto",
        dtype=torch.bfloat16,
    ).eval()
    load_sec = round(time.perf_counter() - t0, 2)
    load_vram_gb = round(torch.cuda.max_memory_allocated() / (1024**3), 2)
    attn_impl = getattr(model.config, "_attn_implementation", "unknown")
    dev_map = getattr(model, "hf_device_map", None)
    print(
        f"[load] Loaded in {load_sec}s; peak VRAM={load_vram_gb} GB; "
        f"attn={attn_impl}; device_map={dev_map}",
        flush=True,
    )

    eot_id = tokenizer.convert_tokens_to_ids("<turn|>")
    sample_toks = tokenizer.tokenize("Source: EPCAM KRT8 MUC2 +CDKN1A -MYC")
    print(
        f"[tok] eos={tokenizer.eos_token_id} eot(<turn|>)={eot_id} "
        f"pad={tokenizer.pad_token_id} padding_side={tokenizer.padding_side} "
        f"sample_toks={sample_toks}",
        flush=True,
    )

    # Download official sample control cell & Tahoe mean_delta_global.json
    with open(hf_hub_download(MODEL_ID, "controls_sample.json"), encoding="utf-8") as fh:
        controls_all = json.load(fh)
    with open(hf_hub_download(MODEL_ID, "decoders/tahoe/mean_delta_global.json"), encoding="utf-8") as fh:
        tahoe_mean_deltas = json.load(fh)

    tahoe_ctrl = controls_all["tahoe"]
    tahoe_genes = [g.upper() for g in tahoe_ctrl["genes"]]
    tahoe_expr = np.array(tahoe_ctrl["cells"][0]["expression"], dtype=np.float32)
    md_upper = {k.upper(): float(v) for k, v in tahoe_mean_deltas.items()}
    tahoe_mean_vec = np.array([md_upper[g] for g in tahoe_genes], dtype=np.float32)
    tahoe_baseline = np.maximum(0.0, tahoe_expr + tahoe_mean_vec)

    def rank_top(v: np.ndarray, genes: list[str], k: int = 1000) -> list[str]:
        return [genes[i] for i in np.argsort(v)[::-1] if v[i] > 0][:k]

    tahoe_src = rank_top(tahoe_expr, tahoe_genes, 1000)
    tahoe_mg = rank_top(tahoe_baseline, tahoe_genes, 1000)
    valid_gene_set = set(tahoe_genes)

    # Construct synthetic gut epithelial pseudobulk (top-1000 valid HGNC protein-coding genes,
    # placing canonical intestinal epithelial markers at the top followed by valid tahoe genes)
    gut_markers = [
        "EPCAM", "KRT8", "KRT18", "KRT19", "KRT20", "FABP1", "PHGR1", "PIGR", "LGALS4",
        "MUC2", "TFF3", "AGR2", "CLCA1", "SPINK4", "FCGBP", "SLC26A3", "CA1", "CA2",
        "CEACAM5", "CEACAM6", "CDH1", "CLDN3", "CLDN4", "CLDN7", "OCLN", "TJP1",
        "VIL1", "CDX2", "HNF4A", "PPARG", "SLC16A1", "FFAR2", "AHR", "NR1H4", "HDAC1",
        "HDAC2", "HDAC3", "ACTB", "GAPDH", "B2M", "RPLP0", "EEF1A1", "HSP90AA1",
    ]
    gut_markers_valid = [g for g in gut_markers if g in valid_gene_set]
    filler = [g for g in tahoe_src if g not in set(gut_markers_valid)]
    gut_top1000 = (gut_markers_valid + filler)[:1000]

    test_cases = [
        {
            "case_id": "official_tahoe_panobinostat",
            "mode": "Mode_B_tahoe_mean_delta",
            "perturbation_text": (
                "Drug name: Panobinostat\n"
                "Drug SMILES: Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1\n"
                "Concentration: 0.5 uM"
            ),
            "source_genes": tahoe_src,
            "mean_global_genes": tahoe_mg,
        },
        {
            "case_id": "gut_pseudobulk_butyrate",
            "mode": "Mode_A_zero_shift",
            "perturbation_text": (
                "Drug name: Butyric acid\n"
                "Drug SMILES: CCCC(=O)O\n"
                "Concentration: 5000 uM"
            ),
            "source_genes": gut_top1000,
            "mean_global_genes": gut_top1000,
        },
        {
            "case_id": "gut_pseudobulk_vorinostat",
            "mode": "Mode_A_zero_shift",
            "perturbation_text": (
                "Drug name: Vorinostat (SAHA)\n"
                "Drug SMILES: O=C(CCCCCCC(=O)Nc1ccccc1)NO\n"
                "Concentration: 5 uM"
            ),
            "source_genes": gut_top1000,
            "mean_global_genes": gut_top1000,
        },
        {
            "case_id": "gut_pseudobulk_random_smiles",
            "mode": "Mode_A_zero_shift",
            "perturbation_text": (
                "Drug name: N,N,2,4-Tetramethylpentanamide\n"
                "Drug SMILES: CC(C)CC(C)C(=O)N(C)C\n"
                "Concentration: 50 uM"
            ),
            "source_genes": gut_top1000,
            "mean_global_genes": gut_top1000,
        },
    ]

    eos_ids = [x for x in (tokenizer.eos_token_id, eot_id) if x is not None]
    tokenizer.padding_side = "left"
    if tokenizer.pad_token_id is None:
        tokenizer.pad_token_id = tokenizer.eos_token_id

    # Run all 4 smoke test cases in a left-padded batch (max_new_tokens=512 -> Top-256 interleaved genes)
    smoke_max_new_tokens = 512
    prompts = [
        build_prompt_text(c["perturbation_text"], c["source_genes"], c["mean_global_genes"])
        for c in test_cases
    ]
    enc = tokenizer(
        prompts,
        return_tensors="pt",
        padding=True,
        add_special_tokens=False,
    ).to(model.device)
    padded_input_len = int(enc["input_ids"].shape[1])
    true_prompt_lens = enc["attention_mask"].sum(dim=1).tolist()

    print(
        f"[infer] Running 4 smoke test cases as batch_size=4 (padded_input_len={padded_input_len}, "
        f"max_new_tokens={smoke_max_new_tokens})...",
        flush=True,
    )
    torch.manual_seed(42)
    torch.cuda.manual_seed_all(42)
    torch.cuda.synchronize()
    t_start = time.perf_counter()
    with torch.no_grad():
        out_ids = model.generate(
            **enc,
            max_new_tokens=smoke_max_new_tokens,
            do_sample=True,
            temperature=0.7,
            pad_token_id=tokenizer.pad_token_id,
            eos_token_id=eos_ids,
        )
    torch.cuda.synchronize()
    batch4_elapsed = round(time.perf_counter() - t_start, 2)
    per_case_lat = round(batch4_elapsed / len(test_cases), 2)
    peak_vram_gb = round(torch.cuda.max_memory_allocated() / (1024**3), 2)

    results: list[dict[str, Any]] = []
    eos_set = set(eos_ids)
    for idx, case in enumerate(test_cases):
        gen_slice = out_ids[idx, padded_input_len:].tolist()
        n_gen = 0
        stopped_eos = False
        for tid in gen_slice:
            if tid == tokenizer.pad_token_id:
                break
            n_gen += 1
            if tid in eos_set:
                stopped_eos = True
                break
        decoded = tokenizer.decode(gen_slice[:n_gen], skip_special_tokens=True).strip()
        parsed = parse_residual_output(decoded, valid_genes=valid_gene_set)
        entry = {
            "case_id": case["case_id"],
            "mode": case["mode"],
            "prompt_tokens": int(true_prompt_lens[idx]),
            "generated_tokens": n_gen,
            "stopped_by_eos": stopped_eos,
            "latency_sec": per_case_lat,
            "tokens_per_sec": round(n_gen / max(per_case_lat, 1e-6), 2),
            "peak_vram_gb": peak_vram_gb,
            "parsed": parsed,
            "raw_preview": decoded[:240],
        }
        results.append(entry)
        print(
            f"[done {idx + 1}/{len(test_cases)}] {case['case_id']}: "
            f"gen_tokens={n_gen}, stopped_eos={stopped_eos}, eff_lat={per_case_lat}s, "
            f"up={parsed['n_up']}, down={parsed['n_down']}, "
            f"parse_rate={parsed['parse_success_rate']}",
            flush=True,
        )

    # Batched throughput scaling benchmark (batch_size = 8, 16, 24, 32 with max_new_tokens=64)
    batch_benchmarks: list[dict[str, Any]] = []
    for bs in (8, 16, 24, 32):
        try:
            torch.cuda.empty_cache()
            torch.cuda.reset_peak_memory_stats()
            b_prompts = [prompts[i % len(prompts)] for i in range(bs)]
            b_in = tokenizer(
                b_prompts,
                return_tensors="pt",
                padding=True,
                add_special_tokens=False,
            ).to(model.device)
            torch.cuda.synchronize()
            t_b0 = time.perf_counter()
            with torch.no_grad():
                b_out = model.generate(
                    **b_in,
                    max_new_tokens=64,
                    do_sample=True,
                    temperature=0.7,
                    pad_token_id=tokenizer.pad_token_id,
                    eos_token_id=eos_ids,
                )
            torch.cuda.synchronize()
            b_el = round(time.perf_counter() - t_b0, 2)
            b_toks = int(b_out.shape[0] * (b_out.shape[1] - b_in["input_ids"].shape[1]))
            bm = {
                "batch_size": bs,
                "max_new_tokens": 64,
                "elapsed_sec": b_el,
                "total_tokens": b_toks,
                "agg_tokens_per_sec": round(b_toks / max(b_el, 1e-6), 2),
                "sec_per_prompt_at_512tok": round((b_el / max(b_toks, 1)) * 512.0, 2),
                "peak_vram_gb": round(torch.cuda.max_memory_allocated() / (1024**3), 2),
                "status": "ok",
            }
            del b_in, b_out
        except Exception as exc:
            bm = {"batch_size": bs, "status": f"error: {type(exc).__name__}: {str(exc)[:120]}"}
            torch.cuda.empty_cache()
        batch_benchmarks.append(bm)
        print(f"[batch_bench] {bm}", flush=True)
    batch_bench = batch_benchmarks

    latencies = [r["latency_sec"] for r in results]
    gen_lens = [r["generated_tokens"] for r in results]
    parse_rates = [r["parse_success_rate"] for r in (x["parsed"] for x in results)]

    summary = {
        "model_id": MODEL_ID,
        "gpu_name": gpu_name,
        "gpu_total_gb": gpu_total_gb,
        "torch_version": torch.__version__,
        "transformers_version": transformers.__version__,
        "hf_token_present": bool(os.environ.get("HF_TOKEN")),
        "model_load_sec": load_sec,
        "model_load_vram_gb": load_vram_gb,
        "attn_implementation": attn_impl,
        "eos_ids": eos_ids,
        "overall_peak_vram_gb": round(torch.cuda.max_memory_allocated() / (1024**3), 2),
        "batch_bench": batch_bench,
        "n_cases": len(results),
        "latency_sec_mean": round(sum(latencies) / len(latencies), 2),
        "latency_sec_min": min(latencies),
        "latency_sec_max": max(latencies),
        "generated_tokens_min": min(gen_lens),
        "generated_tokens_median": int(sorted(gen_lens)[len(gen_lens) // 2]),
        "generated_tokens_max": max(gen_lens),
        "parse_success_rate_mean": round(sum(parse_rates) / len(parse_rates), 4),
        "cases": results,
    }

    print("__SMOKE_TEST_JSON_START__", flush=True)
    print(json.dumps(summary, indent=2), flush=True)
    print("__SMOKE_TEST_JSON_END__", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
