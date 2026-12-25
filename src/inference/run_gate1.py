"""Idempotent BF16 batched CellGemma inference runner for Gate 1 benchmarks.

Designed to work both:
  1. Locally as an importable module (pure-Python helpers testable via pytest without GPU/torch).
  2. Standalone on Google Colab A100/L4 GPUs (e.g. uploaded to /content/work/run_gate1.py).

Features:
  - Reads plain `.jsonl` or gzip-compressed `.jsonl.gz` frozen Gate 1 manifests.
  - Enforces left-padded BF16 batched `model.generate(...)` with official CellGemma EOS tokens
    (`[eos_token_id, "<turn|>"]`), `do_sample=True`, `temperature=0.7`, `add_special_tokens=False`.
  - Flushes & fsyncs output JSONL every 100 completed prompts.
  - Automatically resumes by skipping completed `(contrast_id, split_id, control_arm, mode, seed)` keys.
  - Never prints HF_TOKEN or secret environment variables.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
import gzip
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import time
from typing import Any, Callable, Iterable, Iterator


MODEL_ID = "google/cellgemma-e4b"
ResumeKey = tuple[str, str, str, str, int]
_GENE_SYMBOL_RE = re.compile(r"^[A-Z][A-Z0-9-]*$")


def make_resume_key(record: dict[str, Any]) -> ResumeKey:
    """Return canonical idempotency key (contrast_id, split_id, control_arm, mode, seed)."""
    return (
        str(record["contrast_id"]),
        str(record["split_id"]),
        str(record["control_arm"]),
        str(record["mode"]),
        int(record["seed"]),
    )


def iter_manifest_records(path: str | Path) -> Iterator[dict[str, Any]]:
    """Stream manifest records from a `.jsonl` or `.jsonl.gz` file."""
    p = Path(path)
    opener = gzip.open if p.suffix == ".gz" else open
    with opener(p, "rt", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            yield json.loads(s)


def load_completed_keys(output_path: str | Path) -> set[ResumeKey]:
    """Load already-completed resume keys from an existing JSONL output file.

    Tolerates blank lines or a truncated final JSON line from an interrupted run.
    """
    p = Path(output_path)
    if not p.exists():
        return set()
    completed: set[ResumeKey] = set()
    with p.open("r", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            try:
                rec = json.loads(s)
                completed.add(make_resume_key(rec))
            except (json.JSONDecodeError, KeyError, TypeError, ValueError):
                # Ignore corrupted/truncated tail lines so crashed runs resume cleanly
                continue
    return completed


def filter_pending_records(
    records: Iterable[dict[str, Any]],
    completed_keys: set[ResumeKey],
) -> list[dict[str, Any]]:
    """Return only manifest records not yet present in completed_keys (deduplicating manifest keys)."""
    pending: list[dict[str, Any]] = []
    seen = set(completed_keys)
    for rec in records:
        key = make_resume_key(rec)
        if key in seen:
            continue
        seen.add(key)
        pending.append(rec)
    return pending


def parse_residual_text(text: str, valid_genes: set[str] | None = None) -> dict[str, Any]:
    """Parse CellGemma '+GENE'/'-GENE' output preserving predicted rank order.

    Kept identical to src.inference.prompt_builder.parse_residual_deg_output so this file
    can run completely standalone on Colab without extra package imports.
    """
    tokens = text.split()
    if not tokens:
        return {
            "up_genes": [],
            "down_genes": [],
            "n_up": 0,
            "n_down": 0,
            "n_total_tokens": 0,
            "n_invalid_tokens": 0,
            "n_out_of_vocab": 0,
            "duplicate_count": 0,
            "parse_success_rate": 0.0,
        }

    valid_upper = {str(g).upper() for g in valid_genes} if valid_genes is not None else None
    up_genes: list[str] = []
    down_genes: list[str] = []
    seen_up: set[str] = set()
    seen_down: set[str] = set()
    n_invalid = 0
    n_oov = 0
    dup_count = 0
    n_valid = 0

    for tok in tokens:
        if len(tok) < 2 or tok[0] not in ("+", "-"):
            n_invalid += 1
            continue
        sign = tok[0]
        gene = tok[1:].upper()
        if not _GENE_SYMBOL_RE.match(gene):
            n_invalid += 1
            continue
        if valid_upper is not None and gene not in valid_upper:
            n_oov += 1
            continue

        n_valid += 1
        if sign == "+":
            if gene in seen_up:
                dup_count += 1
            else:
                seen_up.add(gene)
                up_genes.append(gene)
        else:
            if gene in seen_down:
                dup_count += 1
            else:
                seen_down.add(gene)
                down_genes.append(gene)

    return {
        "up_genes": up_genes,
        "down_genes": down_genes,
        "n_up": len(up_genes),
        "n_down": len(down_genes),
        "n_total_tokens": len(tokens),
        "n_invalid_tokens": n_invalid,
        "n_out_of_vocab": n_oov,
        "duplicate_count": dup_count,
        "parse_success_rate": round(n_valid / len(tokens), 6),
    }


def build_output_record(
    manifest_rec: dict[str, Any],
    raw_text: str,
    prompt_tokens: int,
    generated_tokens: int,
    latency_sec: float,
    valid_genes: set[str] | None = None,
    parse_min_rate: float = 0.5,
) -> dict[str, Any]:
    """Assemble standardized Gate 1 JSONL output record with parse telemetry and failure flag."""
    parsed = parse_residual_text(raw_text, valid_genes=valid_genes)
    parse_failed = bool(
        parsed["n_total_tokens"] == 0
        or parsed["parse_success_rate"] < parse_min_rate
        or (parsed["n_up"] + parsed["n_down"]) == 0
    )
    rec: dict[str, Any] = {
        "cohort": str(manifest_rec["cohort"]),
        "contrast_id": str(manifest_rec["contrast_id"]),
        "control_group_key": str(manifest_rec["control_group_key"]),
        "split_id": str(manifest_rec["split_id"]),
        "mode": str(manifest_rec["mode"]),
        "control_arm": str(manifest_rec["control_arm"]),
        "compound_id": str(manifest_rec["compound_id"]),
        "leakage_tier": str(manifest_rec["leakage_tier"]),
        "seed": int(manifest_rec["seed"]),
        "prompt_tokens": int(prompt_tokens),
        "generated_tokens": int(generated_tokens),
        "latency_sec": round(float(latency_sec), 4),
        "up_genes": parsed["up_genes"],
        "down_genes": parsed["down_genes"],
        "n_up": parsed["n_up"],
        "n_down": parsed["n_down"],
        "n_total_tokens": parsed["n_total_tokens"],
        "n_invalid_tokens": parsed["n_invalid_tokens"],
        "n_out_of_vocab": parsed["n_out_of_vocab"],
        "duplicate_count": parsed["duplicate_count"],
        "parse_success_rate": parsed["parse_success_rate"],
        "parse_failed": parse_failed,
        "raw_preview": raw_text[:200],
    }
    # Pass through optional PIVOT-B diagnostic metadata when present without breaking Gate 1 schema
    for opt_key in ("diagnostic_experiment", "drug_name", "smiles", "concentration"):
        if opt_key in manifest_rec:
            rec[opt_key] = manifest_rec[opt_key]
    return rec


class JsonlCheckpointWriter:
    """Append-only JSONL writer that flushes and fsyncs every `flush_every` records."""

    def __init__(self, path: str | Path, flush_every: int = 100) -> None:
        self.path = Path(path)
        self.flush_every = max(1, int(flush_every))
        self.written_count = 0
        self.flush_count = 0
        self._since_flush = 0
        self._fh: Any = None

    def __enter__(self) -> JsonlCheckpointWriter:
        self.path.parent.mkdir(parents=True, exist_ok=True)
        self._fh = self.path.open("a", encoding="utf-8")
        return self

    def write(self, record: dict[str, Any]) -> None:
        if self._fh is None:
            raise RuntimeError("JsonlCheckpointWriter must be used as a context manager.")
        self._fh.write(json.dumps(record, ensure_ascii=False) + "\n")
        self.written_count += 1
        self._since_flush += 1
        if self._since_flush >= self.flush_every:
            self.flush()

    def flush(self) -> None:
        if self._fh is not None and self._since_flush > 0:
            self._fh.flush()
            os.fsync(self._fh.fileno())
            self.flush_count += 1
            self._since_flush = 0

    def __exit__(self, exc_type: Any, exc: Any, tb: Any) -> None:
        if self._fh is not None:
            self.flush()
            self._fh.close()
            self._fh = None


BatchGenerateFn = Callable[[list[dict[str, Any]], int], list[tuple[str, int, int, float]]]


def run_batched_inference_loop(
    records: Iterable[dict[str, Any]],
    output_path: str | Path,
    generate_batch_fn: BatchGenerateFn,
    batch_size: int = 8,
    flush_every: int = 100,
    valid_genes: set[str] | None = None,
    log_progress: bool = False,
) -> dict[str, Any]:
    """Execute idempotent seed-grouped batched inference with periodic JSONL checkpointing."""
    all_records = list(records)
    completed = load_completed_keys(output_path)
    pending = filter_pending_records(all_records, completed)

    # Group pending records by seed, sorted by prompt character length to minimize left-padding waste
    by_seed: dict[int, list[dict[str, Any]]] = defaultdict(list)
    for rec in pending:
        by_seed[int(rec["seed"])].append(rec)
    for seed_val in by_seed:
        by_seed[seed_val].sort(key=lambda r: len(str(r.get("prompt", ""))))

    t_start = time.perf_counter()
    parse_failed_count = 0
    total_gen_tokens = 0

    with JsonlCheckpointWriter(output_path, flush_every=flush_every) as writer:
        for seed_val in sorted(by_seed.keys()):
            seed_recs = by_seed[seed_val]
            for idx in range(0, len(seed_recs), max(1, batch_size)):
                batch = seed_recs[idx : idx + max(1, batch_size)]
                outputs = generate_batch_fn(batch, seed_val)
                if len(outputs) != len(batch):
                    raise RuntimeError(
                        f"generate_batch_fn returned {len(outputs)} outputs for batch of {len(batch)}"
                    )
                for rec, (raw_text, p_toks, g_toks, lat_s) in zip(batch, outputs):
                    out_rec = build_output_record(
                        manifest_rec=rec,
                        raw_text=raw_text,
                        prompt_tokens=p_toks,
                        generated_tokens=g_toks,
                        latency_sec=lat_s,
                        valid_genes=valid_genes,
                    )
                    if out_rec["parse_failed"]:
                        parse_failed_count += 1
                    total_gen_tokens += int(g_toks)
                    writer.write(out_rec)

                if log_progress:
                    elapsed = max(time.perf_counter() - t_start, 1e-6)
                    done = writer.written_count
                    rem = len(pending) - done
                    rate = done / elapsed
                    eta_min = (rem / rate) / 60.0 if rate > 0 else float("inf")
                    print(
                        f"[progress] {done}/{len(pending)} done (skipped={len(all_records) - len(pending)}) "
                        f"seed={seed_val} rate={rate * 60:.1f} prompts/min "
                        f"agg_tok/s={total_gen_tokens / elapsed:.1f} ETA={eta_min:.1f}m "
                        f"parse_fail={parse_failed_count} flushes={writer.flush_count}",
                        flush=True,
                    )

        flush_count = writer.flush_count
        written = writer.written_count
    # Update flush_count after __exit__ final flush
    flush_count = writer.flush_count

    return {
        "total_manifest": len(all_records),
        "skipped_existing": len(all_records) - len(pending),
        "processed_now": written,
        "parse_failed_count": parse_failed_count,
        "total_gen_tokens": total_gen_tokens,
        "flush_count": flush_count,
        "elapsed_sec": round(time.perf_counter() - t_start, 2),
    }


def _ensure_gpu_dependencies() -> None:
    check_cmd = [
        sys.executable,
        "-c",
        f"import transformers; from transformers import AutoConfig; AutoConfig.from_pretrained({MODEL_ID!r})",
    ]
    if subprocess.call(check_cmd) == 0:
        return
    print("[setup] Installing transformers, accelerate, safetensors, huggingface_hub...", flush=True)
    subprocess.check_call(
        [sys.executable, "-m", "pip", "install", "-q", "-U", "transformers", "accelerate", "safetensors", "huggingface_hub"]
    )


def run_gpu_inference(
    manifest_path: Path,
    output_path: Path,
    batch_size: int = 24,
    max_new_tokens: int = 512,
    flush_every: int = 100,
    temperature: float = 0.7,
    model_id: str = MODEL_ID,
    limit: int | None = None,
) -> dict[str, Any]:
    """Load google/cellgemma-e4b in BF16 on GPU and execute idempotent batched Gate 1 inference."""
    _ensure_gpu_dependencies()

    import torch
    import transformers
    from transformers import AutoModelForCausalLM, AutoTokenizer

    assert torch.cuda.is_available(), "CUDA GPU is required for CellGemma Gate 1 inference."
    gpu_name = torch.cuda.get_device_name(0)
    gpu_gb = round(torch.cuda.get_device_properties(0).total_memory / (1024**3), 2)
    print(
        f"[env] GPU={gpu_name} ({gpu_gb} GB) torch={torch.__version__} "
        f"transformers={transformers.__version__} batch_size={batch_size} max_new_tokens={max_new_tokens}",
        flush=True,
    )

    records = list(iter_manifest_records(manifest_path))
    if limit is not None:
        records = records[:limit]

    completed = load_completed_keys(output_path)
    pending = filter_pending_records(records, completed)
    print(
        f"[manifest] total={len(records)} already_completed={len(records) - len(pending)} pending={len(pending)}",
        flush=True,
    )
    if not pending:
        return {
            "total_manifest": len(records),
            "skipped_existing": len(records),
            "processed_now": 0,
            "parse_failed_count": 0,
            "total_gen_tokens": 0,
            "flush_count": 0,
            "elapsed_sec": 0.0,
        }

    torch.cuda.reset_peak_memory_stats()
    t_load = time.perf_counter()
    tokenizer = AutoTokenizer.from_pretrained(model_id)
    tokenizer.padding_side = "left"
    if tokenizer.pad_token_id is None:
        tokenizer.pad_token_id = tokenizer.eos_token_id

    model = AutoModelForCausalLM.from_pretrained(
        model_id,
        device_map="auto",
        dtype=torch.bfloat16,
    ).eval()
    load_sec = round(time.perf_counter() - t_load, 2)
    load_vram = round(torch.cuda.max_memory_allocated() / (1024**3), 2)
    eot_id = tokenizer.convert_tokens_to_ids("<turn|>")
    eos_ids = [x for x in (tokenizer.eos_token_id, eot_id) if x is not None]
    print(f"[load] Loaded {model_id} in {load_sec}s; peak VRAM={load_vram} GB; eos_ids={eos_ids}", flush=True)

    def _generate_batch(batch: list[dict[str, Any]], seed_val: int) -> list[tuple[str, int, int, float]]:
        try:
            torch.manual_seed(seed_val)
            torch.cuda.manual_seed_all(seed_val)
            prompts = [str(r["prompt"]) for r in batch]
            enc = tokenizer(
                prompts,
                return_tensors="pt",
                padding=True,
                add_special_tokens=False,
            ).to(model.device)
            padded_input_len = int(enc["input_ids"].shape[1])
            true_prompt_lens = enc["attention_mask"].sum(dim=1).tolist()

            torch.cuda.synchronize()
            t0 = time.perf_counter()
            with torch.no_grad():
                out_ids = model.generate(
                    **enc,
                    max_new_tokens=max_new_tokens,
                    do_sample=True,
                    temperature=temperature,
                    pad_token_id=tokenizer.pad_token_id,
                    eos_token_id=eos_ids,
                )
            torch.cuda.synchronize()
            batch_elapsed = time.perf_counter() - t0
            per_item_lat = batch_elapsed / max(len(batch), 1)

            pad_id = tokenizer.pad_token_id
            eos_set = set(eos_ids)
            results: list[tuple[str, int, int, float]] = []
            for i in range(len(batch)):
                gen_slice = out_ids[i, padded_input_len:].tolist()
                n_gen = 0
                for tid in gen_slice:
                    if tid == pad_id:
                        break
                    n_gen += 1
                    if tid in eos_set:
                        break
                decoded = tokenizer.decode(gen_slice[:n_gen], skip_special_tokens=True).strip()
                results.append((decoded, int(true_prompt_lens[i]), int(n_gen), per_item_lat))
            del enc, out_ids
            return results
        except torch.cuda.OutOfMemoryError:
            torch.cuda.empty_cache()
            if len(batch) <= 1:
                raise
            mid = len(batch) // 2
            print(f"[oom-fallback] Splitting batch of {len(batch)} into {mid} + {len(batch) - mid}", flush=True)
            return _generate_batch(batch[:mid], seed_val) + _generate_batch(batch[mid:], seed_val)

    summary = run_batched_inference_loop(
        records=records,
        output_path=output_path,
        generate_batch_fn=_generate_batch,
        batch_size=batch_size,
        flush_every=flush_every,
        log_progress=True,
    )
    summary["gpu_name"] = gpu_name
    summary["peak_vram_gb"] = round(torch.cuda.max_memory_allocated() / (1024**3), 2)
    print("__GATE1_RUN_SUMMARY_START__", flush=True)
    print(json.dumps(summary, indent=2), flush=True)
    print("__GATE1_RUN_SUMMARY_END__", flush=True)
    return summary


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Run idempotent BF16 batched CellGemma Gate 1 inference.")
    parser.add_argument("--manifest", type=Path, required=True, help="Path to gate1_inference_manifest.jsonl[.gz]")
    parser.add_argument("--output", type=Path, required=True, help="Output JSONL path (append + resume)")
    parser.add_argument("--batch-size", type=int, default=24)
    parser.add_argument("--max-new-tokens", type=int, default=512)
    parser.add_argument("--flush-every", type=int, default=100)
    parser.add_argument("--temperature", type=float, default=0.7)
    parser.add_argument("--model-id", type=str, default=MODEL_ID)
    parser.add_argument("--limit", type=int, default=None, help="Optional cap for smoke/debug runs")
    args = parser.parse_args(argv)

    run_gpu_inference(
        manifest_path=args.manifest,
        output_path=args.output,
        batch_size=args.batch_size,
        max_new_tokens=args.max_new_tokens,
        flush_every=args.flush_every,
        temperature=args.temperature,
        model_id=args.model_id,
        limit=args.limit,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
