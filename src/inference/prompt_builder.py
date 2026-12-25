"""Official google/cellgemma-e4b prompt construction and +GENE/-GENE residual parser."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import re
from typing import Any, Sequence

import yaml


DEFAULT_PROMPT_CONFIG = Path("configs/cellgemma_prompt.yaml")
_FORBIDDEN_PROMPT_TOKENS = ("<|think|>", "<|turn>system", "<|turn>model", "<turn|>")
_GENE_SYMBOL_RE = re.compile(r"^[A-Z][A-Z0-9-]*$")


@dataclass(frozen=True)
class ParsedResidualOutput:
    """Structured representation of CellGemma ranked residual DEG output."""

    up_genes: list[str]
    down_genes: list[str]
    out_of_vocab_genes: list[str]
    invalid_tokens: list[str]
    duplicate_count: int
    total_tokens: int
    parse_success_rate: float


def load_prompt_config(path: str | Path = DEFAULT_PROMPT_CONFIG) -> dict[str, Any]:
    """Load frozen CellGemma prompt configuration YAML."""
    with Path(path).open("r", encoding="utf-8") as fh:
        return yaml.safe_load(fh)


def format_concentration(conc_uM: float, unit: str = "uM") -> str:
    """Format concentration cleanly without unnecessary trailing zeros (e.g. '0.5 uM', '5000 uM')."""
    val = float(conc_uM)
    if val.is_integer():
        return f"{int(val)} {unit}"
    return f"{val:g} {unit}"


def format_small_molecule_perturbation(
    name: str,
    smiles: str,
    concentration: str,
) -> str:
    """Format small-molecule perturbation block matching CellGemma training format."""
    return f"Drug name: {name}\nDrug SMILES: {smiles}\nConcentration: {concentration}"


def build_cellgemma_prompt(
    perturbation_description: str,
    source_genes: Sequence[str],
    mean_global_genes: Sequence[str],
    config: dict[str, Any] | None = None,
    wrap_turn: bool = True,
) -> str:
    """Build exact official google/cellgemma-e4b prompt string."""
    cfg = config if config is not None else load_prompt_config()
    if cfg["prompt_constraints"].get("system_prompt_allowed", False):
        raise ValueError("System prompts are strictly forbidden for CellGemma.")
    if cfg["prompt_constraints"].get("thinking_mode_allowed", False):
        raise ValueError("Thinking mode is strictly forbidden for CellGemma.")

    for forbidden in _FORBIDDEN_PROMPT_TOKENS:
        if forbidden in perturbation_description:
            raise ValueError(f"Forbidden token {forbidden!r} in perturbation description.")

    top_k = int(cfg["preprocessing"].get("top_k_genes", 1000))
    src_clean = [str(g).strip().upper() for g in source_genes if str(g).strip()][:top_k]
    mg_clean = [str(g).strip().upper() for g in mean_global_genes if str(g).strip()][:top_k]
    if not src_clean or not mg_clean:
        raise ValueError("source_genes and mean_global_genes must be non-empty.")

    preamble = str(cfg["preamble"])
    body = (
        f"{preamble}\n\n"
        f"{perturbation_description.strip()}\n\n"
        f"Source: {' '.join(src_clean)}\n\n"
        f"Mean Global prediction: {' '.join(mg_clean)}\n"
        "Target: "
    )
    if not wrap_turn:
        return body
    return f"<bos><|turn>user\n{body}<turn|>\n<|turn>model\n"


def parse_residual_deg_output(
    text: str,
    valid_genes: set[str] | None = None,
) -> ParsedResidualOutput:
    """Parse CellGemma '+GENE'/'-GENE' output while strictly preserving rank order."""
    tokens = text.split()
    if not tokens:
        return ParsedResidualOutput(
            up_genes=[],
            down_genes=[],
            out_of_vocab_genes=[],
            invalid_tokens=[],
            duplicate_count=0,
            total_tokens=0,
            parse_success_rate=0.0,
        )

    valid_upper = {g.upper() for g in valid_genes} if valid_genes is not None else None
    up_genes: list[str] = []
    down_genes: list[str] = []
    seen_up: set[str] = set()
    seen_down: set[str] = set()
    out_of_vocab: list[str] = []
    invalid_tokens: list[str] = []
    duplicate_count = 0
    valid_signed_tokens = 0

    for tok in tokens:
        if len(tok) < 2 or tok[0] not in ("+", "-"):
            invalid_tokens.append(tok)
            continue
        sign = tok[0]
        gene = tok[1:].upper()
        if not _GENE_SYMBOL_RE.match(gene):
            invalid_tokens.append(tok)
            continue
        if valid_upper is not None and gene not in valid_upper:
            out_of_vocab.append(gene)
            continue

        valid_signed_tokens += 1
        if sign == "+":
            if gene in seen_up:
                duplicate_count += 1
            else:
                seen_up.add(gene)
                up_genes.append(gene)
        else:
            if gene in seen_down:
                duplicate_count += 1
            else:
                seen_down.add(gene)
                down_genes.append(gene)

    parse_rate = valid_signed_tokens / len(tokens)
    return ParsedResidualOutput(
        up_genes=up_genes,
        down_genes=down_genes,
        out_of_vocab_genes=out_of_vocab,
        invalid_tokens=invalid_tokens,
        duplicate_count=duplicate_count,
        total_tokens=len(tokens),
        parse_success_rate=parse_rate,
    )
