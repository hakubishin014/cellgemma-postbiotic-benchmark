"""Programmatic multi-API literature retrieval for Task 0.3.5 (no memory-based citations).

Queries Europe PMC (PubMed + PMC + bioRxiv/medRxiv preprints), PubMed E-utilities,
and OpenAlex across the 4 audit axes, deduplicates records by DOI/PMID/title, extracts
GEO/ArrayExpress/SCP accessions, and saves verified JSON + screening markdown.
"""

from __future__ import annotations

import argparse
from dataclasses import asdict, dataclass, field
import json
from pathlib import Path
import re
import time
from typing import Any
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET


USER_AGENT = "cellgemma-gut-atlas-audit/0.1 (research-use; contact=local)"
ACCESSION_RE = re.compile(r"\b(GSE\d{4,7}|E-MTAB-\d{3,6}|SCP\d{2,5})\b", re.IGNORECASE)


@dataclass
class PaperRecord:
    axis: str
    title: str
    authors: str
    year: int | None
    journal: str
    pmid: str | None
    doi: str | None
    abstract: str
    cited_by_count: int = 0
    sources: list[str] = field(default_factory=list)
    accessions: list[str] = field(default_factory=list)
    queries: list[str] = field(default_factory=list)


# Structured 4-axis query specifications
AXIS_QUERIES: dict[str, dict[str, list[str]]] = {
    "axis1_competitors_scfm": {
        "europe_pmc": [
            '"CellGemma"',
            '("Geneformer" OR "scGPT" OR "GEARS" OR "ChemCPA" OR "scFoundation") AND ("perturbation" OR "in silico perturbation") AND ("inflammatory bowel disease" OR "ulcerative colitis" OR "Crohn" OR "butyrate" OR "short-chain fatty acid" OR "bile acid" OR "microbial metabolite")',
            '("virtual cell" OR "perturbation prediction") AND ("gut microbiome" OR "microbial metabolite" OR "inflammatory bowel disease" OR "colon organoid")',
        ],
        "openalex": [
            "CellGemma perturbation single-cell",
            "Geneformer scGPT GEARS in silico perturbation inflammatory bowel disease",
            "single-cell foundation model perturbation gut microbial metabolite butyrate",
        ],
        "pubmed": [
            '("Geneformer"[All Fields] OR "scGPT"[All Fields] OR "GEARS"[All Fields] OR "CellGemma"[All Fields]) AND ("inflammatory bowel disease"[All Fields] OR "ulcerative colitis"[All Fields] OR "Crohn"[All Fields] OR "butyrate"[All Fields])',
        ],
    },
    "axis2_benchmarks_critiques": {
        "europe_pmc": [
            '("perturbation prediction" OR "gene perturbation") AND ("linear baseline" OR "simple baseline" OR "mean shift" OR "outperform") AND ("single-cell" OR "scGPT" OR "GEARS") AND PUB_YEAR:[2024 TO 2026]',
            '("PerturbBench" OR "Systema" OR "Ahlmann-Eltze") AND ("perturbation" AND "single-cell") AND PUB_YEAR:[2024 TO 2026]',
            '("single-cell foundation model" OR "virtual cell") AND ("benchmark" OR "pitfall" OR "limitations") AND "perturbation" AND PUB_YEAR:[2024 TO 2026]',
        ],
        "openalex": [
            "Deep-learning-based gene perturbation effect prediction linear baselines",
            "Systema perturbation prediction single-cell benchmark",
            "single-cell perturbation prediction benchmark mean baseline 2024 2025",
        ],
        "pubmed": [
            '("perturbation"[Title/Abstract] AND ("single-cell"[Title/Abstract] OR "Perturb-seq"[Title/Abstract]) AND ("baseline"[Title/Abstract] OR "benchmark"[Title/Abstract]) AND ("linear"[Title/Abstract] OR "foundation model"[Title/Abstract])) AND ("2024"[Date - Publication] : "2026"[Date - Publication])',
        ],
    },
    "axis3_organoid_metabolites": {
        "europe_pmc": [
            '("colon organoid" OR "colonoids" OR "intestinal organoid" OR "enteroids") AND "butyrate" AND ("TNF" OR "inflammation" OR "ulcerative colitis" OR "IBD") AND ("RNA-seq" OR "transcriptome" OR "microarray" OR "GSE")',
            '("intestinal organoid" OR "colonoid" OR "enteroid" OR "Caco-2") AND ("indole" OR "urolithin" OR "lithocholic" OR "deoxycholic" OR "ursodeoxycholic") AND ("RNA-seq" OR "transcriptome") AND ("inflammation" OR "barrier" OR "colitis")',
        ],
        "openalex": [
            "human colon organoids butyrate TNF inflammation RNA-seq ulcerative colitis",
            "human intestinal organoids short chain fatty acids butyrate propionate RNA-seq",
        ],
        "pubmed": [
            '(("colon organoid"[All Fields] OR "colonoids"[All Fields] OR "intestinal organoid"[All Fields] OR "enteroids"[All Fields]) AND "butyrate"[All Fields] AND ("TNF"[All Fields] OR "inflammation"[All Fields] OR "ulcerative colitis"[All Fields]) AND ("RNA-seq"[All Fields] OR "transcriptome"[All Fields]))',
        ],
    },
    "axis4_fibrostenotic_cd_metabolites": {
        "europe_pmc": [
            '("fibrostenotic" OR "stricturing" OR "intestinal fibrosis") AND "Crohn" AND ("butyrate" OR "short-chain fatty acid" OR "AhR" OR "aryl hydrocarbon receptor" OR "indole" OR "FXR" OR "TGR5" OR "GPBAR1" OR "bile acid")',
            '("stricturing Crohn" OR "fibrostenotic Crohn") AND ("single-cell" OR "CTHRC1" OR "POSTN" OR "myofibroblast")',
        ],
        "openalex": [
            "stricturing Crohn disease single-cell fibrosis CTHRC1 POSTN myofibroblast",
            "intestinal fibrosis Crohn myofibroblast butyrate AhR FXR TGR5 bile acid",
        ],
        "pubmed": [
            '(("fibrostenotic"[All Fields] OR "stricturing"[All Fields] OR "intestinal fibrosis"[All Fields]) AND "Crohn"[All Fields] AND ("butyrate"[All Fields] OR "short-chain fatty acid"[All Fields] OR "aryl hydrocarbon receptor"[All Fields] OR "FXR"[All Fields] OR "TGR5"[All Fields] OR "bile acid"[All Fields]))',
        ],
    },
}


def extract_accessions(text: str) -> list[str]:
    """Extract sorted unique GEO / ArrayExpress / SCP accessions from text."""
    if not text:
        return []
    found = {m.group(1).upper() for m in ACCESSION_RE.finditer(text)}
    return sorted(found)


def normalize_doi(doi: str | None) -> str | None:
    if not doi:
        return None
    cleaned = doi.strip().lower()
    cleaned = re.sub(r"^https?://(dx\.)?doi\.org/", "", cleaned)
    return cleaned or None


def normalize_title(title: str) -> str:
    return re.sub(r"[^a-z0-9]+", " ", title.lower()).strip()


def reconstruct_openalex_abstract(inverted_index: dict[str, list[int]] | None) -> str:
    """Reconstruct plain-text abstract from OpenAlex abstract_inverted_index."""
    if not inverted_index or not isinstance(inverted_index, dict):
        return ""
    pos_to_word: dict[int, str] = {}
    for word, positions in inverted_index.items():
        for pos in positions:
            pos_to_word[int(pos)] = word
    if not pos_to_word:
        return ""
    return " ".join(pos_to_word[i] for i in sorted(pos_to_word.keys()))


def _http_get_text(url: str, timeout: float = 25.0) -> str:
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")


def parse_europe_pmc_response(payload: dict[str, Any], axis: str, query: str) -> list[PaperRecord]:
    records: list[PaperRecord] = []
    for item in payload.get("resultList", {}).get("result", []):
        title = str(item.get("title") or "").strip().rstrip(".")
        if not title:
            continue
        abstract = str(item.get("abstractText") or "").strip()
        # Strip inline XML/HTML tags from Europe PMC abstracts
        abstract = re.sub(r"<[^>]+>", "", abstract)
        year_raw = item.get("pubYear")
        year = int(year_raw) if year_raw and str(year_raw).isdigit() else None
        journal = str(item.get("journalTitle") or item.get("bookOrReportDetails", {}).get("publisher") or item.get("source") or "").strip()
        pmid = str(item.get("pmid")).strip() if item.get("pmid") else None
        doi = normalize_doi(item.get("doi"))
        accs = extract_accessions(f"{title} {abstract}")
        records.append(
            PaperRecord(
                axis=axis,
                title=title,
                authors=str(item.get("authorString") or "").strip(),
                year=year,
                journal=journal,
                pmid=pmid,
                doi=doi,
                abstract=abstract,
                cited_by_count=int(item.get("citedByCount") or 0),
                sources=["europe_pmc"],
                accessions=accs,
                queries=[query],
            )
        )
    return records


def parse_pubmed_efetch_xml(xml_text: str, axis: str, query: str) -> list[PaperRecord]:
    records: list[PaperRecord] = []
    root = ET.fromstring(xml_text)
    for article in root.findall(".//PubmedArticle"):
        pmid_el = article.find(".//MedlineCitation/PMID")
        pmid = pmid_el.text.strip() if pmid_el is not None and pmid_el.text else None

        title_el = article.find(".//ArticleTitle")
        title = "".join(title_el.itertext()).strip().rstrip(".") if title_el is not None else ""
        if not title:
            continue

        journal_el = article.find(".//Journal/Title")
        journal = journal_el.text.strip() if journal_el is not None and journal_el.text else ""

        year = None
        for yp in (".//JournalIssue/PubDate/Year", ".//JournalIssue/PubDate/MedlineDate"):
            ye = article.find(yp)
            if ye is not None and ye.text:
                m = re.search(r"(19|20)\d{2}", ye.text)
                if m:
                    year = int(m.group(0))
                    break

        authors_list: list[str] = []
        for au in article.findall(".//AuthorList/Author"):
            ln = au.findtext("LastName")
            ini = au.findtext("Initials")
            if ln:
                authors_list.append(f"{ln} {ini}".strip() if ini else ln)
        authors = ", ".join(authors_list[:8]) + (" et al." if len(authors_list) > 8 else "")

        abs_parts = ["".join(a.itertext()).strip() for a in article.findall(".//Abstract/AbstractText")]
        abstract = " ".join(p for p in abs_parts if p)

        doi = None
        for aid in article.findall(".//PubmedData/ArticleIdList/ArticleId"):
            if aid.attrib.get("IdType") == "doi" and aid.text:
                doi = normalize_doi(aid.text)
                break

        records.append(
            PaperRecord(
                axis=axis,
                title=title,
                authors=authors,
                year=year,
                journal=journal,
                pmid=pmid,
                doi=doi,
                abstract=abstract,
                cited_by_count=0,
                sources=["pubmed"],
                accessions=extract_accessions(f"{title} {abstract}"),
                queries=[query],
            )
        )
    return records


def parse_openalex_response(payload: dict[str, Any], axis: str, query: str) -> list[PaperRecord]:
    records: list[PaperRecord] = []
    for item in payload.get("results", []):
        title = str(item.get("title") or "").strip().rstrip(".")
        if not title:
            continue
        abstract = reconstruct_openalex_abstract(item.get("abstract_inverted_index"))
        doi = normalize_doi(item.get("doi"))
        pmid_url = (item.get("ids") or {}).get("pmid")
        pmid = None
        if pmid_url:
            m = re.search(r"(\d+)$", str(pmid_url).rstrip("/"))
            if m:
                pmid = m.group(1)

        loc = item.get("primary_location") or {}
        src = loc.get("source") or {}
        journal = str(src.get("display_name") or "").strip()

        auths = [
            str((a.get("author") or {}).get("display_name") or "").strip()
            for a in (item.get("authorships") or [])[:8]
        ]
        auths = [a for a in auths if a]
        authors = ", ".join(auths) + (" et al." if len(item.get("authorships") or []) > 8 else "")

        year = item.get("publication_year")
        records.append(
            PaperRecord(
                axis=axis,
                title=title,
                authors=authors,
                year=int(year) if year else None,
                journal=journal,
                pmid=pmid,
                doi=doi,
                abstract=abstract,
                cited_by_count=int(item.get("cited_by_count") or 0),
                sources=["openalex"],
                accessions=extract_accessions(f"{title} {abstract}"),
                queries=[query],
            )
        )
    return records


def deduplicate_papers(papers: list[PaperRecord]) -> list[PaperRecord]:
    """Deduplicate papers within an axis by DOI -> PMID -> normalized title, merging metadata."""
    merged: list[PaperRecord] = []
    by_doi: dict[str, int] = {}
    by_pmid: dict[str, int] = {}
    by_title: dict[str, int] = {}

    for rec in papers:
        norm_doi = normalize_doi(rec.doi)
        norm_title = normalize_title(rec.title)
        match_idx: int | None = None
        if norm_doi and norm_doi in by_doi:
            match_idx = by_doi[norm_doi]
        elif rec.pmid and rec.pmid in by_pmid:
            match_idx = by_pmid[rec.pmid]
        elif norm_title and norm_title in by_title:
            match_idx = by_title[norm_title]

        if match_idx is None:
            idx = len(merged)
            clean_rec = PaperRecord(
                axis=rec.axis,
                title=rec.title,
                authors=rec.authors,
                year=rec.year,
                journal=rec.journal,
                pmid=rec.pmid,
                doi=norm_doi,
                abstract=rec.abstract,
                cited_by_count=rec.cited_by_count,
                sources=sorted(set(rec.sources)),
                accessions=sorted(set(rec.accessions)),
                queries=sorted(set(rec.queries)),
            )
            merged.append(clean_rec)
            if norm_doi:
                by_doi[norm_doi] = idx
            if rec.pmid:
                by_pmid[rec.pmid] = idx
            if norm_title:
                by_title[norm_title] = idx
        else:
            existing = merged[match_idx]
            if not existing.pmid and rec.pmid:
                existing.pmid = rec.pmid
                by_pmid[rec.pmid] = match_idx
            if not existing.doi and norm_doi:
                existing.doi = norm_doi
                by_doi[norm_doi] = match_idx
            if len(rec.abstract) > len(existing.abstract):
                existing.abstract = rec.abstract
            if len(rec.authors) > len(existing.authors):
                existing.authors = rec.authors
            if not existing.journal and rec.journal:
                existing.journal = rec.journal
            if existing.year is None and rec.year is not None:
                existing.year = rec.year
            existing.cited_by_count = max(existing.cited_by_count, rec.cited_by_count)
            existing.sources = sorted(set(existing.sources) | set(rec.sources))
            existing.accessions = sorted(set(existing.accessions) | set(rec.accessions))
            existing.queries = sorted(set(existing.queries) | set(rec.queries))

    return merged


def query_europe_pmc(query: str, axis: str, page_size: int = 15) -> list[PaperRecord]:
    params = urllib.parse.urlencode(
        {
            "query": query,
            "format": "json",
            "resultType": "core",
            "pageSize": str(page_size),
            "sort": "CITED desc",
        }
    )
    url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/search?{params}"
    payload = json.loads(_http_get_text(url))
    return parse_europe_pmc_response(payload, axis=axis, query=query)


def query_pubmed(query: str, axis: str, retmax: int = 15) -> list[PaperRecord]:
    search_params = urllib.parse.urlencode(
        {"db": "pubmed", "term": query, "retmax": str(retmax), "retmode": "json", "sort": "relevance"}
    )
    search_url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?{search_params}"
    search_data = json.loads(_http_get_text(search_url))
    pmids = search_data.get("esearchresult", {}).get("idlist", [])
    if not pmids:
        return []
    time.sleep(0.35)
    fetch_params = urllib.parse.urlencode({"db": "pubmed", "id": ",".join(pmids), "retmode": "xml"})
    fetch_url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?{fetch_params}"
    xml_text = _http_get_text(fetch_url)
    return parse_pubmed_efetch_xml(xml_text, axis=axis, query=query)


def query_openalex(query: str, axis: str, per_page: int = 12) -> list[PaperRecord]:
    params = urllib.parse.urlencode(
        {
            "search": query,
            "per-page": str(per_page),
            "sort": "relevance_score:desc",
        }
    )
    url = f"https://api.openalex.org/works?{params}"
    payload = json.loads(_http_get_text(url))
    return parse_openalex_response(payload, axis=axis, query=query)


def run_full_audit(output_json: Path, summary_md: Path, per_query_limit: int = 12) -> dict[str, Any]:
    all_axes: dict[str, list[dict[str, Any]]] = {}
    errors: list[str] = []
    stats: dict[str, dict[str, int]] = {}

    for axis, api_map in AXIS_QUERIES.items():
        raw_records: list[PaperRecord] = []
        api_counts: dict[str, int] = {"europe_pmc": 0, "pubmed": 0, "openalex": 0}

        for q in api_map.get("europe_pmc", []):
            try:
                recs = query_europe_pmc(q, axis=axis, page_size=per_query_limit)
                raw_records.extend(recs)
                api_counts["europe_pmc"] += len(recs)
            except Exception as exc:
                errors.append(f"[europe_pmc/{axis}] {q[:60]}: {exc}")
            time.sleep(0.25)

        for q in api_map.get("pubmed", []):
            try:
                recs = query_pubmed(q, axis=axis, retmax=per_query_limit)
                raw_records.extend(recs)
                api_counts["pubmed"] += len(recs)
            except Exception as exc:
                errors.append(f"[pubmed/{axis}] {q[:60]}: {exc}")
            time.sleep(0.35)

        for q in api_map.get("openalex", []):
            try:
                recs = query_openalex(q, axis=axis, per_page=per_query_limit)
                raw_records.extend(recs)
                api_counts["openalex"] += len(recs)
            except Exception as exc:
                errors.append(f"[openalex/{axis}] {q[:60]}: {exc}")
            time.sleep(0.25)

        deduped = deduplicate_papers(raw_records)
        deduped.sort(key=lambda r: (r.year or 0, r.cited_by_count), reverse=True)
        all_axes[axis] = [asdict(r) for r in deduped]
        api_counts["deduped_total"] = len(deduped)
        stats[axis] = api_counts
        print(f"[{axis}] raw={len(raw_records)} deduped={len(deduped)} counts={api_counts}", flush=True)

    result = {
        "stats": stats,
        "errors": errors,
        "axes": all_axes,
    }
    output_json.parent.mkdir(parents=True, exist_ok=True)
    output_json.write_text(json.dumps(result, indent=2, ensure_ascii=False), encoding="utf-8")

    # Write concise screening markdown for review / Carbon High handoff
    md_lines = [
        "# Screened Literature Metadata Dump (Programmatic API Retrieval)",
        "",
        "## Retrieval Stats",
        "",
        "| Axis | Europe PMC | PubMed | OpenAlex | Deduplicated Total |",
        "|---|---:|---:|---:|---:|",
    ]
    for axis, st in stats.items():
        md_lines.append(
            f"| `{axis}` | {st['europe_pmc']} | {st['pubmed']} | {st['openalex']} | **{st['deduped_total']}** |"
        )
    if errors:
        md_lines.extend(["", "## API Warnings", ""])
        for err in errors:
            md_lines.append(f"- {err}")

    for axis, items in all_axes.items():
        md_lines.extend(["", f"## {axis} ({len(items)} verified records)", ""])
        for i, rec in enumerate(items[:25], start=1):
            ids = []
            if rec["pmid"]:
                ids.append(f"PMID:{rec['pmid']}")
            if rec["doi"]:
                ids.append(f"DOI:{rec['doi']}")
            id_str = " / ".join(ids) if ids else "NO_ID"
            acc_str = f" | Accessions: {', '.join(rec['accessions'])}" if rec["accessions"] else ""
            md_lines.append(
                f"{i}. **{rec['title']}** ({rec['year']}, *{rec['journal']}*, cited={rec['cited_by_count']}) — {rec['authors']} [{id_str}]{acc_str}"
            )
            if rec["abstract"]:
                md_lines.append(f"   - Abstract: {rec['abstract'][:320]}...")

    summary_md.parent.mkdir(parents=True, exist_ok=True)
    summary_md.write_text("\n".join(md_lines) + "\n", encoding="utf-8")
    return result


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Run 4-axis programmatic literature audit via Europe PMC, PubMed, and OpenAlex.")
    parser.add_argument("--output-json", type=Path, required=True)
    parser.add_argument("--summary-md", type=Path, required=True)
    parser.add_argument("--limit", type=int, default=12)
    args = parser.parse_args(argv)
    run_full_audit(args.output_json, args.summary_md, per_query_limit=args.limit)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
