"""Programmatic primary-source bibliographic & API verification for PIVOT-B peer review.

Queries live public APIs (NCBI GEO SOFT, PubMed E-utilities, Europe PMC REST + Full-Text XML,
OpenAlex, and Hugging Face Hub) to verify:
  1. Missing GEO series primary publications (GSE298547, GSE198478, GSE312490, GSE228409).
  2. Training corpora & model primary references (Tahoe-100M, LINCS L1000, SciPlex 3,
     google/cellgemma-e4b, Gemma, PyDESeq2, limma, Brainarray).
  3. Table 2 Class I HDAC IC50 primary references (Waldecker 2008, Kusaczuk 2015,
     Khan 2008, Bradner 2010, Lauffer 2013, Phiel 2001, Fellows 2018) with exact
     identifier and full-text/abstract numeric extraction.
  4. Suspected misattributions (Kugathasan2017, Grouls2022, Li2026, plus Vancamelbeke2019,
     Kendiukhov2026, ParadaVenegas2025, Eshleman2024, Hinrichsen2021) and verified
     replacement primary references.

Outputs raw JSON evidence bundle (for auditability) so no citation or numeric value is
ever guessed from memory.
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import re
import time
from typing import Any, Sequence
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET


USER_AGENT = "cellgemma-pivotb-citation-verifier/1.0 (academic-research)"


def _http_get_text(url: str, timeout: int = 12, retries: int = 1) -> str:
    last_err: Exception | None = None
    for attempt in range(retries + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read().decode("utf-8", errors="replace")
        except Exception as exc:  # pragma: no cover - network path
            last_err = exc
            if attempt < retries:
                time.sleep(0.5 + attempt)
    raise RuntimeError(f"HTTP GET failed for {url}: {last_err}")


def _http_get_json(url: str, timeout: int = 12, retries: int = 1) -> Any:
    return json.loads(_http_get_text(url, timeout=timeout, retries=retries))


def parse_geo_soft_text(text: str) -> dict[str, Any]:
    """Parse GEO SOFT quick series header into structured fields."""
    fields: dict[str, list[str]] = {}
    for line in text.splitlines():
        if line.startswith("!Series_"):
            key, sep, val = line[len("!Series_") :].partition("=")
            if sep:
                fields.setdefault(key.strip(), []).append(val.strip())
    return {
        "accession": (fields.get("geo_accession") or [""])[0],
        "title": " ".join(fields.get("title") or []),
        "status": " ".join(fields.get("status") or []),
        "submission_date": (fields.get("submission_date") or [""])[0],
        "last_update_date": (fields.get("last_update_date") or [""])[0],
        "pubmed_ids": [p.strip() for p in fields.get("pubmed_id", []) if p.strip()],
        "summary": " ".join(fields.get("summary") or []),
        "overall_design": " ".join(fields.get("overall_design") or []),
        "contact_name": "; ".join(fields.get("contact_name") or []),
        "contact_institute": "; ".join(fields.get("contact_institute") or []),
        "contact_country": "; ".join(fields.get("contact_country") or []),
        "relation": fields.get("relation") or [],
    }


def fetch_geo_soft(accession: str) -> dict[str, Any]:
    url = (
        "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?"
        + urllib.parse.urlencode(
            {"acc": accession, "targ": "self", "form": "text", "view": "quick"}
        )
    )
    return parse_geo_soft_text(_http_get_text(url))


def _iter_text(elem: ET.Element | None) -> str:
    if elem is None:
        return ""
    return " ".join("".join(elem.itertext()).split())


def parse_pubmed_efetch_xml(xml_text: str) -> list[dict[str, Any]]:
    """Parse NCBI PubMed efetch XML into structured bibliographic dictionaries."""
    root = ET.fromstring(xml_text)
    records: list[dict[str, Any]] = []
    for art in root.findall(".//PubmedArticle"):
        pmid = _iter_text(art.find(".//MedlineCitation/PMID"))
        article = art.find(".//Article")
        if article is None:
            continue
        title = _iter_text(article.find("ArticleTitle"))
        journal = _iter_text(article.find("Journal/Title"))
        journal_iso = _iter_text(article.find("Journal/ISOAbbreviation"))
        volume = _iter_text(article.find("Journal/JournalIssue/Volume"))
        issue = _iter_text(article.find("Journal/JournalIssue/Issue"))
        year = _iter_text(article.find("Journal/JournalIssue/PubDate/Year"))
        if not year:
            medline_date = _iter_text(article.find("Journal/JournalIssue/PubDate/MedlineDate"))
            m = re.search(r"\b(19|20)\d{2}\b", medline_date)
            year = m.group(0) if m else ""
        pages = _iter_text(article.find("Pagination/MedlinePgn"))
        if not pages:
            pages = _iter_text(article.find("ELocationID[@EIdType='pii']"))
        doi = ""
        pmcid = ""
        for aid in art.findall(".//PubmedData/ArticleIdList/ArticleId"):
            id_type = aid.attrib.get("IdType", "")
            val = _iter_text(aid)
            if id_type == "doi" and not doi:
                doi = val
            elif id_type == "pmc" and not pmcid:
                pmcid = val
        if not doi:
            doi = _iter_text(article.find("ELocationID[@EIdType='doi']"))
        authors: list[str] = []
        for au in article.findall("AuthorList/Author"):
            last = _iter_text(au.find("LastName"))
            fore = _iter_text(au.find("ForeName"))
            coll = _iter_text(au.find("CollectiveName"))
            if last:
                authors.append(f"{last}, {fore}" if fore else last)
            elif coll:
                authors.append(coll)
        abstract_parts = [_iter_text(ab) for ab in article.findall("Abstract/AbstractText")]
        abstract = " ".join(p for p in abstract_parts if p)
        records.append(
            {
                "pmid": pmid,
                "pmcid": pmcid,
                "doi": doi,
                "title": title,
                "authors": authors,
                "journal": journal,
                "journal_iso": journal_iso,
                "year": year,
                "volume": volume,
                "issue": issue,
                "pages": pages,
                "abstract": abstract,
            }
        )
    return records


def fetch_pubmed_by_pmids(pmids: Sequence[str]) -> list[dict[str, Any]]:
    clean = [str(p).strip() for p in pmids if str(p).strip()]
    if not clean:
        return []
    url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?"
        + urllib.parse.urlencode({"db": "pubmed", "id": ",".join(clean), "retmode": "xml"})
    )
    return parse_pubmed_efetch_xml(_http_get_text(url))


def search_pubmed_pmids(query: str, retmax: int = 10) -> list[str]:
    url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?"
        + urllib.parse.urlencode(
            {"db": "pubmed", "term": query, "retmax": str(retmax), "retmode": "json"}
        )
    )
    data = _http_get_json(url)
    return list(data.get("esearchresult", {}).get("idlist", []))


def parse_europe_pmc_record(raw: dict[str, Any]) -> dict[str, Any]:
    return {
        "pmid": str(raw.get("pmid") or ""),
        "pmcid": str(raw.get("pmcid") or ""),
        "doi": str(raw.get("doi") or ""),
        "source": str(raw.get("source") or ""),
        "title": str(raw.get("title") or ""),
        "author_string": str(raw.get("authorString") or ""),
        "journal": str(raw.get("journalTitle") or ""),
        "year": str(raw.get("pubYear") or ""),
        "volume": str(raw.get("journalVolume") or ""),
        "issue": str(raw.get("issue") or ""),
        "pages": str(raw.get("pageInfo") or ""),
        "abstract": str(raw.get("abstractText") or ""),
        "is_open_access": str(raw.get("isOpenAccess") or ""),
    }


def search_europe_pmc(query: str, page_size: int = 10) -> list[dict[str, Any]]:
    url = (
        "https://www.ebi.ac.uk/europepmc/webservices/rest/search?"
        + urllib.parse.urlencode(
            {
                "query": query,
                "resultType": "core",
                "format": "json",
                "pageSize": str(page_size),
            }
        )
    )
    data = _http_get_json(url)
    return [parse_europe_pmc_record(r) for r in data.get("resultList", {}).get("result", [])]


def fetch_europe_pmc_fulltext_plain(pmcid: str) -> str:
    """Fetch open-access PMC full-text XML from Europe PMC and strip XML tags to plain text."""
    pmcid_clean = pmcid.strip()
    if not pmcid_clean:
        return ""
    url = f"https://www.ebi.ac.uk/europepmc/webservices/rest/{urllib.parse.quote(pmcid_clean)}/fullTextXML"
    xml_text = _http_get_text(url, timeout=20, retries=1)
    root = ET.fromstring(xml_text)
    return " ".join("".join(root.itertext()).split())


def search_openalex(query: str, per_page: int = 5) -> list[dict[str, Any]]:
    url = "https://api.openalex.org/works?" + urllib.parse.urlencode(
        {"search": query, "per-page": str(per_page)}
    )
    data = _http_get_json(url)
    out: list[dict[str, Any]] = []
    for w in data.get("results", []):
        authors = [
            a.get("author", {}).get("display_name", "")
            for a in w.get("authorships", [])
            if a.get("author")
        ]
        loc = w.get("primary_location") or {}
        src = loc.get("source") or {}
        bib = w.get("biblio") or {}
        out.append(
            {
                "openalex_id": w.get("id", ""),
                "doi": (w.get("doi") or "").replace("https://doi.org/", ""),
                "pmid": ((w.get("ids") or {}).get("pmid") or "").replace(
                    "https://pubmed.ncbi.nlm.nih.gov/", ""
                ),
                "title": w.get("display_name") or w.get("title") or "",
                "authors": authors,
                "journal": src.get("display_name") or "",
                "year": str(w.get("publication_year") or ""),
                "volume": str(bib.get("volume") or ""),
                "issue": str(bib.get("issue") or ""),
                "pages": "-".join(
                    p for p in (bib.get("first_page"), bib.get("last_page")) if p
                ),
                "type": str(w.get("type") or ""),
                "cited_by_count": w.get("cited_by_count", 0),
            }
        )
    return out


def fetch_hf_model_metadata(repo_id: str) -> dict[str, Any]:
    meta_url = f"https://huggingface.co/api/models/{repo_id}"
    meta = _http_get_json(meta_url)
    readme_text = ""
    try:
        readme_text = _http_get_text(f"https://huggingface.co/{repo_id}/raw/main/README.md")
    except Exception:
        readme_text = ""
    return {
        "repo_id": repo_id,
        "sha": meta.get("sha", ""),
        "lastModified": meta.get("lastModified", ""),
        "gated": meta.get("gated", ""),
        "tags": meta.get("tags", []),
        "cardData": meta.get("cardData", {}),
        "readme_excerpt": readme_text[:8000],
    }


def extract_numeric_context_snippets(
    text: str,
    keywords: Sequence[str],
    window: int = 160,
    max_hits: int = 25,
) -> list[str]:
    """Return deduplicated text snippets around keyword matches that contain digits."""
    if not text:
        return []
    lower = text.lower()
    snippets: list[str] = []
    seen_spans: list[tuple[int, int]] = []
    for kw in keywords:
        kw_low = kw.lower()
        start = 0
        while True:
            idx = lower.find(kw_low, start)
            if idx == -1:
                break
            start = idx + len(kw_low)
            lo = max(0, idx - window)
            hi = min(len(text), idx + len(kw_low) + window)
            chunk = text[lo:hi].strip()
            if not re.search(r"\d", chunk):
                continue
            if any(abs(lo - s_lo) < window // 2 for s_lo, _ in seen_spans):
                continue
            seen_spans.append((lo, hi))
            snippets.append(chunk)
            if len(snippets) >= max_hits:
                return snippets
    return snippets


def format_bibtex_entry(key: str, rec: dict[str, Any], entry_type: str = "article") -> str:
    authors = rec.get("authors") or []
    author_str = " and ".join(authors) if isinstance(authors, list) else str(authors)
    lines = [f"@{entry_type}{{{key},"]
    if author_str:
        lines.append(f"  author = {{{author_str}}},")
    if rec.get("title"):
        lines.append(f"  title = {{{rec['title']}}},")
    if entry_type == "article" and rec.get("journal"):
        lines.append(f"  journal = {{{rec['journal']}}},")
    if rec.get("year"):
        lines.append(f"  year = {{{rec['year']}}},")
    if rec.get("volume"):
        lines.append(f"  volume = {{{rec['volume']}}},")
    if rec.get("issue"):
        lines.append(f"  number = {{{rec['issue']}}},")
    if rec.get("pages"):
        lines.append(f"  pages = {{{rec['pages']}}},")
    if rec.get("doi"):
        lines.append(f"  doi = {{{rec['doi']}}},")
    if rec.get("pmid"):
        lines.append(f"  pmid = {{{rec['pmid']}}},")
    if rec.get("pmcid"):
        lines.append(f"  pmcid = {{{rec['pmcid']}}},")
    lines.append("}")
    return "\n".join(lines)


def run_all_api_verifications(output_json: Path) -> dict[str, Any]:
    """Execute all live bibliographic API checks and write raw audit JSON."""
    results: dict[str, Any] = {
        "verified_at_utc": datetime.now(timezone.utc).isoformat(),
        "geo_datasets": {},
        "training_corpora_and_model": {},
        "table2_hdaci_sources": {},
        "misattribution_audit": {},
        "replacement_candidates": {},
    }

    # 1(a) Missing GEO 4 datasets
    for gse in ("GSE298547", "GSE198478", "GSE312490", "GSE228409"):
        print(f"[API] Fetching GEO {gse}...", flush=True)
        try:
            soft = fetch_geo_soft(gse)
        except Exception as exc:
            soft = {"accession": gse, "error": str(exc), "pubmed_ids": []}
        try:
            pubmed_recs = fetch_pubmed_by_pmids(soft["pubmed_ids"]) if soft.get("pubmed_ids") else []
        except Exception as exc:
            pubmed_recs = [{"error": str(exc)}]
        try:
            epmc_hits = search_europe_pmc(f'"{gse}"', page_size=5)
        except Exception as exc:
            epmc_hits = [{"error": str(exc)}]
        try:
            oa_hits = search_openalex(gse, per_page=3)
        except Exception as exc:
            oa_hits = [{"error": str(exc)}]
        results["geo_datasets"][gse] = {
            "geo_soft": soft,
            "linked_pubmed": pubmed_recs,
            "europe_pmc_accession_hits": epmc_hits,
            "openalex_accession_hits": oa_hits,
        }
        time.sleep(0.2)

    print("[API] Fetching training corpora & model refs...", flush=True)

    def _safe(label: str, fn: Any, *args: Any, **kwargs: Any) -> Any:
        try:
            print(f"[API] {label}...", flush=True)
            return fn(*args, **kwargs)
        except Exception as exc:
            print(f"[API] {label} FAILED: {exc}", flush=True)
            return {"error": str(exc)}

    # 1(b) Training corpora & model
    results["training_corpora_and_model"]["tahoe_100m_epmc"] = _safe(
        "tahoe_100m_epmc", search_europe_pmc, '"Tahoe-100M"', 5
    )
    results["training_corpora_and_model"]["tahoe_100m_openalex"] = _safe(
        "tahoe_100m_openalex", search_openalex, "Tahoe-100M Giga-Scale Single-Cell Perturbation", 5
    )
    l1000_pmids = _safe(
        "l1000_esearch",
        search_pubmed_pmids,
        'Subramanian[Author] AND "A Next Generation Connectivity Map"[Title] AND 2017[DP]',
        3,
    )
    results["training_corpora_and_model"]["lincs_l1000"] = (
        _safe("l1000_efetch", fetch_pubmed_by_pmids, l1000_pmids) if isinstance(l1000_pmids, list) else l1000_pmids
    )
    sciplex_pmids = _safe(
        "sciplex_esearch",
        search_pubmed_pmids,
        'Srivatsan[Author] AND "Massively multiplex chemical transcriptomics"[Title]',
        3,
    )
    results["training_corpora_and_model"]["sciplex3"] = (
        _safe("sciplex_efetch", fetch_pubmed_by_pmids, sciplex_pmids)
        if isinstance(sciplex_pmids, list)
        else sciplex_pmids
    )
    results["training_corpora_and_model"]["cellgemma_hf"] = _safe(
        "cellgemma_hf", fetch_hf_model_metadata, "google/cellgemma-e4b"
    )
    results["training_corpora_and_model"]["cellgemma_openalex"] = _safe(
        "cellgemma_openalex", search_openalex, "CellGemma single-cell perturbation", 5
    )
    results["training_corpora_and_model"]["gemma_openalex"] = _safe(
        "gemma_openalex", search_openalex, "Gemma Open Models Based on Gemini Research and Technology", 3
    )
    for key, q in (
        ("pydeseq2", 'Muzellec[Author] AND "PyDESeq2"[Title]'),
        ("limma", 'Ritchie[Author] AND "limma powers differential expression analyses"[Title]'),
        ("brainarray", 'Dai[Author] AND "Evolving gene/transcript definitions significantly alter"[Title]'),
    ):
        pmids = _safe(f"{key}_esearch", search_pubmed_pmids, q, 2)
        results["training_corpora_and_model"][key] = (
            _safe(f"{key}_efetch", fetch_pubmed_by_pmids, pmids) if isinstance(pmids, list) else pmids
        )
        time.sleep(0.2)

    # 1(c) Table 2 Class I HDAC IC50 primary references
    known_pmids = [
        "18562149",  # Currently cited for Waldecker 2008 — verify what paper this REALLY is!
        "18076639",  # Khan et al. 2008
        "20139990",  # Bradner et al. 2010
        "23897821",  # Lauffer et al. 2013
        "11473107",  # Phiel et al. 2001
        "29317660",  # Fellows et al. 2018
    ]
    fetched_list = _safe("table2_known_pmids", fetch_pubmed_by_pmids, known_pmids)
    fetched_table2 = {r["pmid"]: r for r in fetched_list} if isinstance(fetched_list, list) else {}
    results["table2_hdaci_sources"]["by_pmid"] = fetched_table2

    # Search for REAL Waldecker 2008 butyrate/HDAC paper
    waldecker_pmids = _safe(
        "waldecker_esearch", search_pubmed_pmids, "Waldecker[Author] AND butyrate[All Fields] AND 2008[DP]", 5
    )
    results["table2_hdaci_sources"]["waldecker_search_pubmed"] = (
        _safe("waldecker_efetch", fetch_pubmed_by_pmids, waldecker_pmids)
        if isinstance(waldecker_pmids, list)
        else waldecker_pmids
    )

    # Resolve Kusaczuk 2015 PMC4548981
    kusaczuk_epmc = _safe("kusaczuk_epmc", search_europe_pmc, "PMCID:PMC4548981", 3)
    results["table2_hdaci_sources"]["kusaczuk_pmc4548981_epmc"] = kusaczuk_epmc
    if isinstance(kusaczuk_epmc, list) and kusaczuk_epmc and kusaczuk_epmc[0].get("pmid"):
        results["table2_hdaci_sources"]["kusaczuk_pubmed"] = _safe(
            "kusaczuk_efetch", fetch_pubmed_by_pmids, [kusaczuk_epmc[0]["pmid"]]
        )

    # Search additional primary HDAC1 IC50 literature for butyrate / phenylbutyrate / valerate
    for label, q in (
        ("butyrate_hdac1_ic50_epmc", 'TITLE:("butyrate" OR "short-chain fatty") AND ("HDAC1" AND "IC50")'),
        ("phenylbutyrate_hdac_ic50_epmc", '"phenylbutyrate" AND ("HDAC1" OR "HDAC") AND "IC50"'),
        ("valerate_hdac_ic50_epmc", '("valerate" OR "valeric acid" OR "pentanoate") AND "HDAC" AND ("IC50" OR "inhibition")'),
        ("sekhavat_davie_butyrate", 'Sekhavat[Author] AND butyrate[Title] AND histone deacetylase'),
        ("gurvich_vpa_hdac", 'Gurvich[Author] AND "valproic acid"[Title] AND "histone deacetylase"'),
    ):
        if "epmc" in label:
            results["table2_hdaci_sources"][label] = _safe(label, search_europe_pmc, q, 5)
        else:
            pmids = _safe(f"{label}_esearch", search_pubmed_pmids, q, 3)
            results["table2_hdaci_sources"][label] = (
                _safe(f"{label}_efetch", fetch_pubmed_by_pmids, pmids) if isinstance(pmids, list) else pmids
            )
        time.sleep(0.2)

    # Extract full-text IC50 snippets from open-access PMC articles
    pmc_targets: list[tuple[str, str, tuple[str, ...]]] = [
        ("kusaczuk_2015", "PMC4548981", ("phenylbutyrate", "4-pba", "pba", "ic50", "hdac", "mm", "um")),
    ]
    for pmid, rec in fetched_table2.items():
        if rec.get("pmcid"):
            pmc_targets.append(
                (
                    f"pmid_{pmid}",
                    rec["pmcid"],
                    (
                        "ic50",
                        "hdac1",
                        "panobinostat",
                        "lbh589",
                        "belinostat",
                        "pxd101",
                        "vorinostat",
                        "saha",
                        "trichostatin",
                        "entinostat",
                        "ms-275",
                        "tacedinaline",
                        "ci-994",
                        "valproic",
                        "butyrate",
                        "phenylbutyrate",
                        "valerate",
                    ),
                )
            )
    wal_list = results["table2_hdaci_sources"]["waldecker_search_pubmed"]
    if isinstance(wal_list, list):
        for rec in wal_list:
            if rec.get("pmcid"):
                pmc_targets.append(
                    (
                        f"waldecker_{rec['pmid']}",
                        rec["pmcid"],
                        ("ic50", "butyrate", "valerate", "propionate", "hdac", "mm", "um"),
                    )
                )

    fulltext_snippets: dict[str, Any] = {}
    for tag, pmcid, kws in pmc_targets:
        plain = _safe(f"pmc_fulltext_{tag}_{pmcid}", fetch_europe_pmc_fulltext_plain, pmcid)
        if isinstance(plain, str):
            fulltext_snippets[tag] = {
                "pmcid": pmcid,
                "char_len": len(plain),
                "snippets": extract_numeric_context_snippets(plain, keywords=kws, window=200, max_hits=30),
            }
        else:
            fulltext_snippets[tag] = {"pmcid": pmcid, **plain}
        time.sleep(0.2)
    results["table2_hdaci_sources"]["pmc_fulltext_snippets"] = fulltext_snippets

    # 1(d) Misattribution audit: fetch exact abstracts for flagged citations
    flagged_pmids = [
        "28259484",  # Kugathasan2017
        "35977967",  # Grouls2022
        "42715312",  # Li2026
        "30919886",  # Vancamelbeke2019
        "42482180",  # Kendiukhov2026
        "41110099",  # ParadaVenegas2025
        "38295798",  # Eshleman2024
        "34847376",  # Hinrichsen2021
        "42587037",  # Koplev2026
    ]
    results["misattribution_audit"]["flagged_pubmed"] = _safe(
        "flagged_pubmed", fetch_pubmed_by_pmids, flagged_pmids
    )
    for pmid in ("42715312", "42482180", "42587037"):
        results["misattribution_audit"][f"epmc_{pmid}"] = _safe(
            f"epmc_{pmid}", search_europe_pmc, f"EXT_ID:{pmid}", 2
        )
        time.sleep(0.2)

    # Replacement candidates for Caco-2 butyrate oxidation / Warburg effect & propionate HDAC inhibition
    for label, q in (
        ("caco2_butyrate_oxidation", 'Donohoe[Author] AND butyrate[Title] AND Warburg[Title]'),
        ("caco2_vs_colonocyte_butyrate", '("Caco-2"[Title/Abstract] AND "butyrate oxidation"[Title/Abstract])'),
        ("propionate_hdac_colon", '(propionate[Title] AND "histone deacetylase"[Title/Abstract] AND (colon OR intestinal OR epithelial))'),
    ):
        pmids = _safe(f"{label}_esearch", search_pubmed_pmids, q, 5)
        results["replacement_candidates"][label] = (
            _safe(f"{label}_efetch", fetch_pubmed_by_pmids, pmids) if isinstance(pmids, list) else pmids
        )
        time.sleep(0.2)

    output_json.parent.mkdir(parents=True, exist_ok=True)
    output_json.write_text(json.dumps(results, indent=2, ensure_ascii=False), encoding="utf-8")
    return results


def main() -> None:
    parser = argparse.ArgumentParser(description="Verify PIVOT-B citations against live bibliographic APIs.")
    parser.add_argument(
        "--output-json",
        type=Path,
        default=Path("/tmp/pivotb_citation_api_audit.json"),
        help="Path to save raw API audit JSON.",
    )
    args = parser.parse_args()
    run_all_api_verifications(args.output_json)
    print(f"Saved API verification bundle to {args.output_json}")


if __name__ == "__main__":
    main()
