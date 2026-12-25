"""Unit tests for programmatic literature retrieval (Europe PMC, PubMed, OpenAlex)."""

from __future__ import annotations

from pathlib import Path

from src.audit.literature_search import (
    PaperRecord,
    deduplicate_papers,
    extract_accessions,
    parse_europe_pmc_response,
    parse_openalex_response,
    parse_pubmed_efetch_xml,
    reconstruct_openalex_abstract,
)


def test_reconstruct_openalex_abstract() -> None:
    inverted = {
        "Single-cell": [0],
        "perturbation": [1, 4],
        "models": [2],
        "predict": [3],
        "responses.": [5],
    }
    assert reconstruct_openalex_abstract(inverted) == "Single-cell perturbation models predict perturbation responses."
    assert reconstruct_openalex_abstract(None) == ""


def test_extract_accessions() -> None:
    text = "RNA-seq data are deposited under GSE200309, GSE123553, and E-MTAB-7860 (also SCP2959)."
    accs = extract_accessions(text)
    assert accs == ["E-MTAB-7860", "GSE123553", "GSE200309", "SCP2959"]


def test_parse_europe_pmc_response() -> None:
    payload = {
        "resultList": {
            "result": [
                {
                    "pmid": "31211831",
                    "doi": "10.1093/ibd/izz119",
                    "title": "Intestinal Inflammation Modulates the Epithelial Response to Butyrate.",
                    "authorString": "Ferrer-Picón E, Dotti I, Corraliza AM, Salas A.",
                    "pubYear": "2020",
                    "journalTitle": "Inflammatory Bowel Diseases",
                    "abstractText": "Organoids were treated with butyrate and TNF-alpha (GSE123553).",
                    "citedByCount": 120,
                    "source": "MED",
                }
            ]
        }
    }
    records = parse_europe_pmc_response(payload, axis="axis3_organoid_metabolites", query="butyrate")
    assert len(records) == 1
    rec = records[0]
    assert rec.pmid == "31211831"
    assert rec.doi == "10.1093/ibd/izz119"
    assert rec.year == 2020
    assert rec.accessions == ["GSE123553"]
    assert rec.sources == ["europe_pmc"]


def test_parse_pubmed_efetch_xml() -> None:
    xml_str = """<?xml version="1.0"?>
    <PubmedArticleSet>
      <PubmedArticle>
        <MedlineCitation>
          <PMID>39000001</PMID>
          <Article>
            <Journal>
              <Title>Nature Methods</Title>
              <JournalIssue><PubDate><Year>2025</Year></PubDate></JournalIssue>
            </Journal>
            <ArticleTitle>Deep-learning-based gene perturbation effect prediction does not yet outperform simple linear baselines.</ArticleTitle>
            <Abstract>
              <AbstractText>Simple linear baselines rival deep learning models on perturbation benchmarks.</AbstractText>
            </Abstract>
            <AuthorList>
              <Author><LastName>Ahlmann-Eltze</LastName><Initials>C</Initials></Author>
              <Author><LastName>Huber</LastName><Initials>W</Initials></Author>
            </AuthorList>
          </Article>
        </MedlineCitation>
        <PubmedData>
          <ArticleIdList>
            <ArticleId IdType="doi">10.1038/s41592-025-02772-6</ArticleId>
          </ArticleIdList>
        </PubmedData>
      </PubmedArticle>
    </PubmedArticleSet>
    """
    records = parse_pubmed_efetch_xml(xml_str, axis="axis2_benchmarks_critiques", query="perturbation")
    assert len(records) == 1
    rec = records[0]
    assert rec.pmid == "39000001"
    assert rec.doi == "10.1038/s41592-025-02772-6"
    assert rec.year == 2025
    assert "Ahlmann-Eltze C" in rec.authors
    assert rec.journal == "Nature Methods"


def test_parse_openalex_response() -> None:
    payload = {
        "results": [
            {
                "id": "https://openalex.org/W123456",
                "doi": "https://doi.org/10.1101/2025.01.01.000001",
                "title": "Benchmarking Single-Cell Perturbation Models",
                "publication_year": 2025,
                "cited_by_count": 42,
                "ids": {"pmid": "https://pubmed.ncbi.nlm.nih.gov/40000001"},
                "primary_location": {"source": {"display_name": "bioRxiv"}},
                "authorships": [{"author": {"display_name": "Jane Doe"}}],
                "abstract_inverted_index": {"We": [0], "evaluate": [1], "GSE200309.": [2]},
            }
        ]
    }
    records = parse_openalex_response(payload, axis="axis2_benchmarks_critiques", query="benchmark")
    assert len(records) == 1
    rec = records[0]
    assert rec.doi == "10.1101/2025.01.01.000001"
    assert rec.pmid == "40000001"
    assert rec.journal == "bioRxiv"
    assert rec.cited_by_count == 42
    assert rec.accessions == ["GSE200309"]


def test_deduplicate_papers_merges_by_doi_and_pmid() -> None:
    p1 = PaperRecord(
        axis="axis2_benchmarks_critiques",
        title="Perturbation Benchmark Study",
        authors="Smith J",
        year=2025,
        journal="Nature Methods",
        pmid="12345",
        doi="10.1038/example",
        abstract="",
        cited_by_count=10,
        sources=["pubmed"],
        accessions=[],
    )
    p2 = PaperRecord(
        axis="axis2_benchmarks_critiques",
        title="Perturbation Benchmark Study.",
        authors="Smith J, Lee K",
        year=2025,
        journal="Nature Methods",
        pmid=None,
        doi="10.1038/EXAMPLE",
        abstract="Longer verified abstract with GSE198478.",
        cited_by_count=25,
        sources=["openalex"],
        accessions=["GSE198478"],
    )
    merged = deduplicate_papers([p1, p2])
    assert len(merged) == 1
    m = merged[0]
    assert m.pmid == "12345"
    assert m.doi == "10.1038/example"
    assert m.cited_by_count == 25
    assert "GSE198478" in m.accessions
    assert sorted(m.sources) == ["openalex", "pubmed"]
    assert "Longer verified abstract" in m.abstract
