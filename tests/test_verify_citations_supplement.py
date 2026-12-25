"""Unit tests for src/audit/verify_citations_supplement.py (mocked API responses)."""

from __future__ import annotations

from src.audit.verify_citations_supplement import (
    extract_numeric_context_snippets,
    format_bibtex_entry,
    parse_europe_pmc_record,
    parse_geo_soft_text,
    parse_pubmed_efetch_xml,
)


SAMPLE_GEO_SOFT = """^SERIES = GSE298547
!Series_title = Example gut metabolite RNA-seq study
!Series_geo_accession = GSE298547
!Series_status = Public on Jan 15 2026
!Series_submission_date = May 01 2025
!Series_last_update_date = Jan 20 2026
!Series_pubmed_id = 39999999
!Series_summary = Line 1 of summary.
!Series_summary = Line 2 of summary.
!Series_overall_design = Treated vs control organoids.
!Series_contact_name = Jane,,Doe
!Series_contact_institute = Example University
"""

SAMPLE_GEO_SOFT_NO_PMID = """^SERIES = GSE312490
!Series_title = Unpublished GEO series
!Series_geo_accession = GSE312490
!Series_status = Public on Feb 01 2026
!Series_submission_date = Nov 01 2025
!Series_summary = Summary text here.
"""

SAMPLE_PUBMED_XML = """<?xml version="1.0" ?>
<PubmedArticleSet>
  <PubmedArticle>
    <MedlineCitation>
      <PMID Version="1">18076639</PMID>
      <Article>
        <Journal>
          <JournalIssue>
            <Volume>409</Volume>
            <Issue>2</Issue>
            <PubDate><Year>2008</Year></PubDate>
          </JournalIssue>
          <Title>The Biochemical journal</Title>
          <ISOAbbreviation>Biochem J</ISOAbbreviation>
        </Journal>
        <ArticleTitle>Determination of the class and isoform selectivity of small-molecule histone deacetylase inhibitors.</ArticleTitle>
        <Pagination><MedlinePgn>581-9</MedlinePgn></Pagination>
        <ELocationID EIdType="doi">10.1042/BJ20070779</ELocationID>
        <Abstract>
          <AbstractText>Belinostat inhibited HDAC1 with an IC50 of 27 nM and vorinostat with 10 nM.</AbstractText>
        </Abstract>
        <AuthorList>
          <Author><LastName>Khan</LastName><ForeName>Nadia</ForeName></Author>
          <Author><LastName>Jeffers</LastName><ForeName>Michael</ForeName></Author>
        </AuthorList>
      </Article>
    </MedlineCitation>
    <PubmedData>
      <ArticleIdList>
        <ArticleId IdType="pubmed">18076639</ArticleId>
        <ArticleId IdType="doi">10.1042/BJ20070779</ArticleId>
        <ArticleId IdType="pmc">PMC2267360</ArticleId>
      </ArticleIdList>
    </PubmedData>
  </PubmedArticle>
</PubmedArticleSet>
"""


def test_parse_geo_soft_text_extracts_fields_and_pmids() -> None:
    parsed = parse_geo_soft_text(SAMPLE_GEO_SOFT)
    assert parsed["accession"] == "GSE298547"
    assert parsed["title"] == "Example gut metabolite RNA-seq study"
    assert parsed["status"] == "Public on Jan 15 2026"
    assert parsed["pubmed_ids"] == ["39999999"]
    assert "Line 1 of summary." in parsed["summary"]
    assert "Line 2 of summary." in parsed["summary"]
    assert parsed["contact_institute"] == "Example University"


def test_parse_geo_soft_text_handles_missing_pmid() -> None:
    parsed = parse_geo_soft_text(SAMPLE_GEO_SOFT_NO_PMID)
    assert parsed["accession"] == "GSE312490"
    assert parsed["pubmed_ids"] == []


def test_parse_pubmed_efetch_xml_parses_full_bibliographic_fields() -> None:
    records = parse_pubmed_efetch_xml(SAMPLE_PUBMED_XML)
    assert len(records) == 1
    rec = records[0]
    assert rec["pmid"] == "18076639"
    assert rec["pmcid"] == "PMC2267360"
    assert rec["doi"] == "10.1042/BJ20070779"
    assert rec["year"] == "2008"
    assert rec["volume"] == "409"
    assert rec["issue"] == "2"
    assert rec["pages"] == "581-9"
    assert rec["authors"] == ["Khan, Nadia", "Jeffers, Michael"]
    assert "Belinostat inhibited HDAC1" in rec["abstract"]


def test_parse_europe_pmc_record() -> None:
    raw = {
        "pmid": "23897821",
        "pmcid": "PMC3772238",
        "doi": "10.1074/jbc.M113.490706",
        "title": "Histone deacetylase inhibitor kinetic rate constants.",
        "authorString": "Lauffer BE, Mintzer R.",
        "journalTitle": "J Biol Chem",
        "pubYear": "2013",
        "journalVolume": "288",
        "issue": "37",
        "pageInfo": "26926-26943",
        "abstractText": "CI-994 showed slow-binding kinetics on HDAC1.",
    }
    rec = parse_europe_pmc_record(raw)
    assert rec["pmid"] == "23897821"
    assert rec["pmcid"] == "PMC3772238"
    assert rec["doi"] == "10.1074/jbc.M113.490706"
    assert rec["pages"] == "26926-26943"


def test_extract_numeric_context_snippets_finds_ic50_hits() -> None:
    text = (
        "Introduction text without numbers. "
        "Tacedinaline (CI-994) inhibited HDAC1 with an IC50 of 0.41 uM and cellular EC50 of 12 uM. "
        "Other unrelated sentence."
    )
    hits = extract_numeric_context_snippets(text, keywords=("tacedinaline", "ci-994", "ic50"), window=80)
    assert len(hits) >= 1
    assert any("0.41 uM" in h for h in hits)


def test_format_bibtex_entry_produces_valid_article() -> None:
    rec = {
        "pmid": "18076639",
        "doi": "10.1042/BJ20070779",
        "title": "Determination of HDAC selectivity",
        "authors": ["Khan, Nadia", "Jeffers, Michael"],
        "journal": "Biochemical Journal",
        "year": "2008",
        "volume": "409",
        "issue": "2",
        "pages": "581--589",
    }
    bib = format_bibtex_entry("Khan2008", rec)
    assert "@article{Khan2008," in bib
    assert "Khan, Nadia and Jeffers, Michael" in bib
    assert "pmid = {18076639}" in bib
    assert "doi = {10.1042/BJ20070779}" in bib
