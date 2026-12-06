"""HPO release data and approval-bound gene selection."""

import importlib.util
import io
import json
from pathlib import Path

from hypothesis import given, strategies as st
import pytest


def load(name):
    path = Path(__file__).resolve().parents[1] / "scripts" / f"{name}.py"
    spec = importlib.util.spec_from_file_location(f"kash_test_{name}", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


HEADER = "ncbi_gene_id\tgene_symbol\thpo_id\thpo_name\tfrequency\tdisease_id\n"


def test_published_hpo_row_is_retained_with_source():
    """HPO genes_to_phenotype release, NAT2 / HP:0001939 / OMIM:243400, checked 2026-12-06."""
    row = "10\tNAT2\tHP:0001939\tAbnormality of metabolism/homeostasis\t-\tOMIM:243400\n"
    result = load("prioritize_vcf").phenotype_genes(io.StringIO(HEADER + row), {"HP:0001939"})
    assert result["NAT2"][0]["source"] == "HPO genes_to_phenotype"
    assert result["NAT2"][0]["disease_id"] == "OMIM:243400"


def test_unresolved_hpo_gene_is_audited():
    row = "10\t-\tHP:0001939\tAbnormality of metabolism/homeostasis\t-\tOMIM:243400\n"
    unresolved = []
    result = load("prioritize_vcf").phenotype_genes(io.StringIO(HEADER + row), {"HP:0001939"}, unresolved)
    assert result == {}
    assert unresolved[0]["reason"] == "unresolved_gene_symbol"


@given(st.sampled_from(["HP:0001939", "HP:0001250"]))
def test_hpo_parser_never_includes_unapproved_terms(term):
    rows = ("10\tNAT2\tHP:0001939\tAbnormality of metabolism/homeostasis\t-\tOMIM:243400\n"
            "11\tOTHER\tHP:0001250\tSeizure\t-\tORPHA:123\n")
    result = load("prioritize_vcf").phenotype_genes(io.StringIO(HEADER + rows), {term})
    assert all(row["hpo_id"] == term for entries in result.values() for row in entries)


def test_gene_list_approval_accepts_open_source_and_rejects_unapproved_hpo():
    session = load("case_session")
    review = {"case_id": "synthetic", "review_schema": "kash-gen-review-v1",
              "findings": [{"subject": "patient", "status": "present", "resolution": "matched", "hpo": {"id": "HP:0001939"}}],
              "phenopacket": {"phenotypicFeatures": [{"type": {"id": "HP:0001939"}}]}}
    raw = json.dumps(review).encode()
    payload = session.phenotype_payload(raw, ["HP:0001939"])
    approval = {"hpo_ids": payload["hpo_ids"], "approval": session.receipt("phenotypes", payload)}
    row = {"source": "HPO genes_to_phenotype", "gene_symbol": "NAT2", "ncbi_gene_id": "10",
           "hpo_id": "HP:0001939", "disease_id": "OMIM:243400"}
    proposal = {"schema": session.GENE_LIST_SCHEMA, "case_id": review["case_id"], "gene_source": "HPO",
                "review_sha256": payload["review_sha256"], "phenotype_approval": approval, "origin": "generated",
                "genes": {"NAT2": [row]}, "selected_genes": ["NAT2"], "selected_gene_links": {"NAT2": [row]}}
    session.gene_list_payload(raw, json.dumps(proposal).encode())
    row["hpo_id"] = "HP:0001250"
    with pytest.raises(ValueError):
        session.gene_list_payload(raw, json.dumps(proposal).encode())
