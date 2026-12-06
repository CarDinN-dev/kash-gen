"""Synthetic local handoff checks; no patient data or external services."""

import importlib.util
import json
import subprocess
from pathlib import Path

import pytest


def load_prioritizer():
    path = Path(__file__).resolve().parents[1] / "scripts" / "prioritize_vcf.py"
    spec = importlib.util.spec_from_file_location("kash_gen_test_prioritize", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


VCF = (
    '##fileformat=VCFv4.2\n##reference=GRCh38\n##VEP=115.2\n'
    '##INFO=<ID=CSQ,Number=.,Type=String,Description="Format: Allele|Consequence|IMPACT|SYMBOL|Feature|CANONICAL|ALLELE_NUM">\n'
    '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n'
    '7\t100\t.\tA\tG\t50\tPASS\tCSQ=G|missense_variant|MODERATE|CFTR|ENST0001|YES|1\tGT:DP:GQ\t0/1:20:50\n'
    '7\t101\t.\tC\tT\t50\tLowQual\tCSQ=T|missense_variant|MODERATE|CFTR|ENST0001|YES|1\tGT:DP:GQ\t0/1:20:50\n'
)


def test_annotated_calls_reach_reporter_and_filter_failed_sites(tmp_path):
    stage = load_prioritizer()
    reporter = stage.load_reporter()
    vcf = tmp_path / "synthetic.vcf"
    vcf.write_text(VCF, encoding="utf-8")
    annotated, info = reporter.prepare_local_vcf(vcf, tmp_path / "report", sample="SAMPLE")
    assert info["csq_coverage"] == {"carried_alleles_checked": 1, "carried_alleles_without_csq": 0}
    with annotated.open() as stream:
        calls = list(stage.reporter_calls(stream, {"CFTR": []}, sample="SAMPLE"))
    assert [(call["item"]["pos"], call["item"]["alt"]) for call in calls] == [(100, "G")]
    failures = reporter.run_local_review(calls, tmp_path / "report", annotated, info, "synthetic test", ["CFTR"])
    assert not failures
    assert (tmp_path / "report" / "report.md").is_file()
    with annotated.open() as stream:
        result = stage.triage_vcf(stream, {"CFTR": []}, sample="SAMPLE", reporter_failures=failures)
    assert result["counts"]["vcf_records"] == 2
    assert [(item["pos"], item["reason"]) for item in result["set_aside"]] == [(101, "site_filter_not_pass")]
    assert result["leading_variant"] is None


def test_missing_annotation_and_changed_calls_are_rejected(tmp_path):
    reporter = load_prioritizer().load_reporter()
    source = tmp_path / "source.vcf"
    source.write_text(VCF, encoding="utf-8")
    annotated, info = reporter.prepare_local_vcf(source, tmp_path / "verified-output", sample="SAMPLE",
                                                  reannotated_vcf=source, release=115)
    assert annotated == source
    assert info["mode"] == "verified_reannotation"
    missing = tmp_path / "missing.vcf"
    missing.write_text(VCF.replace("CSQ=G|missense_variant|MODERATE|CFTR|ENST0001|YES|1", "."), encoding="utf-8")
    with pytest.raises(ValueError, match="lack usable CSQ"):
        reporter.prepare_local_vcf(missing, tmp_path / "missing-output", sample="SAMPLE")
    changed = tmp_path / "changed.vcf"
    changed.write_text(VCF.replace("0/1:20:50", "1/1:20:50", 1), encoding="utf-8")
    with pytest.raises(ValueError, match="did not preserve"):
        reporter.prepare_local_vcf(source, tmp_path / "changed-output", sample="SAMPLE",
                                   reannotated_vcf=changed, release=115)


def test_approval_binds_exact_review_and_excludes_absent_features():
    stage = load_prioritizer()
    session = stage.load_helper("case_session")
    review = {"case_id": "synthetic", "review_schema": "kash-gen-review-v1",
              "findings": [{"subject": "patient", "status": "present", "resolution": "matched",
                            "hpo": {"id": "HP:0001250"}},
                           {"subject": "patient", "status": "absent", "resolution": "matched",
                            "hpo": {"id": "HP:0001945"}}],
              "phenopacket": {"phenotypicFeatures": [{"type": {"id": "HP:0001250"}},
                  {"type": {"id": "HP:0001945"}, "excluded": True}]}}
    raw = json.dumps(review).encode()
    payload = session.phenotype_payload(raw, ["HP:0001250"])
    receipt = session.receipt("phenotypes", payload)
    session.require(receipt, "phenotypes", payload)
    with pytest.raises(ValueError, match="verified present"):
        session.phenotype_payload(raw, ["HP:0001945"])
    changed = session.phenotype_payload(raw + b" ", ["HP:0001250"])
    with pytest.raises(ValueError, match="matching phenotypes approval"):
        session.require(receipt, "phenotypes", changed)


def test_open_source_custom_panel_runs_full_synthetic_cli(tmp_path):
    session = load_prioritizer().load_helper("case_session")
    review = {"case_id": "synthetic", "review_schema": "kash-gen-review-v1",
              "findings": [{"evidence": "seizure", "subject": "patient", "status": "present",
                            "resolution": "matched", "hpo": {"id": "HP:0001250", "label": "Seizure"}}],
              "phenopacket": {"phenotypicFeatures": [{"type": {"id": "HP:0001250", "label": "Seizure"}}]}}
    review_path = tmp_path / "review.json"
    review_path.write_text(json.dumps(review), encoding="utf-8")
    raw = review_path.read_bytes()
    phenotype = session.phenotype_payload(raw, ["HP:0001250"])
    proposal = {"schema": session.GENE_LIST_SCHEMA, "case_id": review["case_id"], "gene_source": "HPO",
                "review_sha256": phenotype["review_sha256"],
                "phenotype_approval": {"hpo_ids": phenotype["hpo_ids"], "approval": session.receipt("phenotypes", phenotype)},
                "origin": "custom", "genes": {}, "selected_genes": ["CFTR"], "selected_gene_links": {"CFTR": []},
                "gene_identifiers": {}, "gene_disease_evidence": {"by_symbol": {}, "sources": {"hpo_genes": {"source": "HPO"}}},
                "hpo": [{"id": "HP:0001250", "label": "Seizure"}], "hpo_pending": [],
                "hpo_without_gene_links": ["HP:0001250"], "unresolved_gene_links": [], "named_disease_evidence": {}}
    genes_path = tmp_path / "genes.json"
    genes_path.write_text(json.dumps(proposal), encoding="utf-8")
    choice = session.gene_list_payload(raw, genes_path.read_bytes())
    gene_approval = tmp_path / "gene-approval.json"
    gene_approval.write_text(json.dumps(session.receipt("gene-list", choice)), encoding="utf-8")
    vcf = tmp_path / "synthetic.vcf"
    vcf.write_text(VCF, encoding="utf-8")
    binding = session.variant_payload(raw, vcf, "SAMPLE", gene_list_sha256=choice["gene_list_sha256"])
    variant_approval = tmp_path / "variant-approval.json"
    variant_approval.write_text(json.dumps({**session.receipt("variant", binding), "sample": "SAMPLE"}), encoding="utf-8")
    script = Path(__file__).resolve().parents[1] / "scripts" / "prioritize_vcf.py"
    output = tmp_path / "variant.json"
    completed = subprocess.run(["uv", "run", "python", str(script), "--approved", "--approval", str(variant_approval),
                                "--review", str(review_path), "--gene-list", str(genes_path),
                                "--gene-approval", str(gene_approval), "--vcf", str(vcf),
                                "--sample", "SAMPLE", "--output", str(output)], capture_output=True, text=True)
    assert completed.returncode == 0, completed.stderr
    result = json.loads(output.read_text(encoding="utf-8"))
    assert result["gene_source"] == "HPO"
    assert result["clinical_variant_reporter"]["status"] == "completed"
    assert result["leading_variant"] is None
    assert "No association was found" in (tmp_path / "variant-report.md").read_text(encoding="utf-8")
