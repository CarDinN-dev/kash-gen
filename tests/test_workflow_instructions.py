from pathlib import Path


def test_workflow_describes_hpo_gene_handoff_and_review():
    """The written workflow must match the implemented open-reference handoff."""
    root = Path(__file__).resolve().parents[1]
    skill = (root / "SKILL.md").read_text(encoding="utf-8")
    reference = (root / "references" / "variant-prioritisation.md").read_text(encoding="utf-8")
    assert "HPO genes_to_phenotype" in skill
    assert "only the confirmed genes" in skill
    assert "Clinical Variant Reporter" in skill
    assert "clinical review report" in skill
    assert "exclusively from live OMIM" not in skill
    assert "Search OMIM clinical synopses for each confirmed HPO code" not in reference


def test_named_demo_uses_supplied_vcf_without_assuming_sample_metadata():
    reference = (Path(__file__).resolve().parents[1] / "references" / "variant-prioritisation.md").read_text(encoding="utf-8")
    demo = reference.split("## Named public demonstration", 1)[1]
    assert "Pfeiffer.vcf.gz" in demo
    assert "confirm the subject sample" in demo
    assert "NA12878" not in demo
