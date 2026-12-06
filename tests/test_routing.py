from pathlib import Path
import importlib.util


def test_kash_gen_phenotype_query_routes_to_skill():
    path = Path(__file__).resolve().parents[2] / "bio-orchestrator" / "orchestrator.py"
    spec = importlib.util.spec_from_file_location("kash_gen_test_orchestrator", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    skill, hint = module.detect_skill_with_hint_from_query("extract phenotypes")
    assert skill == "kash-gen"
    assert "approved public vocabulary" in hint
