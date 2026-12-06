"""The runner must identify results with the version declared by the skill."""

import importlib.util
from pathlib import Path

import yaml


def test_runner_version_matches_skill_metadata():
    skill = Path(__file__).resolve().parents[1]
    metadata = yaml.safe_load((skill / "SKILL.md").read_text(encoding="utf-8").split("---", 2)[1])
    spec = importlib.util.spec_from_file_location("kash_gen_version_test", skill / "kash_gen.py")
    runner = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(runner)
    assert runner.VERSION == metadata["metadata"]["version"]
