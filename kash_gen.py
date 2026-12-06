
"""ClawBio runner for approved phenotype vocabulary lookups and the synthetic demo."""

import argparse
import importlib.util
import json
import sys
from pathlib import Path

SKILL_DIR = Path(__file__).resolve().parent
ROOT = SKILL_DIR.parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from clawbio.common.checksums import sha256_file
from clawbio.common.report import DISCLAIMER, Dataset, write_result_json
from clawbio.common.reproducibility import (
    ReproCommand,
    ReproPath,
    write_checksums,
    write_environment_yml,
    write_portable_commands_sh,
)

SKILL = "kash-gen"
VERSION = "0.7.0"


def load_helper(name):
    spec = importlib.util.spec_from_file_location(f"kash_gen_{name}", SKILL_DIR / "scripts" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def datasets_for(lookup):
    datasets = set()
    for row in lookup.get("lookups", []):
        for record in row["records"]:
            namespace = {
                "Monarch v3":"https://api-v3.monarchinitiative.org",
            }.get(record["source"], "https://www.ebi.ac.uk")
            datasets.add(Dataset(namespace, row["ontology"], record["version"]))
    if (umls := lookup.get("umls")) and umls["records"]:
        for record in umls["records"]:
            datasets.add(Dataset("https://uts-ws.nlm.nih.gov", "UMLS", record["version"]))
    if enrichment := lookup.get("enrichment"):
        for record in enrichment["disease"]["records"]:
            if record.get("version"):
                if record.get("version_kind") == "monarch_kg":
                    datasets.add(Dataset("https://api-v3.monarchinitiative.org", "disease concepts", record["version"]))
                else:
                    datasets.add(Dataset("https://www.ebi.ac.uk", "mondo", record["version"]))
        for group in enrichment.get("orphanet", {}).values():
            for kind, entry in group.items():
                if entry.get("version"):
                    namespace = ("https://api-v3.monarchinitiative.org" if entry["source"] == "Monarch v3"
                                 else "https://api.orphadata.com")
                    datasets.add(Dataset(namespace, f"Orphanet {kind}", entry["version"]))
        gencc = enrichment.get("gencc", {})
        if gencc.get("version"):
            namespace = ("https://api-v3.monarchinitiative.org" if gencc["source"] == "Monarch v3"
                         else "https://thegencc.org")
            datasets.add(Dataset(namespace, "GenCC submissions check", gencc["version"]))
        if enrichment.get("omim", {}).get("records"):
            datasets.add(Dataset("https://api.omim.org", "OMIM", lookup["checked_on"]))
    return sorted(datasets)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    choice = parser.add_mutually_exclusive_group(required=True)
    choice.add_argument("--input", type=Path, help="Approved vocabulary request JSON")
    choice.add_argument("--demo", action="store_true", help="Synthetic review verified using live ontology APIs")
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    source = SKILL_DIR / "examples" / "synthetic_review.json" if args.demo else args.input.resolve()
    try:
        if not args.demo and source.stat().st_size > 32_768:
            raise ValueError("Lookup input is too large.")
        payload = json.loads(source.read_text(encoding="utf-8-sig"))
        if any((args.output / name).exists() for name in ("report.md", "result.json", "phenopacket.json", "reproducibility")):
            parser.exit(2, "Choose an output directory without existing phenotype report files.\n")
        if args.demo:
            review = load_helper("export_review")
            result = review.build_review(payload)
            report = review.render(result)
            datasets = sorted({
                Dataset(
                    "https://api-v3.monarchinitiative.org" if hpo["verified_source"] == "Monarch v3"
                    else "https://www.ebi.ac.uk",
                    "HPO", hpo["verified_version"],
                )
                for finding in result["findings"]
                if (hpo := finding.get("hpo")) and "verified_source" in hpo
            })
            summary = {
                "exported": len(result["phenopacket"]["phenotypicFeatures"]),
                "verification_pending": sum(f["resolution"] == "verification_pending" for f in result["findings"]),
                "synthetic": True,
            }
        else:
            result = load_helper("lookup").run_approved_input(payload)
            datasets = datasets_for(result)
            summary = {"queries": len(result["lookups"]), "checks": [row["status"] for row in result["lookups"]]}
            lines = ["# Phenotype vocabulary lookup", "", DISCLAIMER, ""]
            for row in result["lookups"]:
                lines.append(f"- {row['source']} · {row['status']} · {len(row['records'])} candidate(s)")
            report = "\n".join(lines) + "\n"
    except (OSError, ValueError):
        parser.exit(2, "Unable to process the input. Provide a locally approved vocabulary request JSON and a writable output directory.\n")

    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    report_file = output / "report.md"
    report_file.write_text(report, encoding="utf-8")
    outputs = [report_file]
    if args.demo:
        packet = output / "phenopacket.json"
        packet.write_text(json.dumps(result["phenopacket"], indent=2) + "\n", encoding="utf-8")
        outputs.append(packet)
    outputs.append(write_result_json(output, SKILL, VERSION, summary, result,
                                     input_checksum=sha256_file(source), datasets=datasets))
    flags = ["--demo"] if args.demo else ["--input", ReproPath(source)]
    write_portable_commands_sh(output, ReproCommand(
        Path(__file__), [*flags, "--output", ReproPath(output / "replay", anchor="output_dir")],
    ), repo_root=ROOT)
    write_environment_yml(output, SKILL, [])
    write_checksums(outputs, output, anchor=output)


if __name__ == "__main__":
    main()
