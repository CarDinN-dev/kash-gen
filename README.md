# KASH-gen

KASH-gen is a ClawBio skill for extracting clinically relevant phenotypes from a provided clinical history, harmonizes them across different ontology databases and recommends a gene list to be used during the tertiary analysis on the input VCF file. See [SKILL.md](SKILL.md) and [variant prioritisation](references/variant-prioritisation.md) for its methodology and requirements.

This repository contains the skill package, not the full ClawBio application. To run the registered ClawBio CLI, place it at `skills/kash-gen` in a compatible [ClawBio checkout](https://github.com/ClawBio/ClawBio) and follow the skill instructions. The variant workflow also requires Clinical Variant Reporter and locally configured, assembly-matched annotation resources.

The included Pfeiffer VCF is provided for demonstration. The VCF workflow requires a confirmed sample, gene list and reference assembly. Local VEP annotation is needed when suitable annotations are absent.

ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.
