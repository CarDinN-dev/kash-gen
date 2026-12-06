import importlib.util
from pathlib import Path

from hypothesis import given, strategies as st
import pytest


def helper():
    path = Path(__file__).resolve().parents[1] / "scripts" / "annotate_public_demo.py"
    spec = importlib.util.spec_from_file_location("kash_gen_public_vep", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@given(st.permutations(("C", "G")))
def test_api_replies_are_joined_by_exact_allele_even_out_of_order(returned_order):
    vep = helper()
    keys = [("4", 100, "A", "C"), ("4", 100, "A", "G")]

    def request(path, body):
        if path == vep.SEQUENCE:
            assert body == {"regions": ["4:100..100:1"]}
            return [{"query": "4:100..100:1", "id": "chromosome:GRCh37:4:100:100:1", "seq": "A"}]
        assert path == vep.VEP
        by_allele = {row.split()[4]: row for row in body["variants"]}
        symbols = {"C": "TEST", "G": "FGFR3"}
        return [{"input": by_allele[alt], "assembly_name": "GRCh37", "seq_region_name": "4",
                 "allele_string": f"A/{alt}",
                 "transcript_consequences": [{"variant_allele": alt, "gene_symbol": symbols[alt],
                                              "consequence_terms": ["missense_variant"], "canonical": 1}]}
                for alt in returned_order]

    rows = vep.annotate_batch(keys, request)
    source = "4\t100\t.\tA\tC,G\t40\tPASS\tDP=21\tGT:DP\t1/2:21"
    annotated = vep.append_csq(source, rows).split("\t")
    assert annotated[:7] + annotated[8:] == source.split("\t")[:7] + source.split("\t")[8:]
    csq = [dict(zip(vep.FIELDS, value.split("|"))) for value in annotated[7].split(";CSQ=")[1].split(",")]
    assert [(row["Allele"], row["SYMBOL"], row["ALLELE_NUM"]) for row in csq] == [("C", "TEST", "1"), ("G", "FGFR3", "2")]


def test_reference_mismatch_stops_before_vep():
    vep = helper()

    def request(path, body):
        assert path == vep.SEQUENCE
        return [{"query": "4:100..100:1", "id": "chromosome:GRCh37:4:100:100:1", "seq": "T"}]

    with pytest.raises(ValueError, match="reference allele"):
        vep.annotate_batch([("4", 100, "A", "C")], request)


def test_unverified_public_source_stops_before_network(tmp_path):
    vep = helper()
    source = tmp_path / "Pfeiffer.vcf.gz"
    source.write_bytes(b"not the verified public demo")

    def request(*args):
        pytest.fail("Unrecognized input must not reach the API")

    with pytest.raises(ValueError, match="checksum"):
        vep.annotate_demo(source, tmp_path / "annotated.vcf.gz", request=request)
