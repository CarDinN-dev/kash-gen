"""Annotate the checksum-pinned public Pfeiffer fixture through Ensembl GRCh37 REST."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
from pathlib import Path
import re
from time import sleep
from urllib.error import HTTPError, URLError
from urllib.parse import quote
from urllib.request import Request, urlopen


DEMO = Path(__file__).resolve().parents[1] / "examples" / "Pfeiffer.vcf.gz"
DEMO_HASH = "ac497e6d941b87bb96f0b4f2b0b612ec7e4d1d8d8bd2ba68d111961518f18f71"
SERVER = "https://grch37.rest.ensembl.org"
SEQUENCE = "/sequence/region/human"
VEP = "/vep/human/region?canonical=1&hgvs=1&vcf_string=1"
RELEASE = "/info/software"
SEQ = re.compile(r"[ACGTN]+")
FIELDS = (
    "Allele", "Consequence", "IMPACT", "SYMBOL", "Gene", "Feature_type", "Feature",
    "BIOTYPE", "HGVSc", "HGVSp", "CANONICAL", "DISTANCE", "SIFT", "PolyPhen", "ALLELE_NUM",
)


def request_json(path, body=None):
    headers = {"Accept": "application/json", "Content-Type": "application/json"}
    data = json.dumps(body).encode() if body is not None else None
    for attempt in range(3):
        try:
            with urlopen(Request(SERVER + path, data=data, headers=headers), timeout=45) as response:
                return json.load(response)
        except HTTPError as exc:
            if exc.code not in (429, 500, 502, 503, 504) or attempt == 2:
                raise ValueError(f"Ensembl {path.split('?')[0]} returned HTTP {exc.code}.") from None
            retry = exc.headers.get("Retry-After", "")
            sleep(float(retry) if retry.replace(".", "", 1).isdigit() else 2 ** attempt)
        except (TimeoutError, URLError):
            if attempt == 2:
                raise ValueError(f"Ensembl {path.split('?')[0]} was unreachable.") from None
            sleep(2 ** attempt)


def region(key):
    chrom, pos, ref, _ = key
    return f"{chrom}:{pos}..{pos + len(ref) - 1}:1"


def vep_input(key):
    chrom, pos, ref, alt = key
    return f"{chrom} {pos} . {ref} {alt} . . ."


def index_reply(rows, by, expected):
    if not isinstance(rows, list):
        raise ValueError("Ensembl did not return a list of records.")
    indexed = {}
    for row in rows:
        key = row.get(by) if isinstance(row, dict) else None
        if not isinstance(key, str) or key not in expected or key in indexed:
            raise ValueError(f"Ensembl returned an unexpected or duplicate {by}.")
        indexed[key] = row
    if indexed.keys() != expected:
        raise ValueError(f"Ensembl omitted one or more requested {by} records.")
    return indexed


def annotate_batch(keys, request=request_json):
    regions = list(dict.fromkeys(map(region, keys)))
    seqs = {}
    for i in range(0, len(regions), 50):
        requested = regions[i:i + 50]
        seqs.update(index_reply(request(SEQUENCE, {"regions": requested}), "query", set(requested)))
    for key in keys:
        record = seqs[region(key)]
        chrom, pos, ref, _ = key
        if (not record.get("id", "").endswith(f":GRCh37:{chrom}:{pos}:{pos + len(ref) - 1}:1")
                or record.get("seq", "").upper() != ref):
            raise ValueError("The Ensembl GRCh37 sequence did not verify a reference allele.")
    inputs = {vep_input(key): key for key in keys}
    replies = index_reply(request(VEP, {"variants": list(inputs)}), "input", inputs.keys())
    result = {}
    for raw, key in inputs.items():
        row = replies[raw]
        if row.get("assembly_name") != "GRCh37" or row.get("seq_region_name") != key[0]:
            raise ValueError("Ensembl VEP returned an unexpected assembly or chromosome.")
        alleles = row.get("allele_string", "").split("/")
        if len(alleles) != 2:
            raise ValueError("Expected one annotated alternate allele from Ensembl VEP.")
        consequences = []
        for group, feature_type, id_field in (
            ("transcript_consequences", "Transcript", "transcript_id"),
            ("regulatory_feature_consequences", "RegulatoryFeature", "regulatory_feature_id"),
            ("motif_feature_consequences", "MotifFeature", "motif_feature_id"),
            ("intergenic_consequences", "", ""),
        ):
            for item in row.get(group, []):
                terms = item.get("consequence_terms", [])
                if not terms or item.get("variant_allele") != alleles[1]:
                    raise ValueError("Ensembl returned a consequence without a matching alternate allele.")
                values = (
                    alleles[1], "&".join(terms), item.get("impact", ""), item.get("gene_symbol", ""),
                    item.get("gene_id", ""), feature_type, item.get(id_field, ""), item.get("biotype", ""),
                    item.get("hgvsc", ""), item.get("hgvsp", ""), "YES" if item.get("canonical") == 1 else "",
                    item.get("distance", ""), item.get("sift_prediction", ""), item.get("polyphen_prediction", ""),
                )
                consequences.append("|".join(quote(str(value), safe="-._:&%+><()") for value in values))
        if not consequences:
            raise ValueError("Ensembl VEP returned no allele-specific consequence.")
        result[key] = consequences
    return result


def record_keys(fields):
    chrom, pos, _, ref, alts, _, status = fields[:7]
    if status != "PASS":
        return
    for index, alt in enumerate(alts.split(","), 1):
        if alt in (".", "*", "<NON_REF>", "<*>"):
            continue
        if not SEQ.fullmatch(ref) or not SEQ.fullmatch(alt):
            raise ValueError("The public demo includes an unsupported allele representation.")
        yield index, (chrom, int(pos), ref, alt)


def append_csq(line, annotations):
    fields = line.split("\t")
    csq = [f"{entry}|{index}" for index, key in record_keys(fields) for entry in annotations[key]]
    if csq:
        prefix = "" if fields[7] == "." else fields[7] + ";"
        fields[7] = prefix + "CSQ=" + ",".join(csq)
    return "\t".join(fields)


def annotate_demo(source, output, *, request=request_json, progress=print):
    with source.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != DEMO_HASH:
            raise ValueError("The input checksum does not match the bundled public Pfeiffer demo.")
    if output.exists():
        raise ValueError("Choose a new annotation output path.")
    with gzip.open(source, "rt", encoding="utf-8") as stream:
        keys = list(dict.fromkeys(key for line in stream if not line.startswith("#")
                                  for _, key in record_keys(line.rstrip("\r\n").split("\t"))))
    release = request(RELEASE).get("release")
    if type(release) is not int or release < 1:
        raise ValueError("Cannot verify the live Ensembl software release.")
    batches = [keys[i:i + 100] for i in range(0, len(keys), 100)]
    annotations = {}
    pool = ThreadPoolExecutor(max_workers=4)
    try:
        for number, batch in enumerate(pool.map(lambda keys: annotate_batch(keys, request), batches), 1):
            annotations.update(batch)
            if number % 25 == 0:
                progress(f"Verified and annotated {len(annotations)}/{len(keys)} public alleles.")
    finally:
        pool.shutdown(cancel_futures=True)
    if request(RELEASE).get("release") != release:
        raise ValueError("The Ensembl release changed during annotation.")
    with gzip.open(source, "rt", encoding="utf-8") as stream, gzip.open(output, "xt", encoding="utf-8") as out:
        for line in stream:
            if line.startswith("#CHROM\t"):
                out.write(f'##VEP="v{release}" assembly="GRCh37" source="Ensembl_REST" '
                          f'ensembl_release="{release}" reference_check="Ensembl_sequence_API"\n')
                out.write(f'##INFO=<ID=CSQ,Number=.,Type=String,Description="Ensembl VEP REST. Format: {"|".join(FIELDS)}">\n')
            out.write(line if line.startswith("#") else append_csq(line.rstrip("\r\n"), annotations) + "\n")
    return release


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--approved-public-api", action="store_true", help="The user approves Ensembl queries for this public fixture")
    parser.add_argument("--output", type=Path, required=True, help="A new .vcf.gz path")
    args = parser.parse_args()
    if not args.approved_public_api or not args.output.name.endswith(".vcf.gz"):
        parser.error("Supply --approved-public-api and a new .vcf.gz output path.")
    try:
        release = annotate_demo(DEMO, args.output, progress=lambda message: print(message, flush=True))
        print(f"Verified public demo annotations from Ensembl release {release}.")
    except (OSError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
