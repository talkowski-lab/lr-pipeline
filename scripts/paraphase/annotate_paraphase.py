#!/usr/bin/env python3
"""Prepare and interpret Paraphase 4.0.0 outputs for Mendelian candidates.

Standard-library only. WDL supplies offline VEP JSONL and an allele-normalized
ClinVar-annotated VCF between the prepare and report stages. No live APIs.
"""

import argparse
import bisect
import csv
import gzip
import hashlib
import io
import json
import re
import shutil
import statistics
import subprocess
import sys
import tarfile
import tempfile
from pathlib import Path, PurePosixPath
from urllib.parse import unquote

VERSION = "0.3.0"
INTERPRETERS = {
    "smn1": ("SMN1", "smn1", {"autosomal_recessive"}),
    "pms2": ("PMS2", "pms2", {"autosomal_recessive", "autosomal_dominant"}),
    "rccx": ("CYP21A2", "rccx", {"autosomal_recessive"}),
    "f8": ("F8", "f8", {"x_linked"}),
}


def read_json(path):
    with open(path) as handle:
        return json.load(handle)


def write_json(path, data):
    Path(path).write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")


def digest(path):
    sha = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            sha.update(chunk)
    return sha.hexdigest()


def load_rules(path):
    rules = read_json(path)
    if (rules["schema_version"], rules["paraphase_version"], rules["genome_build"]) != (
        1,
        "4.0.0",
        "GRCh38",
    ):
        raise ValueError("Only rules schema 1 / Paraphase 4.0.0 / GRCh38 supported")
    if rules["report_carriers"] is not False:
        raise ValueError("Carrier reporting is not supported")
    if rules["min_depth"] < 1 or not 0 < rules["min_alt_fraction"] <= 1:
        raise ValueError("Invalid quality thresholds")
    ids = set()
    for rule in rules["associations"]:
        if rule["id"] in ids:
            raise ValueError("Duplicate association id")
        ids.add(rule["id"])
        gene, region, inheritance = INTERPRETERS[rule["interpreter"]]
        if (rule["gene"], rule["region"]) != (gene, region):
            raise ValueError("Interpreter does not support this gene/region")
        if rule["inheritance"] not in inheritance:
            raise ValueError("Unsupported inheritance for interpreter")
        if rule["mechanism"] != "loss_of_function" or not rule["sources"]:
            raise ValueError("Only sourced loss-of-function associations supported")
        if rule["interpreter"] != "f8":
            if not rule["transcripts"] or len(rule["transcript_interval"]) != 3:
                raise ValueError("Transcript and GRCh38 interval required")
    return rules


def vcf_rows(path):
    opener = gzip.open if str(path).endswith((".gz", ".bgz")) else open
    columns = None
    with opener(path, "rt") as handle:
        for line in handle:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                columns = line.rstrip().split("\t")
                if len(columns) != len(set(columns)):
                    raise ValueError("Duplicate VCF columns")
                yield columns, None
            elif line.strip():
                fields = line.rstrip("\n").split("\t")
                if columns is None or len(fields) != len(columns):
                    raise ValueError(f"Malformed VCF: {path}")
                yield columns, fields
    if columns is None:
        raise ValueError(f"VCF header missing: {path}")


def info_fields(value):
    return dict(part.split("=", 1) for part in value.split(";") if "=" in part)


def base_hap(name):
    return name[:-4] if name.endswith("_cp2") else name


def vcf_column_shape(region, call, columns, allowed):
    """Name the Paraphase 4.0.0 shape of VCF columns its JSON does not list.

    homozygous_fallback: with no heterozygous sites and no final haplotypes,
    Paraphase writes one haplotype as two columns, {gene}_homozygous_hap1 and
    {gene}_homozygous_hap1_cp2 (src/io/vcf/writer.rs, build_hap_info).
    two_copy_cleared_after_vcf: per-gene VCFs are written before a cross-gene
    step that clears TNXB's total_cn and two_copy_haplotypes when its copy
    number exceeds rccx's (src/toolkit/update_calls.rs, adjusted_tnxb_call),
    so the TNXB VCF keeps _cp2 columns of final haplotypes.
    Returns None for anything else.
    """
    names = set(call["final_haplotypes"].values())
    if (
        not names
        and not call.get("heterozygous_sites")
        and columns == [f"{region}_homozygous_hap1", f"{region}_homozygous_hap1_cp2"]
    ):
        return "homozygous_fallback"
    if (
        region == "TNXB"
        and call["total_cn"] is None
        and not call["two_copy_haplotypes"]
        and len(set(columns)) == len(columns)
        and set(columns) - allowed <= {h + "_cp2" for h in names}
    ):
        return "two_copy_cleared_after_vcf"
    return None


def variant_id(chrom, pos, ref, alt):
    key = f"{chrom}:{pos}:{ref}:{alt}"
    return "pp_" + hashlib.sha256(key.encode()).hexdigest()[:24]


def unpack_vcfs(archive_path, sample_id, regions):
    """Read the runner's <sample>_paraphase_vcfs/<sample>_<region>.vcf layout."""
    if (
        not sample_id
        or sample_id in {".", ".."}
        or "/" in sample_id
        or "\\" in sample_id
    ):
        raise ValueError("Archive sample_id must be a single filename component")
    directory = sample_id + "_paraphase_vcfs"
    expected = {
        f"{directory}/{sample_id}_{region}{suffix}": region
        for region in regions
        for suffix in (".vcf", ".vcf.gz", ".vcf.bgz")
    }
    destination = Path(tempfile.mkdtemp(prefix="paraphase_vcfs_", dir="."))
    vcfs, members = {}, {}
    with tarfile.open(archive_path, "r:gz") as archive:
        for member in archive:
            path = PurePosixPath(member.name)
            if path.is_absolute() or ".." in path.parts:
                raise ValueError(f"Unsafe VCF archive path: {member.name}")
            if member.isdir() and str(path) in {".", directory}:
                continue
            if not member.isfile():
                raise ValueError(
                    f"VCF archive must contain regular files: {member.name}"
                )
            region = expected.get(str(path))
            if region is None:
                raise ValueError(
                    "VCF archive member does not match sample/JSON regions: "
                    f"{member.name}"
                )
            if region in vcfs:
                raise ValueError(f"Duplicate region in VCF archive: {region}")
            target = destination / path.name
            with archive.extractfile(member) as source, target.open("xb") as out:
                shutil.copyfileobj(source, out)
            vcfs[region] = str(target)
            members[region] = member.name
    if not vcfs:
        raise ValueError("Supplied VCF archive contains no region VCFs")
    return vcfs, members


def prepare(request):
    request = dict(request)
    rules = load_rules(request["rules"])
    request.setdefault("region_vcfs", [])
    if isinstance(request["region_vcfs"], list):
        names = request.get("region_names", [])
        if len(names) != len(request["region_vcfs"]) or len(set(names)) != len(names):
            raise ValueError("region_names must be unique and match region_vcfs length")
        request["region_vcfs"] = dict(zip(names, request["region_vcfs"]))
    for field in ("paraphase_version", "genome_build"):
        if request[field] != rules[field]:
            raise ValueError(f"Unsupported {field}: {request[field]}")
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", request["prefix"]):
        raise ValueError("Prefix must contain only letters, digits, _, . and -")
    raw = read_json(request["paraphase_json"])
    if not isinstance(raw, dict) or not raw:
        raise ValueError("Expected a nonempty region-keyed Paraphase JSON object")
    archive_members = {}
    if request.get("paraphase_vcfs"):
        if request["region_vcfs"]:
            raise ValueError("Supply a VCF tarball or explicit region VCFs, not both")
        request["region_vcfs"], archive_members = unpack_vcfs(
            request["paraphase_vcfs"], request["sample_id"], raw
        )
    payload = {"sample_id": request["sample_id"], "regions": {}, "sites": {}}
    for region, call in raw.items():
        if not isinstance(call, dict):
            raise ValueError(f"Invalid region object: {region}")
        required = {
            "region_name",
            "failed_for_coverage",
            "final_haplotypes",
            "two_copy_haplotypes",
            "region_specific_info",
            "total_cn",
        }
        if not required <= call.keys() or call["region_name"] != region:
            raise ValueError(f"Not a v4.0.0 region object: {region}")
        if not isinstance(call["failed_for_coverage"], bool):
            raise ValueError("failed_for_coverage must be boolean")
        info = call["region_specific_info"]
        if not call["failed_for_coverage"]:
            region_required = {
                "smn1": {"smn1_cn", "smn1_haplotypes"},
                "pms2": {"gene_cn"},
                "rccx": {"annotated_alleles", "phasing_success"},
                "f8": {"sv_called"},
            }.get(region, set())
            if not region_required <= info.keys():
                raise ValueError(f"Missing v4.0.0 region-specific fields: {region}")
        for cn in [call["total_cn"]] + [
            info.get(k) for k in ("gene_cn", "smn1_cn", "smn2_cn")
        ]:
            if cn is not None and (type(cn) is not int or cn < 0):
                raise ValueError("Copy number must be a nonnegative integer or null")
        names = list(call["final_haplotypes"].values())
        if len(set(names)) != len(names):
            raise ValueError(f"Duplicate haplotype names in {region}")
        duplicates = call["two_copy_haplotypes"]
        if not set(duplicates) <= set(names) or len(set(duplicates)) != len(duplicates):
            raise ValueError(f"Invalid two_copy_haplotypes in {region}")
        keep = {
            k: v
            for k, v in call.items()
            if k
            not in {
                "read_details",
                "unique_supporting_reads",
                "nonunique_supporting_reads",
                "assembled_haplotypes",
                "sites_for_phasing",
            }
        }
        keep.update(
            {
                "vcf_present": False,
                "vcf_haplotypes": [],
                "calls": [],
                "no_calls": [],
                "no_call_sites": [],
                "vcf_alleles": [],
            }
        )
        payload["regions"][region] = keep
    for region, path in request["region_vcfs"].items():
        if region not in raw:
            raise ValueError(f"VCF region absent from JSON: {region}")
        call = payload["regions"][region]
        names = set(call["final_haplotypes"].values())
        allowed = names | {h + "_cp2" for h in call["two_copy_haplotypes"]}
        copy_dp = {}
        for header, fields in vcf_rows(path):
            if fields is None:
                if set(header[9:]) - allowed:
                    # Only the two known upstream shapes are kept; Report
                    # handles a rule region in the homozygous fallback.
                    shape = vcf_column_shape(region, call, header[9:], allowed)
                    if shape is None:
                        raise ValueError(f"VCF haplotypes absent from JSON: {region}")
                    call["vcf_column_shape"] = shape
                call["vcf_present"] = True
                call["vcf_haplotypes"] = header[9:]
                continue
            info = info_fields(fields[7])
            if "HPBOUND" in info and "vcf_hpbound" not in call:
                call["vcf_hpbound"] = dict(
                    zip(header[9:], info["HPBOUND"].split(","))
                )
            if "ALLELE" in info:
                alleles = [x.split("+") for x in info["ALLELE"].split(",")]
                previous = call["vcf_alleles"]
                if previous and previous != alleles:
                    raise ValueError(f"Inconsistent VCF ALLELE values: {region}")
                call["vcf_alleles"] = alleles
            formats = fields[8].split(":") if len(fields) > 8 else []
            alts = fields[4].split(",")

            def add_site(alt):
                key = variant_id(fields[0], fields[1], fields[3], alt)
                payload["sites"][key] = {
                    "id": key,
                    "chrom": fields[0],
                    "pos": int(fields[1]),
                    "ref": fields[3],
                    "alt": alt,
                    "small_variant": bool(
                        re.fullmatch("[ACGTN]+", alt)
                        and re.fullmatch("[ACGTN]+", fields[3])
                    ),
                }
                return key

            for hap, value in zip(header[9:], fields[9:]):
                data = dict(zip(formats, value.split(":")))
                gt = data.get("GT", ".")
                if gt == ".":
                    # Record where the copy is blank and which alleles it could
                    # carry there, so Report can tell a blank at a qualifying
                    # site from routine blanks (mostly homopolymer indels).
                    call["no_calls"].append(hap)
                    call["no_call_sites"].append(
                        {"haplotype": hap, "ids": [add_site(a) for a in alts if a != "."]}
                    )
                    continue
                if not gt.isdigit() or int(gt) > len(alts):
                    raise ValueError(f"Expected haploid GT in {region}: {gt}")
                if data.get("DP", ".").isdigit():
                    copy_dp.setdefault(hap, []).append(int(data["DP"]))
                if int(gt) == 0:
                    continue
                alt = alts[int(gt) - 1]
                key = add_site(alt)
                dp = int(data["DP"]) if data.get("DP", ".").isdigit() else None
                ad = data.get("AD", ".").split(",")
                support = (
                    int(ad[int(gt)])
                    if len(ad) > int(gt) and ad[int(gt)].isdigit()
                    else None
                )
                call["calls"].append(
                    {
                        "id": key,
                        "haplotype": hap,
                        "filter": fields[6],
                        "dp": dp,
                        "alt_depth": support,
                    }
                )
        # Paraphase writes one record per ALT at a multi-allelic position, and a
        # copy carrying one ALT is blank in the others. Such a copy is called at
        # that position: only a copy blank in every record there is unassessed.
        carried = {
            (item["haplotype"], payload["sites"][item["id"]]["pos"])
            for item in call["calls"]
        }
        call["no_call_sites"] = [
            blank
            for blank in call["no_call_sites"]
            if not blank["ids"]
            or (blank["haplotype"], payload["sites"][blank["ids"][0]]["pos"])
            not in carried
        ]
        # Median VCF depth of each copy over the records where it is called
        # (ref or alt). A copy's reference call at a site the sample has no
        # record for is inferred from its span, so cohort steps need this to
        # tell a well-covered reference copy from a thin one.
        call["copy_depth"] = {
            hap: {"median_dp": float(statistics.median(values)), "n_records": len(values)}
            for hap, values in sorted(copy_dp.items())
        }
    contigs = {}
    with open(request["ref_fai"]) as handle:
        for line in handle:
            name, length, *_ = line.split()
            contigs[name] = int(length)
    prefix = request["prefix"]
    with open(prefix + ".sites.vcf", "w") as handle:
        handle.write("##fileformat=VCFv4.2\n")
        for chrom, length in contigs.items():
            handle.write(f"##contig=<ID={chrom},length={length}>\n")
        handle.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for key, site in sorted(payload["sites"].items()):
            if site["chrom"] not in contigs:
                raise ValueError(f"Contig absent from reference: {site['chrom']}")
            if site["small_variant"]:
                handle.write(
                    "\t".join(
                        map(
                            str,
                            [
                                site["chrom"],
                                site["pos"],
                                key,
                                site["ref"],
                                site["alt"],
                                ".",
                                "PASS",
                                ".",
                            ],
                        )
                    )
                    + "\n"
                )
    files = {
        "paraphase_json": request["paraphase_json"],
        "rules": request["rules"],
        "ref_fai": request["ref_fai"],
        **request["region_vcfs"],
    }
    if request.get("paraphase_vcfs"):
        files["paraphase_vcfs"] = request["paraphase_vcfs"]
    payload["provenance"] = {
        "parser_version": VERSION,
        "sample_id_source": "user_supplied_manifest",
        "parser_sha256": digest(__file__),
        "python_version": sys.version,
        "container": request.get("container"),
        "rules_version": rules["rules_version"],
        "rules_sha256": digest(request["rules"]),
        "paraphase_version": request["paraphase_version"],
        "genome_build": request["genome_build"],
        "gene1only": request["gene1only"],
        "targeted": request["targeted"],
        "input_sha256": {k: digest(v) for k, v in files.items()},
        "vcf_archive_members": archive_members,
    }
    write_json(prefix + ".prepared.json", payload)
    write_extract(payload, prefix)


def annotations(vcf, vep_json, sites):
    result = {}
    for _, row in vcf_rows(vcf):
        if row is not None:
            if row[2] not in sites or row[2] in result:
                raise ValueError("Unexpected or duplicated annotation variant ID")
            result[row[2]] = {
                "normalized_variant": ":".join([row[0], row[1], row[3], row[4]]),
                "clinvar": info_fields(row[7]),
            }
    seen = set()
    with open(vep_json) as handle:
        for line in handle:
            obj = json.loads(line)
            key = obj["input"].split("\t")[2]
            if key not in result or key in seen:
                raise ValueError("Unexpected or duplicated VEP variant ID")
            seen.add(key)
            result[key]["transcripts"] = obj.get("transcript_consequences", [])
    expected = {k for k, v in sites.items() if v["small_variant"]}
    if set(result) != expected or seen != expected:
        raise ValueError("Annotation incomplete: expected every small-variant ID")
    return result


def annotate(request):
    """Run local annotation tools; a pre-normalized GRCh38 ClinVar is required."""

    def run(args):
        subprocess.run(args, check=True)

    prefix = request["prefix"]
    Path("reference.fa").symlink_to(Path(request["ref_fa"]).resolve())
    Path("reference.fa.fai").symlink_to(Path(request["ref_fai"]).resolve())
    # Keep indexes beside the localized VCF without modifying input files.
    Path("clinvar.vcf.gz").symlink_to(Path(request["clinvar_vcf"]).resolve())
    Path("clinvar.vcf.gz.tbi").symlink_to(Path(request["clinvar_vcf_idx"]).resolve())
    cv_header = subprocess.check_output(
        ["bcftools", "view", "-h", "clinvar.vcf.gz"], universal_newlines=True
    )
    if "##INFO=<ID=CLNSIGCONF," not in cv_header:
        # Without the submission votes every conflict would read as having no
        # P/LP vote and drop out silently; refuse instead.
        raise ValueError("ClinVar VCF lacks INFO/CLNSIGCONF (needed for conflicts)")
    cv_contigs = set(re.findall(r"##contig=<ID=([^,>]+)", cv_header))
    input_contigs = {r[0] for _, r in vcf_rows(request["sites_vcf"]) if r}
    if not input_contigs <= cv_contigs:
        raise ValueError("ClinVar contigs do not cover the input contig names")
    run(
        [
            "bcftools",
            "norm",
            "-f",
            "reference.fa",
            "--check-ref",
            "e",
            "-Ov",
            "-o",
            "normalized.vcf",
            request["sites_vcf"],
        ]
    )
    run(["bcftools", "sort", "-Oz", "-o", "sorted.vcf.gz", "normalized.vcf"])
    run(["bcftools", "index", "-t", "sorted.vcf.gz"])
    # ID is deliberately retained: it joins normalized alleles to original calls.
    annotated = prefix + ".annotated.vcf.gz"
    run(
        [
            "bcftools",
            "annotate",
            "-a",
            "clinvar.vcf.gz",
            "-c",
            "INFO/CLNSIG,INFO/CLNSIGCONF,INFO/CLNREVSTAT,INFO/CLNDN,INFO/CLNDISDB,INFO/ALLELEID",
            "--pair-logic",
            "exact",
            "-Oz",
            "-o",
            annotated,
            "sorted.vcf.gz",
        ]
    )
    run(["bcftools", "index", "-t", annotated])
    vep_output = prefix + ".vep.jsonl"
    has_sites = any(row is not None for _, row in vcf_rows(annotated))
    if has_sites:
        Path("cache").mkdir()
        with tarfile.open(request["ref_vep_cache"], "r:gz") as archive:
            # Cache archives need regular files/directories only. Refuse links
            # and traversal rather than trusting paths from an external archive.
            root = Path("cache").resolve()
            for member in archive.getmembers():
                dest = (root / member.name).resolve()
                if (root not in dest.parents and dest != root) or not (
                    member.isfile() or member.isdir()
                ):
                    raise ValueError("Unsafe path or link in VEP cache archive")
            if hasattr(tarfile, "data_filter"):
                archive.extractall(root, filter="data")
            else:
                archive.extractall(root)
        # VEP reads <species>/<version>_GRCh38 under --dir_cache; a merged
        # (Ensembl + RefSeq) cache lives under homo_sapiens_merged and needs
        # --merged. Check the layout here so a mismatch fails clearly.
        merged = bool(request.get("vep_cache_merged", False))
        species = "homo_sapiens_merged" if merged else "homo_sapiens"
        layout = f"{species}/{request['vep_cache_version']}_GRCh38"
        if not (Path("cache") / layout).is_dir():
            raise ValueError(
                f"VEP cache archive lacks {layout}; check vep_cache_merged and "
                "vep_cache_version against the archive"
            )
        vep_args = [
                request["vep_executable"],
                "--input_file",
                annotated,
                "--format",
                "vcf",
                "--output_file",
                vep_output,
                "--json",
                "--cache",
                "--offline",
                "--dir_cache",
                "cache",
                "--cache_version",
                str(request["vep_cache_version"]),
                "--assembly",
                "GRCh38",
                "--fasta",
                "reference.fa",
                "--symbol",
                "--hgvs",
                "--no_stats",
                "--force_overwrite",
        ]
        if merged:
            vep_args.append("--merged")
        run(vep_args)
    else:
        Path(vep_output).write_text("")
    write_json(
        prefix + ".resources.json",
        {
            "clinvar_release": request["clinvar_release"],
            "clinvar_requires": (
                "biallelic, left-normalized GRCh38; matching contig names; tabix index"
            ),
            "vep_cache_version": request["vep_cache_version"],
            "vep_cache_merged": bool(request.get("vep_cache_merged", False)),
            "container": request.get("container"),
            "vep_executable": request["vep_executable"],
            "bcftools_version": subprocess.check_output(
                ["bcftools", "--version"], universal_newlines=True
            ),
            "resource_sha256": {
                k: digest(request[k])
                for k in ("ref_fa", "ref_fai", "clinvar_vcf", "ref_vep_cache")
            },
        },
    )


def gene_haplotypes(call, rule):
    names = list(call["final_haplotypes"].values())
    if rule["interpreter"] == "smn1":
        return set(call["region_specific_info"].get("smn1_haplotypes", {}).values())
    if rule["interpreter"] == "pms2":
        return {h for h in names if re.fullmatch(r"pms2_pms2hap\d+", h)}
    return set(names)


def boundary_state(call, hap, rule, use_truncation_flag=True):
    """How a copy's defined span covers the rule transcript.

    RCCX passes use_truncation_flag=False: there a copy that is not the last
    module on its allele is flagged 3p-truncated (it stops before TNXB) even
    when its span covers all of CYP21A2, so only the coordinates count.
    """
    detail = call.get("haplotype_details", {}).get(base_hap(hap), {})
    boundary = detail.get("boundary")
    if not boundary or len(boundary) != 2:
        return "unknown"
    if use_truncation_flag and detail.get("is_truncated"):
        return "truncated"
    start, end = rule["transcript_interval"][1:]
    if boundary[1] < start or boundary[0] > end:
        return "no_overlap"
    return "full_span" if boundary[0] <= start and boundary[1] >= end else "partial"


CLINVAR_VOTE = re.compile(r"([A-Za-z_,]+?)_?\((\d+)\)")


def clinvar_votes(conf):
    """P/LP, VUS and B/LB submission counts from ClinVar CLNSIGCONF.

    Risk-factor, drug-response and other non-germline terms are not votes.
    Same counting as the Phase T lanes (candidate_discovery/scripts/t_clinvar_annot.py).
    """
    p = v = b = 0
    for name, n in CLINVAR_VOTE.findall(unquote(conf or "")):
        k, n = name.lower(), int(n)
        if "pathogenic" in k and "benign" not in k:
            p += n
        elif k.startswith("uncertain_significance"):
            v += n
        elif "benign" in k:
            b += n
    return p, v, b


def clinvar_class(cv):
    """ClinVar class of one record, with the majority rule for conflicts.

    A "Conflicting classifications" record counts as P/LP only when its P/LP
    votes outnumber its VUS + B/LB votes (plp_conflicting, kept visible to the
    curator through clinvar_class/clinvar_votes). A tie, a P/LP minority or a
    conflict with no P/LP vote (VUS against benign) is not P/LP and gives no
    ClinVar evidence. Returns (class, votes string or None).
    """
    significance = unquote(cv.get("CLNSIG", "")).lower()
    if "conflict" in significance:
        p, v, b = clinvar_votes(cv.get("CLNSIGCONF", ""))
        votes = "PLP:%d|VUS:%d|BLB:%d" % (p, v, b)
        if p == 0:
            return "conflicting_no_plp", votes
        if p > v + b:
            return "plp_conflicting", votes
        if p == v + b:
            return "conflicting_tie", votes
        return "conflicting_plp_minority", votes
    terms = set(re.split(r"[|/,]", significance))
    if terms & {"pathogenic", "likely_pathogenic"}:
        if terms - {"pathogenic", "likely_pathogenic"}:
            # P/LP plus other terms (risk factor, low penetrance): review, as before.
            return "plp_other_terms", None
        return "plp", None
    return ("other" if significance else "none"), None


def evidence(annotation, rule, rules):
    tx = [
        t
        for t in annotation.get("transcripts", [])
        if t.get("gene_symbol") == rule["gene"]
        and t.get("transcript_id", "").split(".")[0] in rule["transcripts"]
    ]
    consequences = sorted({c for t in tx for c in t.get("consequence_terms", [])})
    cv = annotation.get("clinvar", {})
    cv_class, cv_votes = clinvar_class(cv)
    # plp_conflicting is judged like any P/LP record; its review status
    # (criteria_provided,_conflicting_classifications) keeps it at review level.
    plp = cv_class in ("plp", "plp_conflicting")
    conflict = cv_class.startswith("conflicting") or cv_class in (
        "plp_conflicting",
        "plp_other_terms",
    )
    condition = unquote(cv.get("CLNDN", "")).replace("_", " ").lower()
    condition_match = any(term in condition for term in rule["condition_terms"])
    reviewed = cv.get("CLNREVSTAT") in rules["clinvar_review_statuses"]
    in_interval = transcript_overlap(annotation, rule)
    kind = "none"
    if tx and plp:
        kind = "clinvar_plp" if condition_match and reviewed else "clinvar_plp_review"
    elif tx and set(consequences) & set(rules["plof_consequences"]):
        kind = "predicted_lof_review"
    elif tx and cv_class == "plp_other_terms":
        kind = "clinvar_conflict_review"
    # VEP gives the rule transcript to anything within 5 kb up- or downstream,
    # which pulls in neighbouring genes' ClinVar records (TNXB next to CYP21A2,
    # AIMP2 next to PMS2). Outside the transcript interval, count a ClinVar
    # record only when its condition names the rule's disease (this keeps
    # promoter variants such as CYP21A2 c.-113G>A).
    if in_interval is False and not condition_match:
        kind = "none"
    return {
        "evidence": kind,
        "consequences": consequences,
        "transcripts": tx,
        "clinvar": cv,
        "condition_match": condition_match,
        "clinvar_conflict": conflict,
        "clinvar_class": cv_class,
        "clinvar_votes": cv_votes,
        "in_transcript_interval": in_interval,
    }


def transcript_overlap(annotation, rule):
    """True/False if the variant's REF span overlaps the rule transcript; None if unknown."""
    interval = rule.get("transcript_interval")
    variant = annotation.get("normalized_variant")
    if not interval or not variant:
        return None
    chrom, pos, ref, _ = variant.split(":", 3)
    start = int(pos)
    end = start + len(ref) - 1
    return chrom == interval[0] and end >= interval[1] and start <= interval[2]


def allele_groups(call):
    groups = call["region_specific_info"].get("alleles_final") or call["vcf_alleles"]
    if not groups or len(groups) != 2 or not all(groups):
        return []
    names = set(call["final_haplotypes"].values())
    if any(base_hap(h) not in names for group in groups for h in group):
        raise ValueError("Allele assignment refers to an unknown haplotype")
    bases = [base_hap(h) for group in groups for h in group]
    for hap in set(bases):
        maximum = 2 if hap in call["two_copy_haplotypes"] else 1
        if bases.count(hap) > maximum:
            raise ValueError("Allele assignments exceed copy multiplicity")
    vcf_groups = call["vcf_alleles"]
    if vcf_groups:

        def canonical(gs):
            return sorted(sorted(base_hap(h) for h in g) for g in gs)

        if canonical(groups) != canonical(vcf_groups):
            raise ValueError("JSON and VCF allele assignments disagree")
    return groups


def qualifying_rows(call, rule, rules, annotated, gene_bases):
    """Calls with rule evidence; assigned_gene marks calls on the gene copies."""
    rows = []
    for item in call["calls"]:
        ann = annotated.get(item["id"], {})
        ev = evidence(ann, rule, rules)
        if ev["evidence"] == "none":
            continue
        quality = (
            item["filter"] == "PASS"
            and item["dp"] is not None
            and item["dp"] >= rules["min_depth"]
            and item["alt_depth"] is not None
            and item["alt_depth"] / item["dp"] >= rules["min_alt_fraction"]
        )
        rows.append(
            {
                **item,
                **ev,
                "assigned_gene": base_hap(item["haplotype"]) in gene_bases,
                "quality_pass": quality,
                "normalized_variant": ann.get("normalized_variant"),
            }
        )
    return rows


def variant_warnings(call, assigned, annotated):
    """Review warnings for qualifying variants on gene copies."""
    warnings = []

    # Flag changes overlapping or within 10 bp of a qualifying variant on the
    # same copy instead of declaring independent effects. Compare REF spans,
    # not POS alone, so a long deletion starting upstream still counts. Pairs
    # elsewhere on the copy are ignored: real copies carry dozens of variants.
    def ref_span(variant_id):
        _, pos, ref, _ = annotated[variant_id]["normalized_variant"].split(":", 3)
        return int(pos), int(pos) + len(ref) - 1

    for r in assigned:
        if r["id"] not in annotated:
            continue
        start, end = ref_span(r["id"])
        for other in call["calls"]:
            if (
                other["haplotype"] == r["haplotype"]
                and other["id"] != r["id"]
                and other["id"] in annotated
            ):
                o_start, o_end = ref_span(other["id"])
                if max(o_start - end, start - o_end, 0) <= 10:
                    warnings.append("nearby_variants_require_combined_effect_review")
    if any(not r["quality_pass"] for r in assigned):
        warnings.append("low_quality_variant")
    if any(r["evidence"] != "clinvar_plp" for r in assigned):
        warnings.append("variant_evidence_requires_review")
    return warnings


def blank_at_qualifying_site(call, hap, rule, rules, annotated):
    """True if VCF column hap is blank (".") where some copy has a qualifying allele."""
    return any(
        blank["haplotype"] == hap
        and any(
            evidence(annotated.get(i, {}), rule, rules)["evidence"] != "none"
            for i in blank["ids"]
        )
        for blank in call["no_call_sites"]
    )


def sequence_result(call, rule, rules, annotated):
    selected = gene_haplotypes(call, rule)
    copies = sorted(h for h in call["vcf_haplotypes"] if base_hap(h) in selected)
    expected = selected | {
        h + "_cp2" for h in call["two_copy_haplotypes"] if h in selected
    }
    cn_key = "smn1_cn" if rule["interpreter"] == "smn1" else "gene_cn"
    cn = call["region_specific_info"].get(cn_key)
    warnings = []
    if set(copies) != expected or (cn is not None and cn != len(expected)):
        warnings.append("copy_number_or_vcf_mismatch")
    if cn is None:
        warnings.append("copy_number_unresolved")
    rows = qualifying_rows(call, rule, rules, annotated, selected)
    assigned = [r for r in rows if r["assigned_gene"]]
    affected = {r["haplotype"] for r in assigned}
    warnings.extend(variant_warnings(call, assigned, annotated))
    status, reason = "not_prioritized", "no_qualifying_configuration"
    if rule["interpreter"] == "smn1" and cn == 0 and not expected:
        status, reason = "candidate", "zero_smn1_copies"
    elif rule["interpreter"] == "pms2" and cn == 0 and not expected:
        status, reason = (
            "unresolved_candidate",
            "zero_pms2_copies_requires_deletion_review",
        )
    elif rule["inheritance"] == "autosomal_dominant" and assigned:
        status, reason = "candidate", "dominant_qualifying_variant"
    elif rule["inheritance"] == "autosomal_dominant" and cn == 1:
        status, reason = (
            "unresolved_candidate",
            "reduced_pms2_copies_requires_deletion_review",
        )
    elif assigned:
        groups = allele_groups(call)
        affected_bases = {base_hap(h) for h in affected}
        # A chromosome is affected only if ALL assigned gene copies on it qualify.
        # Repeated base names may represent identical copies on both chromosomes.
        group_genes = [{base_hap(h) for h in g} & selected for g in groups]
        fully_affected = (
            len(group_genes) == 2
            and all(group_genes)
            and all(g <= affected_bases for g in group_genes)
            and expected <= affected
        )
        if fully_affected:
            status, reason = "candidate", "qualifying_copies_on_both_chromosomes"
        elif rule["interpreter"] == "smn1" and cn == 1 and expected <= affected:
            status, reason = "candidate", "one_smn1_copy_with_qualifying_variant"
        elif rule["interpreter"] == "pms2" and cn == 1 and expected <= affected:
            status, reason = "unresolved_candidate", "possible_copy_loss_plus_variant"
        elif len(affected) >= 2:
            same_chromosome = (
                len(groups) == 2
                and any(affected_bases <= g for g in group_genes)
                and not any(
                    affected_bases & g for g in group_genes if not affected_bases <= g
                )
            )
            status = "not_prioritized" if same_chromosome else "unresolved_candidate"
            reason = (
                "qualifying_copies_in_cis" if same_chromosome else "phase_unresolved"
            )
        else:
            # Carrier policy: a lone recessive allele is never flagged for its own
            # evidence (ClinVar, novel pLoF, quality, nearby changes); these genes
            # are not assessable elsewhere, so only a possibly hidden second hit
            # counts: an unclear copy structure, a copy not spanning the gene, or
            # a copy left blank (".") at a site where a qualifying allele exists.
            status, reason = "not_prioritized", "single_recessive_allele"
            other = set(copies) - affected
            structure_warnings = {"copy_number_or_vcf_mismatch", "copy_number_unresolved"}
            if (
                structure_warnings & set(warnings)
                or not other
                or any(
                    boundary_state(call, h, rule) != "full_span"
                    or blank_at_qualifying_site(call, h, rule, rules, annotated)
                    for h in other
                )
            ):
                status, reason = (
                    "unresolved_candidate",
                    "other_allele_incompletely_assessed",
                )
    if any("unknownhap" in r["haplotype"] for r in rows):
        warnings.append("gene_assignment_unresolved")
        if status == "not_prioritized":
            status, reason = "unresolved_candidate", "gene_assignment_unresolved"
    if status == "candidate" and warnings:
        status = "unresolved_candidate"
    return status, reason, sorted(set(warnings)), rows, cn, copies


def pair_alleles(call, rule, rules, annotated, alleles, use_truncation_flag=True):
    """Pair structural/label hits with small variants on the gene copies.

    Shared by rules whose gene copies Paraphase assigns to two alleles. Each
    allele is a dict with "gene_copies" (base haplotype names) and
    "structural_hit" (the allele's structural call or label says the gene is
    lost or damaged). An allele is hit when its structural call says so, or
    when every gene copy on it carries a qualifying small variant (so a second,
    intact copy keeps the allele intact). Both alleles hit: flagged. One hit:
    flagged only if the other allele's gene copies cannot be checked (span does
    not cover the transcript, or blank at a site where some copy has a
    qualifying allele); a lone recessive allele is otherwise not flagged.
    Returns (status, reason, warnings, rows); alleles gain "variant_hit"/"hit".
    """
    gene_bases = {h for a in alleles for h in a["gene_copies"]}
    rows = qualifying_rows(call, rule, rules, annotated, gene_bases)
    assigned = [r for r in rows if r["assigned_gene"]]
    hit_bases = {base_hap(r["haplotype"]) for r in assigned}
    warnings = variant_warnings(call, assigned, annotated)
    for allele in alleles:
        allele["variant_hit"] = bool(allele["gene_copies"]) and set(
            allele["gene_copies"]
        ) <= hit_bases
        allele["hit"] = bool(allele["structural_hit"] or allele["variant_hit"])
    columns = set(call["vcf_haplotypes"])

    def copy_columns(hap):
        return [c for c in (hap, hap + "_cp2") if c in columns]

    if all(a["hit"] for a in alleles):
        if all(a["variant_hit"] for a in alleles):
            status, reason = "candidate", "qualifying_copies_on_both_chromosomes"
        elif any(a["variant_hit"] for a in alleles):
            # A structural/label call alone is review-level evidence.
            status, reason = (
                "unresolved_candidate",
                "structural_allele_and_variant_in_trans",
            )
        else:
            status, reason = (
                "unresolved_candidate",
                "two_structural_alleles_require_review",
            )
    elif any(a["hit"] for a in alleles):
        status, reason = "not_prioritized", "single_recessive_allele"
        other = [h for a in alleles if not a["hit"] for h in a["gene_copies"]]
        if not other or any(
            boundary_state(call, h, rule, use_truncation_flag) != "full_span"
            or not copy_columns(h)
            or any(
                blank_at_qualifying_site(call, c, rule, rules, annotated)
                for c in copy_columns(h)
            )
            for h in other
        ):
            status, reason = "unresolved_candidate", "other_allele_incompletely_assessed"
    else:
        status, reason = "not_prioritized", "no_qualifying_configuration"
    if status == "candidate" and warnings:
        status = "unresolved_candidate"
    return status, reason, sorted(set(warnings)), rows


# Paraphase 4.0.0 labels RCCX alleles from ten CYP21A2/CYP21A1P differentiating
# sites (hap_variants). annotate_var() reads the copy with the fewest of them
# as CYP21A2 and treats a copy with 6 or more as CYP21A1P.
RCCX_PSEUDOGENE_MARKERS = 6
RCCX_INTACT_LABELS = {
    "WT",
    "pseudogene_deletion",
    "pseudogene_duplication",
    "gene_duplication",
}


def rccx_label_damaged(label):
    """Whether an upstream allele label says the allele lacks a WT-like CYP21A2.

    Labels summarize known differentiating sites only. A WT-containing
    duplication (duplication_WT_plus_X) keeps a working copy and is not damaged.
    """
    return bool(
        label
        and label not in RCCX_INTACT_LABELS
        and not label.startswith("duplication_WT_plus_")
    )


def rccx_terminal_groups(call):
    """One-copy allele groups from the terminal copies when phasing failed.

    Each chromosome has exactly one terminal RCCX module (not truncated at 3p,
    reaching the region end, next to TNXB), so two distinct terminal copies
    sit on different chromosomes whatever the phasing. Used only when that
    accounts for every gene-like copy: exactly two terminal copies, no
    two-copy haplotypes, total_cn equal to the haplotype count, and every
    other copy a pseudogene (6 or more markers). Returns None otherwise.
    """
    info = call["region_specific_info"]
    markers = info.get("hap_variants") or {}
    details = call.get("haplotype_details", {})
    names = sorted(set(call["final_haplotypes"].values()))
    try:
        region_end = int(str(call.get("phase_region", "")).rsplit("-", 1)[1])
    except (IndexError, ValueError):
        return None
    terminal = [
        h
        for h in names
        if "3p" not in (details.get(h, {}).get("is_truncated") or [])
        and (details.get(h, {}).get("boundary") or [None, None])[-1] == region_end
    ]
    if (
        len(terminal) != 2
        or call["two_copy_haplotypes"]
        or call.get("total_cn") != len(names)
        or any(
            len(markers.get(h) or []) < RCCX_PSEUDOGENE_MARKERS
            for h in names
            if h not in terminal
        )
    ):
        return None
    return [[terminal[0]], [terminal[1]]]


def rccx_alleles(call):
    """CYP21A2 copies per allele, chosen the way Paraphase 4.0.0 labels alleles.

    Mirrors upstream annotate_var (src/genes/rccx.rs): in a two-copy allele the
    copy with fewer markers is CYP21A2; in a three-copy allele the first copy by
    marker count, plus the second unless the other two read as pseudogenes
    (third >= 6 markers and second/third within one). The allele's last module
    (the copy not truncated at 3p, which reaches TNXB) must be among the gene
    copies. Returns (alleles, None) or (None, problem) when the copies cannot
    be assigned: failed phasing (except upstream's own fallback of two ending
    copies among four haplotypes, and rccx_terminal_groups), missing labels,
    ties, four or more copies.
    """
    info = call["region_specific_info"]
    labels = info.get("annotated_alleles") or []
    markers = info.get("hap_variants") or {}
    details = call.get("haplotype_details", {})
    names = set(call["final_haplotypes"].values())
    labelled = len(labels) == 2 and None not in labels
    if info.get("phasing_success"):
        groups = info.get("alleles_final") or []
        if len(groups) != 2 or not all(groups) or not labelled:
            return None, "rccx_allele_structure_unresolved"
    else:
        ending = info.get("ending_hap") or []
        if (
            labelled
            and len(ending) == 2
            and len(names) == 4
            and not call["two_copy_haplotypes"]
        ):
            # Upstream labels each ending copy on its own; the earlier copies'
            # alleles are unknown, but each allele has one ending copy.
            groups = [[ending[0]], [ending[1]]]
        else:
            groups = rccx_terminal_groups(call)
            if groups is None:
                return None, "rccx_phasing_failed"
            # Label each terminal copy from its own markers, as upstream does
            # in its fallback.
            labels = [
                ",".join(markers.get(g[0]) or []) or "WT" for g in groups
            ]
    if any(h not in names for group in groups for h in group):
        raise ValueError("RCCX allele refers to an unknown haplotype")
    alleles = []
    for group, label in zip(groups, labels):
        haps = list(dict.fromkeys(group))
        counts = sorted(((len(markers.get(h) or []), h) for h in haps), key=lambda x: x[0])
        if len(counts) == 1:
            gene = [counts[0][1]]
        elif len(counts) == 2:
            if counts[0][0] == counts[1][0]:
                return None, "rccx_gene_copy_unresolved"
            gene = [counts[0][1]]
        elif len(counts) == 3:
            (c1, h1), (c2, h2), (c3, _) = counts
            if c3 >= RCCX_PSEUDOGENE_MARKERS and abs(c2 - c3) <= 1:
                if c1 == c2:
                    return None, "rccx_gene_copy_unresolved"
                gene = [h1]
            else:
                if c2 == c3:
                    return None, "rccx_gene_copy_unresolved"
                gene = [h1, h2]
        else:
            return None, "rccx_gene_copy_unresolved"
        terminal = {
            h
            for h in haps
            if "3p" not in (details.get(h, {}).get("is_truncated") or [])
        }
        if not terminal & set(gene):
            return None, "rccx_gene_copy_unresolved"
        alleles.append(
            {
                "haplotypes": group,
                "gene_copies": sorted(gene),
                "label": label,
                "structural_hit": rccx_label_damaged(label),
            }
        )
    return alleles, None


def rccx_result(call, rule, rules, annotated):
    """CYP21A2: pair label hits with small variants on the CYP21A2 copies.

    Returns (status, reason, warnings, rows, gene_copy_number, copies, summary).
    """
    info = call["region_specific_info"]
    alleles, problem = rccx_alleles(call)
    summary = {
        "annotated_alleles": info.get("annotated_alleles"),
        "phasing_success": info.get("phasing_success"),
        "allele_structure": problem or "resolved",
    }
    if alleles is None:
        # Copies cannot be paired with alleles. Any damaged label or any
        # qualifying variant on a CYP21A2-like copy (fewer than 6 markers)
        # stays visible for review; pseudogene copies carry pathogenic
        # alleles at every marker site, so they are left out.
        markers = info.get("hap_variants") or {}
        gene_like = {
            h
            for h in call["final_haplotypes"].values()
            if len(markers.get(h) or []) < RCCX_PSEUDOGENE_MARKERS
        }
        rows = qualifying_rows(call, rule, rules, annotated, gene_like)
        assigned = [r for r in rows if r["assigned_gene"]]
        hit = assigned or any(
            rccx_label_damaged(label) for label in info.get("annotated_alleles") or []
        )
        status, reason = (
            ("unresolved_candidate", problem)
            if hit
            else ("not_prioritized", "no_qualifying_configuration")
        )
        warnings = sorted(set([problem] + variant_warnings(call, assigned, annotated)))
        copies = sorted(h for h in call["vcf_haplotypes"] if base_hap(h) in gene_like)
        summary["gene_like_copies"] = sorted(gene_like)
        return status, reason, warnings, rows, None, copies, summary
    status, reason, warnings, rows = pair_alleles(
        call, rule, rules, annotated, alleles, use_truncation_flag=False
    )
    if not info.get("phasing_success"):
        # Alleles inferred from terminal copies: review-level at most.
        summary["allele_structure"] = "resolved_from_terminal_copies"
        warnings = sorted(set(warnings + ["rccx_phasing_failed"]))
        if status == "candidate":
            status = "unresolved_candidate"
    gene_bases = {h for a in alleles for h in a["gene_copies"]}
    copies = sorted(h for h in call["vcf_haplotypes"] if base_hap(h) in gene_bases)
    summary["alleles"] = alleles
    return (
        status,
        reason,
        warnings,
        rows,
        sum(len(a["gene_copies"]) for a in alleles),
        copies,
        summary,
    )


def fallback_result(call, rule, rules, annotated):
    """Rule result when Paraphase fell back to one homozygous haplotype.

    The two columns hold one sequence seen on every read, so gene and
    pseudogene copies cannot be told apart and the rule is not assessed.
    A qualifying variant on those columns goes to review, and copy-number-only
    results (zero SMN1/PMS2 copies, one PMS2 copy) still stand.
    """
    columns = set(call["vcf_haplotypes"])
    rows = qualifying_rows(call, rule, rules, annotated, columns)
    cn = None
    if rule["interpreter"] in {"smn1", "pms2"}:
        status, reason, _, _, cn, _ = sequence_result(call, rule, rules, annotated)
        if reason in {
            "zero_smn1_copies",
            "zero_pms2_copies_requires_deletion_review",
            "reduced_pms2_copies_requires_deletion_review",
        }:
            return status, reason, ["no_haplotypes_homozygous_fallback"], rows, cn
    if rows:
        warnings = ["no_haplotypes_homozygous_fallback"]
        warnings += variant_warnings(call, rows, annotated)
        return (
            "unresolved_candidate",
            "homozygous_fallback_qualifying_variant",
            sorted(set(warnings)),
            rows,
            cn,
        )
    return "not_assessed", "no_haplotypes_homozygous_fallback", [], [], cn


def structural_result(call, rule, x_copy_number):
    info = call["region_specific_info"]
    status, reason = "not_prioritized", "no_supported_structural_configuration"
    if rule["interpreter"] != "f8":
        raise ValueError("structural_result interprets F8 only")
    events = info.get("sv_called") or {}
    qualifying = {h: e for h, e in events.items() if e in {"inversion", "deletion"}}
    if qualifying:
        if x_copy_number == 1:
            status, reason = "candidate", "f8_event_in_one_x_sample"
        elif x_copy_number == 2 and len(qualifying) == 1:
            status, reason = "not_prioritized", "single_x_linked_event"
        else:
            status, reason = (
                "unresolved_candidate",
                "f8_chromosome_dosage_or_phase_unresolved",
            )
    return status, reason, events


def table(path, columns, rows):
    with open(path, "w") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=columns,
            delimiter="\t",
            extrasaction="ignore",
            lineterminator="\n",
        )
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {
                    k: (
                        json.dumps(v, sort_keys=True)
                        if isinstance(v, (dict, list))
                        else "" if v is None else v
                    )
                    for k, v in row.items()
                }
            )


def report(request):
    rules = load_rules(request["rules"])
    if request.get("x_copy_number") not in (None, 1, 2):
        raise ValueError("x_copy_number must be 1, 2, or omitted")
    payload = read_json(request["prepared"])
    if any("no_call_sites" not in c for c in payload["regions"].values()):
        raise ValueError("Prepared file lacks no_call_sites; re-run prepare")
    if digest(request["rules"]) != payload["provenance"]["rules_sha256"]:
        raise ValueError("Rules changed between prepare and report")
    annotated = annotations(
        request["annotated_vcf"], request["vep_json"], payload["sites"]
    )
    summaries, variant_rows, hap_rows, qc = [], [], [], []
    regions = payload["regions"]
    for name, call in regions.items():
        if name not in {r["region"] for r in rules["associations"]}:
            qc.append({"region": name, "code": "no_gene_disease_rule"})
        if call.get("vcf_column_shape"):
            qc.append({"region": name, "code": "vcf_" + call["vcf_column_shape"]})
        if name != "f8" and any(
            not payload["sites"][item["id"]]["small_variant"] for item in call["calls"]
        ):
            qc.append({"region": name, "code": "symbolic_vcf_alleles_not_interpreted"})
        for hap in call["final_haplotypes"].values():
            hap_rows.append(
                {
                    "sample_id": payload["sample_id"],
                    "region": name,
                    "haplotype": hap,
                    "copy_count": 2 if hap in call["two_copy_haplotypes"] else 1,
                    "details": call.get("haplotype_details", {}).get(hap),
                    "region_specific_info": call["region_specific_info"],
                }
            )
    for rule in rules["associations"]:
        row = {
            k: rule[k]
            for k in ("gene", "disease", "inheritance", "mechanism", "region")
        }
        row.update(
            {
                "sample_id": payload["sample_id"],
                "association_id": rule["id"],
                "status": "not_assessed",
                "warnings": [],
                "evidence": [],
                "gene_copy_number": None,
                "affected_copies": [],
                "assessment": "not_a_negative_disease_test",
            }
        )
        call = regions.get(rule["region"])
        if call is None:
            row["reason"] = "region_missing"
        elif call["failed_for_coverage"]:
            row["reason"] = "failed_for_coverage"
        elif rule["interpreter"] == "f8":
            row["status"], row["reason"], events = structural_result(
                call, rule, request.get("x_copy_number")
            )
            row["evidence"] = events
            row["assessment"] = "selected_structural_or_marker_events_only"
        elif call.get("vcf_column_shape") == "homozygous_fallback":
            status, reason, warnings, variants, cn = fallback_result(
                call, rule, rules, annotated
            )
            row.update(
                {
                    "status": status,
                    "reason": reason,
                    "warnings": warnings,
                    "gene_copy_number": cn,
                    "affected_copies": sorted({r["haplotype"] for r in variants}),
                    "evidence": variants,
                }
            )
            for variant in variants:
                variant_rows.append({**row, **variant})
        elif rule["interpreter"] == "rccx" and not call["vcf_present"]:
            row["reason"] = "vcf_missing"
        elif rule["interpreter"] == "rccx":
            status, reason, warnings, variants, cn, copies, summary = rccx_result(
                call, rule, rules, annotated
            )
            summary["variants"] = [v for v in variants if v["assigned_gene"]]
            row.update(
                {
                    "status": status,
                    "reason": reason,
                    "warnings": warnings,
                    "gene_copy_number": cn,
                    "affected_copies": sorted(
                        {r["haplotype"] for r in variants if r["assigned_gene"]}
                    ),
                    "evidence": summary,
                    "assessment": {
                        h: boundary_state(call, h, rule, use_truncation_flag=False)
                        for h in copies
                    },
                }
            )
            for variant in variants:
                variant_rows.append({**row, **variant})
        elif not call["vcf_present"]:
            row["reason"] = "vcf_missing"
        else:
            status, reason, warnings, variants, cn, copies = sequence_result(
                call, rule, rules, annotated
            )
            row.update(
                {
                    "status": status,
                    "reason": reason,
                    "warnings": warnings,
                    "gene_copy_number": cn,
                    "affected_copies": sorted(
                        {r["haplotype"] for r in variants if r["assigned_gene"]}
                    ),
                    "evidence": variants,
                    "assessment": {h: boundary_state(call, h, rule) for h in copies},
                }
            )
            for variant in variants:
                variant_rows.append({**row, **variant})
        if row["status"] == "not_assessed":
            qc.append({"region": rule["region"], "code": row["reason"]})
        for warning in row["warnings"]:
            qc.append({"region": rule["region"], "code": warning})
        summaries.append(row)
    prefix = request["prefix"]
    columns = [
        "sample_id",
        "association_id",
        "gene",
        "disease",
        "inheritance",
        "mechanism",
        "region",
        "status",
        "reason",
        "gene_copy_number",
        "affected_copies",
        "assessment",
        "warnings",
        "evidence",
    ]
    prioritized = [
        r for r in summaries if r["status"] in {"candidate", "unresolved_candidate"}
    ]
    table(prefix + ".findings.tsv", columns, prioritized)
    table(prefix + ".gene_summary.tsv", columns, summaries)
    table(
        prefix + ".variants.tsv",
        columns[:7]
        + [
            "id",
            "normalized_variant",
            "haplotype",
            "assigned_gene",
            "evidence",
            "quality_pass",
            "dp",
            "alt_depth",
            "filter",
            "consequences",
            "clinvar",
            "condition_match",
            "clinvar_conflict",
            "clinvar_class",
            "clinvar_votes",
            "transcripts",
        ],
        variant_rows,
    )
    table(
        prefix + ".haplotypes.tsv",
        [
            "sample_id",
            "region",
            "haplotype",
            "copy_count",
            "details",
            "region_specific_info",
        ],
        hap_rows,
    )
    table(prefix + ".qc.tsv", ["region", "code"], qc)
    provenance = {
        **payload["provenance"],
        "annotation_resources": read_json(request["resources"]),
        "x_copy_number": request.get("x_copy_number"),
        "annotated_vcf_sha256": digest(request["annotated_vcf"]),
        "vep_json_sha256": digest(request["vep_json"]),
    }
    write_json(prefix + ".provenance.json", provenance)
    write_json(
        prefix + ".report.json",
        {"associations": summaries, "qc": qc, "provenance": provenance},
    )


# ---------------------------------------------------------------------------
# Cohort integration: per-sample extract (written by Prepare), cohort allele
# resource (cohort-build) and family inheritance tags (cohort-family).
#
# Unit of a record: one gene copy (one Paraphase VCF column). Paraphase calls
# every copy of a gene family on one reference gene's coordinates, so allele
# counts are kept per copy class (Paraphase's own label from the haplotype
# name, else complete vs truncated copies), never pooled across gene and
# paralog. AN at a site = copies of the class whose span covers it, minus
# copies blank there. A sample has no VCF record where all its copies are
# reference, so reference calls come from spans; each copy's median depth
# qualifies them.
#
# Parent status for a child's allele (cohort-family): carrier (same class) /
# carrier_other_class / other_allele_at_site (the parent has a different allele
# at the same trimmed position, e.g. another length of the same repeat: not a
# reference call) / class_not_spanning / nocall / ref_low_depth / ref /
# region_failed / not_sequenced. Only ref counts as absent; de_novo needs both
# parents ref. Evidence columns for curation, no cut applied: min_alt_fraction
# (the child's alt reads / reads on its carrying copies) and trio_kids_* (trio
# children in the cohort carrying the allele on the class, and how many of them
# are tagged de_novo or inherited; recurrent de novo calls of one allele point at
# calling noise, mostly repeat-length indels).
# ---------------------------------------------------------------------------

COPY_COLUMNS = [
    "sample_id",
    "region",
    "haplotype",
    "label",
    "copy_class",
    "class_source",
    "boundary_start",
    "boundary_end",
    "span_source",
    "truncated",
    "in_vcf",
    "median_dp",
    "n_dp_records",
    "region_failed",
    "total_cn",
    "vcf_column_shape",
]
CALL_COLUMNS = [
    "sample_id",
    "region",
    "haplotype",
    "chrom",
    "pos",
    "ref",
    "alt",
    "call",
    "dp",
    "alt_depth",
    "filter",
]
HAP_SUFFIX = re.compile(r"hap\d+$")
HPBOUND = re.compile(r"(truncated)?(\d+)(truncated)?-(truncated)?(\d+)(truncated)?")


def parse_hpbound(value):
    """One HPBOUND entry -> (start, end, flags); 'truncated' may sit on either
    side of either coordinate (docs/vcf.md): '142873164truncated-142879950'
    -> (142873164, 142879950, ['left'])."""
    match = HPBOUND.fullmatch(value or "")
    if not match:
        return None
    flags = (["left"] if match.group(1) or match.group(3) else []) + (
        ["right"] if match.group(4) or match.group(6) else []
    )
    return int(match.group(2)), int(match.group(5)), flags


def copy_label(region, hap):
    """Paraphase's gene label inside a haplotype name ('' when it has none).

    smn1_smn2hap1 -> smn2, pms2_pms2clhap2_cp2 -> pms2cl, NSF_hap3 -> ''.
    The homozygous fallback column ({region}_homozygous_hap1) is unlabelled.
    """
    core = base_hap(hap)
    if core.startswith(region + "_"):
        core = core[len(region) + 1 :]
    core = HAP_SUFFIX.sub("", core).strip("_")
    return "" if core in ("", "homozygous") else core


def copy_class(label, truncated):
    if label:
        return label
    return "unlabelled_truncated" if truncated else "unlabelled"


def rccx_copy_classes(call):
    """RCCX has no gene labels in haplotype names: CYP21A2 copies come from
    rccx_alleles(), the assignment the CAH rule uses. Returns
    ({base haplotype: class}, source); class 'rccx_unassigned' when the
    structure is unresolved, so gene and pseudogene are never pooled."""
    try:
        alleles, problem = rccx_alleles(call)
    except (KeyError, TypeError, ValueError) as err:
        alleles, problem = None, "rccx_input_error:" + type(err).__name__
    names = set(call.get("final_haplotypes", {}).values())
    if not alleles:
        return {h: "rccx_unassigned" for h in names}, problem
    gene = {h for allele in alleles for h in allele["gene_copies"]}
    return {h: "cyp21a2" if h in gene else "cyp21a1p_like" for h in names}, "rccx_alleles"


def trim_allele(pos, ref, alt):
    """Minimal representation without left-shifting (no reference needed)."""
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    return pos, ref, alt


def gzip_text(path):
    """Deterministic gzip writer (fixed mtime, no file name) for reruns."""
    raw = open(path, "wb")
    return raw, io.TextIOWrapper(
        gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0), newline=""
    )


def write_rows(path, columns, rows):
    raw, handle = gzip_text(path)
    with raw, handle:
        writer = csv.DictWriter(
            handle, fieldnames=columns, delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


class RowWriter:
    """Deterministic gzip TSV written row by row (keeps memory flat)."""

    def __init__(self, path, columns):
        self.raw, self.handle = gzip_text(path)
        self.writer = csv.DictWriter(
            self.handle, fieldnames=columns, delimiter="\t", lineterminator="\n"
        )
        self.writer.writeheader()

    def write(self, row):
        self.writer.writerow(row)

    def close(self):
        self.handle.close()
        self.raw.close()


def read_rows(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            yield row


def write_extract(payload, prefix):
    """Per-sample copies + calls tables: the input of the cohort steps."""
    sample = payload["sample_id"]
    copies, calls = [], []
    for region, call in sorted(payload["regions"].items()):
        details = call.get("haplotype_details") or {}
        if call.get("vcf_present"):
            columns = list(call["vcf_haplotypes"])
        else:
            names = sorted(call["final_haplotypes"].values())
            columns = names + [h + "_cp2" for h in sorted(call["two_copy_haplotypes"])]
        depth = call.get("copy_depth") or {}
        hpbound = call.get("vcf_hpbound") or {}
        assigned, assigned_source = (
            rccx_copy_classes(call) if region == "rccx" else ({}, "")
        )
        for hap in columns:
            detail = details.get(base_hap(hap)) or {}
            # Paralog copies in two-gene regions (SMN2, PMS2CL, STRCP1, NCF1
            # pseudogenes) are called on the paralog's coordinates; the VCF's
            # HPBOUND gives each column's span in the coordinates its calls
            # use, the JSON boundary only the main gene's.
            parsed = parse_hpbound(hpbound.get(hap))
            flags = list(detail.get("is_truncated") or [])
            if parsed:
                boundary = [parsed[0], parsed[1]]
                source = "vcf_hpbound"
                flags += ["vcf_" + f for f in parsed[2]]
            else:
                boundary = detail.get("boundary") or [None, None]
                source = "json_boundary" if detail.get("boundary") else "none"
            truncated = ",".join(flags)
            label = copy_label(region, hap)
            if base_hap(hap) in assigned:
                cls, cls_source = assigned[base_hap(hap)], assigned_source
            elif region == "rccx":
                # a column outside final_haplotypes (homozygous fallback)
                cls, cls_source = "rccx_unassigned", "rccx_column_not_in_haplotypes"
            else:
                cls = copy_class(label, truncated)
                cls_source = "paraphase_label" if label else "truncation_flag"
            copies.append(
                {
                    "sample_id": sample,
                    "region": region,
                    "haplotype": hap,
                    "label": label,
                    "copy_class": cls,
                    "class_source": cls_source,
                    "boundary_start": "" if boundary[0] is None else boundary[0],
                    "boundary_end": "" if boundary[-1] is None else boundary[-1],
                    "span_source": source,
                    "truncated": truncated,
                    "in_vcf": int(bool(call.get("vcf_present"))),
                    "median_dp": (depth.get(hap) or {}).get("median_dp", ""),
                    "n_dp_records": (depth.get(hap) or {}).get("n_records", 0),
                    "region_failed": int(bool(call["failed_for_coverage"])),
                    "total_cn": "" if call["total_cn"] is None else call["total_cn"],
                    "vcf_column_shape": call.get("vcf_column_shape", ""),
                }
            )
        sites = payload["sites"]
        for item in call["calls"]:
            site = sites[item["id"]]
            calls.append(
                {
                    "sample_id": sample,
                    "region": region,
                    "haplotype": item["haplotype"],
                    "chrom": site["chrom"],
                    "pos": site["pos"],
                    "ref": site["ref"],
                    "alt": site["alt"],
                    "call": "alt",
                    "dp": "" if item["dp"] is None else item["dp"],
                    "alt_depth": "" if item["alt_depth"] is None else item["alt_depth"],
                    "filter": item["filter"],
                }
            )
        for blank in call["no_call_sites"]:
            for key in blank["ids"]:
                site = sites[key]
                calls.append(
                    {
                        "sample_id": sample,
                        "region": region,
                        "haplotype": blank["haplotype"],
                        "chrom": site["chrom"],
                        "pos": site["pos"],
                        "ref": site["ref"],
                        "alt": site["alt"],
                        "call": "nocall",
                        "dp": "",
                        "alt_depth": "",
                        "filter": "",
                    }
                )
    calls.sort(key=lambda r: (r["region"], r["pos"], r["ref"], r["alt"], r["haplotype"], r["call"]))
    write_rows(prefix + ".copies.tsv.gz", COPY_COLUMNS, copies)
    write_rows(prefix + ".calls.tsv.gz", CALL_COLUMNS, calls)


def read_manifest(path):
    """sample_id, copies, calls (tab-separated, no header)."""
    rows = []
    for line in open(path):
        if not line.strip():
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) != 3:
            raise ValueError(f"Manifest rows need sample_id, copies, calls: {line!r}")
        rows.append(fields)
    ids = [r[0] for r in rows]
    if len(set(ids)) != len(ids):
        dup = sorted({i for i in ids if ids.count(i) > 1})
        raise ValueError(f"Duplicate sample_id in manifest: {dup[:5]}")
    return rows


def cohort_sources(args):
    """[(expected sample_id or None, copies path, calls path)]: one per manifest
    row (per-sample extracts), or the cohort tables cohort-build wrote."""
    if args.manifest:
        return read_manifest(args.manifest)
    return [(None, args.copies, args.calls)]


def load_region_data(sources, regions):
    """region -> sample -> {copies: {hap: row}, alt: {allele: [(hap, dp, alt_depth, filter)]},
    alt_at: {pos: set(alleles)}, nocall: {pos: set(haps)}, failed: bool}. Calls are kept
    as small tuples."""
    data = {r: {} for r in regions}
    for expected, copies_path, calls_path in sources:
        for row in read_rows(copies_path):
            if expected is not None and row["sample_id"] != expected:
                raise ValueError(f"{copies_path}: sample_id {row['sample_id']} != {expected}")
            if row["region"] not in data:
                continue
            entry = data[row["region"]].setdefault(
                row["sample_id"],
                {"copies": {}, "alt": {}, "alt_at": {}, "nocall": {}, "failed": False},
            )
            entry["failed"] = entry["failed"] or row["region_failed"] == "1"
            entry["copies"][row["haplotype"]] = row
        for row in read_rows(calls_path):
            if expected is not None and row["sample_id"] != expected:
                raise ValueError(f"{calls_path}: sample_id {row['sample_id']} != {expected}")
            if row["region"] not in data:
                continue
            entry = data[row["region"]].get(row["sample_id"])
            if entry is None:
                raise ValueError(
                    f"{calls_path}: {row['sample_id']} has calls in {row['region']} without copies"
                )
            pos, ref, alt = trim_allele(int(row["pos"]), row["ref"], row["alt"])
            hap = sys.intern(row["haplotype"])
            if row["call"] == "alt":
                key = (sys.intern(row["chrom"]), pos, ref, alt)
                entry["alt"].setdefault(key, []).append(
                    (hap, row["dp"], row["alt_depth"], sys.intern(row["filter"]))
                )
                entry["alt_at"].setdefault(pos, set()).add(key)
            else:
                # keyed by the trimmed position, like the alleles it blanks
                entry["nocall"].setdefault(pos, set()).add(hap)
    return data


def region_chunks(sources, regions, size=8):
    """Yield (region, data) loading `size` regions per pass over the extracts."""
    for i in range(0, len(regions), size):
        group = regions[i : i + size]
        data = load_region_data(sources, group)
        for region in group:
            yield region, data.pop(region)


def spans(copy, pos):
    try:
        return int(copy["boundary_start"]) <= pos <= int(copy["boundary_end"])
    except ValueError:
        return False


def usable(entry, copy):
    return not entry["failed"] and copy["in_vcf"] == "1"


def write_cohort_tables(manifest, regions, prefix):
    """Concatenate the per-sample extracts (requested regions only) into the
    cohort copies and calls tables, in manifest order."""
    wanted = set(regions)
    for kind, columns, index in (("copies", COPY_COLUMNS, 1), ("calls", CALL_COLUMNS, 2)):
        raw, handle = gzip_text(f"{prefix}.{kind}.tsv.gz")
        with raw, handle:
            writer = csv.DictWriter(
                handle, fieldnames=columns, delimiter="\t", lineterminator="\n"
            )
            writer.writeheader()
            for row in manifest:
                for rec in read_rows(row[index]):
                    if rec["sample_id"] != row[0]:
                        raise ValueError(f"{row[index]}: sample_id {rec['sample_id']} != {row[0]}")
                    if rec["region"] in wanted:
                        writer.writerow(rec)


def cohort_build(args):
    """Cohort tables + allele resource: AC/AN/AF per region, allele and copy class."""
    manifest = read_manifest(args.manifest)
    regions = [r for r in args.regions.split(",") if r]
    write_cohort_tables(manifest, regions, args.prefix)
    # later passes read the cohort tables: fewer, larger files
    sources = [(None, args.prefix + ".copies.tsv.gz", args.prefix + ".calls.tsv.gz")]
    columns = [
        "region", "chrom", "pos", "ref", "alt", "copy_class", "ac", "an", "af",
        "n_carriers", "ac_all_classes", "an_all_classes", "af_all_classes",
    ]
    allele_out = RowWriter(args.prefix + ".alleles.tsv.gz", columns)
    vcf_rows_out, class_rows = [], []
    for region, samples in region_chunks(sources, regions):
        # sorted span endpoints per class -> copies covering a position by bisect
        starts, ends, n_copies, n_samples = {}, {}, {}, {}
        for sample, entry in samples.items():
            seen = set()
            for copy in entry["copies"].values():
                if not usable(entry, copy) or copy["boundary_start"] == "":
                    continue
                cls = copy["copy_class"]
                starts.setdefault(cls, []).append(int(copy["boundary_start"]))
                ends.setdefault(cls, []).append(int(copy["boundary_end"]))
                n_copies[cls] = n_copies.get(cls, 0) + 1
                seen.add(cls)
            for cls in seen:
                n_samples[cls] = n_samples.get(cls, 0) + 1
        for cls in starts:
            starts[cls].sort()
            ends[cls].sort()
            class_rows.append(
                {
                    "region": region,
                    "copy_class": cls,
                    "n_copies": n_copies[cls],
                    "n_samples": n_samples[cls],
                    "n_samples_region": len(samples),
                }
            )
        alleles = {}
        for sample, entry in samples.items():
            if entry["failed"]:
                continue
            for key, haps in entry["alt"].items():
                slot = alleles.setdefault(key, {})
                for call_tuple in haps:
                    copy = entry["copies"].get(call_tuple[0])
                    if copy is None or not usable(entry, copy):
                        continue
                    slot.setdefault(copy["copy_class"], []).append(sample)
        # blanks among spanning copies, per position and class
        blanks = {}
        for sample, entry in samples.items():
            if entry["failed"]:
                continue
            for pos, haps in entry["nocall"].items():
                for hap in haps:
                    copy = entry["copies"].get(hap)
                    if copy is None or not usable(entry, copy) or not spans(copy, pos):
                        continue
                    k = (pos, copy["copy_class"])
                    blanks[k] = blanks.get(k, 0) + 1
        for key in sorted(alleles, key=lambda k: (k[1], k[2], k[3])):
            chrom, pos, ref, alt = key
            per_class = []
            for cls in sorted(starts):
                covering = bisect.bisect_right(starts[cls], pos) - bisect.bisect_left(ends[cls], pos)
                an = covering - blanks.get((pos, cls), 0)
                carriers = alleles[key].get(cls, [])
                ac = len(carriers)
                if an <= 0 and ac == 0:
                    continue
                per_class.append((cls, ac, max(an, ac), len(set(carriers))))
            ac_all = sum(x[1] for x in per_class)
            an_all = sum(x[2] for x in per_class)
            for cls, ac, an, n_carriers in per_class:
                allele_out.write(
                    {
                        "region": region,
                        "chrom": chrom,
                        "pos": pos,
                        "ref": ref,
                        "alt": alt,
                        "copy_class": cls,
                        "ac": ac,
                        "an": an,
                        "af": f"{ac / an:.6g}" if an else "",
                        "n_carriers": n_carriers,
                        "ac_all_classes": ac_all,
                        "an_all_classes": an_all,
                        "af_all_classes": f"{ac_all / an_all:.6g}" if an_all else "",
                    }
                )
            vcf_rows_out.append((chrom, pos, ref, alt, region, per_class, ac_all, an_all))
    allele_out.close()
    write_rows(
        args.prefix + ".copy_classes.tsv.gz",
        ["region", "copy_class", "n_copies", "n_samples", "n_samples_region"],
        class_rows,
    )
    order = {}
    if args.ref_fai:
        for i, line in enumerate(open(args.ref_fai)):
            order[line.split("\t")[0]] = i
    vcf_rows_out.sort(key=lambda r: (order.get(r[0], len(order)), r[0], r[1], r[2], r[3], r[4]))
    with open(args.prefix + ".sites.vcf", "w") as out:
        out.write("##fileformat=VCFv4.2\n")
        if args.ref_fai:
            for line in open(args.ref_fai):
                name, length = line.split("\t")[:2]
                out.write(f"##contig=<ID={name},length={length}>\n")
        out.write('##INFO=<ID=PP_REGION,Number=1,Type=String,Description="Paraphase region">\n')
        out.write('##INFO=<ID=PP_CLASS,Number=.,Type=String,Description="Copy classes with the site in span or the allele called">\n')
        out.write('##INFO=<ID=PP_AC,Number=.,Type=Integer,Description="Copies carrying the allele, per PP_CLASS">\n')
        out.write('##INFO=<ID=PP_AN,Number=.,Type=Integer,Description="Copies spanning the site and called, per PP_CLASS">\n')
        out.write('##INFO=<ID=PP_AC_ALL,Number=1,Type=Integer,Description="Copies carrying the allele, all classes (paralog copies pooled; not a gene frequency)">\n')
        out.write('##INFO=<ID=PP_AN_ALL,Number=1,Type=Integer,Description="Copies called at the site, all classes">\n')
        out.write(f"##paraphase_cohort_version={VERSION}\n")
        out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for chrom, pos, ref, alt, region, per_class, ac_all, an_all in vcf_rows_out:
            info = ";".join(
                [
                    f"PP_REGION={region}",
                    "PP_CLASS=" + ",".join(x[0] for x in per_class),
                    "PP_AC=" + ",".join(str(x[1]) for x in per_class),
                    "PP_AN=" + ",".join(str(x[2]) for x in per_class),
                    f"PP_AC_ALL={ac_all}",
                    f"PP_AN_ALL={an_all}",
                ]
            )
            out.write(f"{chrom}\t{pos}\t{region}:{chrom}:{pos}:{ref}:{alt}\t{ref}\t{alt}\t.\tPASS\t{info}\n")
    provenance = {
        "parser_version": VERSION,
        "parser_sha256": digest(__file__),
        "python_version": sys.version,
        "regions": regions,
        "n_samples": len(manifest),
        "manifest_sha256": digest(args.manifest),
        "input_sha256": {s: [digest(c), digest(k)] for s, c, k in manifest},
        "output_sha256": {
            kind: digest(f"{args.prefix}.{kind}.tsv.gz") for kind in ("copies", "calls")
        },
    }
    write_json(args.prefix + ".cohort_provenance.json", provenance)


def read_pedigree(path):
    ped = {}
    for line in open(path):
        if not line.strip() or line.startswith("#"):
            continue
        fields = line.split()
        if len(fields) < 6:
            raise ValueError(f"PED rows need 6 columns: {line!r}")
        fam, iid, dad, mom, sex, aff = fields[:6]
        if iid in ped:
            raise ValueError(f"Duplicate individual in pedigree: {iid}")
        ped[iid] = {
            "family": fam,
            "father": None if dad in ("0", "", ".") else dad,
            "mother": None if mom in ("0", "", ".") else mom,
            "affected": {"2": "affected", "1": "unaffected"}.get(aff, "unknown"),
        }
    return ped


def parent_status(data_region, parent, key, cls, min_depth):
    if parent is None or parent not in data_region:
        return "not_sequenced", None
    entry = data_region[parent]
    if entry["failed"]:
        return "region_failed", None
    chrom, pos, ref, alt = key
    carried = entry["alt"].get(key)
    if carried:
        classes = {
            entry["copies"][c[0]]["copy_class"] for c in carried if c[0] in entry["copies"]
        }
        return ("carrier" if cls in classes else "carrier_other_class"), None
    for other in entry["alt_at"].get(pos, ()):
        if other != key and any(
            c[0] in entry["copies"] and usable(entry, entry["copies"][c[0]])
            for c in entry["alt"][other]
        ):
            return "other_allele_at_site", None
    covering = [
        c for c in entry["copies"].values()
        if usable(entry, c) and c["copy_class"] == cls and spans(c, pos)
    ]
    if not covering:
        return "class_not_spanning", None
    blank = entry["nocall"].get(pos, set())
    called = [c for c in covering if c["haplotype"] not in blank]
    if not called:
        return "nocall", None
    depths = [float(c["median_dp"]) for c in called if c["median_dp"] != ""]
    best = max(depths) if depths else None
    if best is None or best < min_depth:
        return "ref_low_depth", best
    return "ref", best


def inheritance_tag(f_status, m_status, f_aff, m_aff):
    statuses = {"father": f_status, "mother": m_status}
    if f_status == "not_sequenced" and m_status == "not_sequenced":
        return "no_parents", ""
    carriers = [p for p, s in statuses.items() if s == "carrier"]
    if carriers:
        affected = {"father": f_aff, "mother": m_aff}
        tag = (
            "inherited_affected_parent"
            if any(affected[p] == "affected" for p in carriers)
            else "inherited_unaffected_parent"
        )
        return tag, "+".join(carriers)
    if "carrier_other_class" in statuses.values():
        return "parent_carries_other_class", ""
    if "not_sequenced" in statuses.values():
        seq = [s for s in statuses.values() if s != "not_sequenced"][0]
        return ("duo_absent_in_parent" if seq == "ref" else "duo_unconfirmed"), ""
    if f_status == "ref" and m_status == "ref":
        return "de_novo", ""
    return "de_novo_unconfirmed", ""


def carried_by_class(entry, key):
    """class -> call tuples of the sample's usable copies carrying the allele."""
    per_class = {}
    for call_tuple in entry["alt"][key]:
        copy = entry["copies"].get(call_tuple[0])
        if copy is None or not usable(entry, copy):
            continue
        per_class.setdefault(copy["copy_class"], []).append(call_tuple)
    return per_class


def assess_family(samples, ped, person, key, cls, min_depth):
    f_status, f_dp = parent_status(samples, person["father"], key, cls, min_depth)
    m_status, m_dp = parent_status(samples, person["mother"], key, cls, min_depth)
    f_aff = ped.get(person["father"], {}).get("affected", "") if person["father"] else ""
    m_aff = ped.get(person["mother"], {}).get("affected", "") if person["mother"] else ""
    tag, source = inheritance_tag(f_status, m_status, f_aff, m_aff)
    return f_status, f_dp, f_aff, m_status, m_dp, m_aff, tag, source


def min_alt_fraction(haps):
    fractions = []
    for _, dp, alt_depth, _ in haps:
        try:
            if float(dp) > 0 and alt_depth != "":
                fractions.append(int(alt_depth) / float(dp))
        except ValueError:
            continue
    return f"{min(fractions):.3g}" if fractions else ""


def cohort_family(args):
    """Inheritance tags for every allele a sample carries on a copy class."""
    sources = cohort_sources(args)
    regions = [r for r in args.regions.split(",") if r]
    ped = read_pedigree(args.pedigree)
    samples_seen = sorted({row["sample_id"] for _, path, _ in sources for row in read_rows(path)})
    missing = [s for s in samples_seen if s not in ped]
    if missing:
        raise ValueError(f"{len(missing)} samples absent from the pedigree, e.g. {missing[:3]}")
    resource = {}
    for row in read_rows(args.alleles):
        key = (row["region"], row["chrom"], int(row["pos"]), row["ref"], row["alt"], row["copy_class"])
        resource[key] = row
    columns = [
        "sample_id", "family", "affected", "region", "chrom", "pos", "ref", "alt",
        "copy_class", "copies_carrying", "copies_class_spanning", "haplotypes",
        "min_alt_depth", "min_alt_fraction", "filters", "cohort_ac", "cohort_an", "cohort_af",
        "cohort_carriers", "father_status", "father_dp", "father_affected", "mother_status",
        "mother_dp", "mother_affected", "inheritance", "transmitted_from",
        "trio_kids_carrying", "trio_kids_de_novo", "trio_kids_inherited",
    ]
    out = RowWriter(args.prefix + ".inheritance.tsv.gz", columns)
    mendel = {}
    for region, samples in region_chunks(sources, regions):
        # pass 1: trio children (both parents in the region's data), for the
        # Mendel table and the per-allele trio counts every row carries
        assessed, kid_counts = {}, {}
        for sample in sorted(samples):
            entry = samples[sample]
            person = ped[sample]
            if entry["failed"] or not (
                person["father"] in samples and person["mother"] in samples
            ):
                continue
            for key in entry["alt"]:
                for cls in carried_by_class(entry, key):
                    result = assess_family(samples, ped, person, key, cls, args.min_depth)
                    assessed[(sample, key, cls)] = result
                    tag = result[6]
                    m = mendel.setdefault((region, cls), {})
                    m[tag] = m.get(tag, 0) + 1
                    counts = kid_counts.setdefault(key + (cls,), [0, 0, 0])
                    counts[0] += 1
                    counts[1] += tag == "de_novo"
                    counts[2] += tag.startswith("inherited_")
        # pass 2: every carrier
        for sample in sorted(samples):
            entry = samples[sample]
            if entry["failed"]:
                continue
            person = ped[sample]
            for key in sorted(entry["alt"], key=lambda k: (k[1], k[2], k[3])):
                for cls, haps in sorted(carried_by_class(entry, key).items()):
                    result = assessed.pop((sample, key, cls), None)
                    if result is None:
                        result = assess_family(samples, ped, person, key, cls, args.min_depth)
                    f_status, f_dp, f_aff, m_status, m_dp, m_aff, tag, source = result
                    res = resource.get((region,) + key + (cls,))
                    af = float(res["af"]) if res and res["af"] else None
                    if args.max_af is not None and af is not None and af > args.max_af:
                        continue
                    n_class = sum(
                        1 for c in entry["copies"].values()
                        if usable(entry, c) and c["copy_class"] == cls and spans(c, key[1])
                    )
                    kids = kid_counts.get(key + (cls,), [0, 0, 0])
                    out.write(
                        {
                            "sample_id": sample,
                            "family": person["family"],
                            "affected": person["affected"],
                            "region": region,
                            "chrom": key[0],
                            "pos": key[1],
                            "ref": key[2],
                            "alt": key[3],
                            "copy_class": cls,
                            "copies_carrying": len(haps),
                            "copies_class_spanning": n_class,
                            "haplotypes": ",".join(c[0] for c in haps),
                            "min_alt_depth": min(
                                (int(c[2]) for c in haps if c[2]), default=""
                            ),
                            "min_alt_fraction": min_alt_fraction(haps),
                            "filters": ",".join(sorted({c[3] for c in haps})),
                            "cohort_ac": res["ac"] if res else "",
                            "cohort_an": res["an"] if res else "",
                            "cohort_af": res["af"] if res else "",
                            "cohort_carriers": res["n_carriers"] if res else "",
                            "father_status": f_status,
                            "father_dp": "" if f_dp is None else f_dp,
                            "father_affected": f_aff,
                            "mother_status": m_status,
                            "mother_dp": "" if m_dp is None else m_dp,
                            "mother_affected": m_aff,
                            "inheritance": tag,
                            "transmitted_from": source,
                            "trio_kids_carrying": kids[0],
                            "trio_kids_de_novo": kids[1],
                            "trio_kids_inherited": kids[2],
                        }
                    )
    out.close()
    tags = sorted({t for m in mendel.values() for t in m})
    mrows = []
    for (region, cls), m in sorted(mendel.items()):
        total = sum(m.values())
        row = {"region": region, "copy_class": cls, "trio_child_calls": total}
        row.update({t: m.get(t, 0) for t in tags})
        row["de_novo_fraction"] = f"{m.get('de_novo', 0) / total:.4g}" if total else ""
        mrows.append(row)
    write_rows(
        args.prefix + ".mendel.tsv.gz",
        ["region", "copy_class", "trio_child_calls"] + tags + ["de_novo_fraction"],
        mrows,
    )
    write_json(
        args.prefix + ".family_provenance.json",
        {
            "parser_version": VERSION,
            "parser_sha256": digest(__file__),
            "python_version": sys.version,
            "regions": regions,
            "min_depth": args.min_depth,
            "max_af": args.max_af,
            "pedigree_sha256": digest(args.pedigree),
            "alleles_sha256": digest(args.alleles),
            "input_sha256": [[digest(c), digest(k)] for _, c, k in sources],
        },
    )


URI_SCHEME = re.compile(r"^[A-Za-z][A-Za-z0-9+.-]*://")


def apply_paths(request, overrides):
    """Point request file entries at the paths the task actually sees.

    Cromwell's write_json writes each File as its original location (e.g. a
    gs:// URI), not the localized copy; only command-line interpolation gives
    the local path. Each override is [KEY, PATH, ...]: a scalar entry takes
    exactly one PATH; a list (or region-keyed dict) entry takes one PATH per
    element, in order, and an empty one takes none. Basenames must match so a
    mix-up fails instead of reading the wrong file. Afterwards no request
    value may still be a URI.
    """
    request = dict(request)
    for key, *paths in overrides or []:
        if key not in request:
            raise ValueError(f"--path {key}: not a request field")
        old = request[key]
        if isinstance(old, dict):
            olds = list(old.values())
        elif isinstance(old, list):
            olds = old
        else:
            olds = [old]
        if old is None or len(olds) != len(paths):
            raise ValueError(
                f"--path {key}: {len(paths)} path(s) for "
                f"{0 if old is None else len(olds)} request value(s)"
            )
        for before, after in zip(olds, paths):
            if PurePosixPath(unquote(str(before))).name != PurePosixPath(after).name:
                raise ValueError(f"--path {key}: {after} does not match {before}")
        if isinstance(old, dict):
            request[key] = dict(zip(old, paths))
        elif isinstance(old, list):
            request[key] = list(paths)
        else:
            request[key] = paths[0]
    for key, value in request.items():
        if isinstance(value, dict):
            items = list(value.values())
        elif isinstance(value, list):
            items = value
        else:
            items = [value]
        for item in items:
            if isinstance(item, str) and URI_SCHEME.match(item):
                raise ValueError(
                    f"Request field {key} is a remote URI ({item}); pass the "
                    "localized path with --path"
                )
    return request


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "stage",
        choices=[
            "prepare",
            "annotate",
            "report",
            "validate-rules",
            "cohort-build",
            "cohort-family",
        ],
    )
    parser.add_argument(
        "--request",
        help="JSON request file (rules file for validate-rules); per-sample stages",
    )
    parser.add_argument(
        "--path",
        nargs="+",
        action="append",
        metavar=("KEY", "PATH"),
        help="Replace request file KEY with local PATH(s); repeatable. "
        "Needed on Cromwell, whose write_json keeps gs:// paths.",
    )
    cohort = parser.add_argument_group("cohort stages")
    cohort.add_argument("--manifest", help="TSV: sample_id, copies.tsv.gz, calls.tsv.gz "
                        "(per-sample extracts; cohort-build, or cohort-family instead of --copies/--calls)")
    cohort.add_argument("--copies", help="Cohort copies table from cohort-build (cohort-family)")
    cohort.add_argument("--calls", help="Cohort calls table from cohort-build (cohort-family)")
    cohort.add_argument("--regions", help="Comma-separated Paraphase regions")
    cohort.add_argument("--prefix", help="Output prefix")
    cohort.add_argument("--ref-fai", help="Reference .fai (contig order, header)")
    cohort.add_argument("--pedigree", help="PED file (cohort-family)")
    cohort.add_argument("--alleles", help="cohort-build alleles.tsv.gz (cohort-family)")
    cohort.add_argument("--min-depth", type=float, default=4,
                        help="Median depth a parent copy needs for a reference call")
    cohort.add_argument("--max-af", type=float, default=None,
                        help="Skip alleles above this class AF (cohort-family)")
    args = parser.parse_args()
    if args.stage in ("cohort-build", "cohort-family"):
        need = ["regions", "prefix"] + (
            ["pedigree", "alleles"] if args.stage == "cohort-family" else ["manifest"]
        )
        absent = [n for n in need if getattr(args, n) is None]
        if absent:
            parser.error(f"{args.stage} needs --" + ", --".join(absent))
        if args.stage == "cohort-family" and not args.manifest and not (args.copies and args.calls):
            parser.error("cohort-family needs --manifest or both --copies and --calls")
        {"cohort-build": cohort_build, "cohort-family": cohort_family}[args.stage](args)
    elif args.request is None:
        parser.error("--request is required for " + args.stage)
    elif args.stage == "validate-rules":
        load_rules(args.request)
    else:
        {"prepare": prepare, "annotate": annotate, "report": report}[args.stage](
            apply_paths(read_json(args.request), args.path)
        )


if __name__ == "__main__":
    main()
