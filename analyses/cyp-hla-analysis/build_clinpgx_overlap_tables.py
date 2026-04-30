#!/usr/bin/env python3
"""Build CYP and HLA ClinPGx overlap tables from a GWAS summary table."""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

BASE = "https://api.pharmgkb.org/v1/data"
DRUG_TERM_FALLBACKS = {"paracetamol": ["paracetamol", "acetaminophen"]}
PHENO_DOSE = "median_dose__ln"
PHENO_TREAT = "longest_therapy_duration__ln"
NEG_PATTERN = "is not associated"
HLA_RE = re.compile(r"(HLA-[A-Z0-9]+)\s*\*\s*(\d{2}(?::\d{2,3}){0,2})", re.IGNORECASE)


def read_tsv(path: Path) -> list[dict]:
    with path.open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path: Path, rows: list[dict], cols: list[str]) -> None:
    with path.open("w", encoding="utf-8", newline="") as out:
        w = csv.DictWriter(out, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def level_key(level: str) -> tuple[int, int]:
    if level == "no_level":
        return (99, 99)
    m = re.fullmatch(r"(\d+)([A-Z]?)", level)
    if not m:
        return (98, 99)
    n = int(m.group(1))
    s = m.group(2)
    return (n, {"": 0, "A": 0, "B": 1}.get(s, 2))


def p_float(p: str) -> float:
    try:
        return float(p)
    except Exception:
        return math.inf


def fetch_json(endpoint: str, drug_term: str) -> dict:
    q = urllib.parse.urlencode({"relatedChemicals.name": drug_term, "view": "min"})
    url = f"{BASE}/{endpoint}?{q}"
    req = urllib.request.Request(url, headers={"User-Agent": "clinpgx-overlap/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=180) as resp:
            return json.load(resp)
    except urllib.error.HTTPError as e:
        if e.code == 404:
            return {"data": []}
        raise


def fetch_clinpgx_rows(gwas_rows: list[dict]) -> list[dict]:
    drugs = sorted({(r.get("drug") or "").strip().lower() for r in gwas_rows if (r.get("drug") or "").strip()})
    genes_keep = {(r.get("Gene") or "").strip() for r in gwas_rows if (r.get("Gene") or "").strip()}
    out: list[dict] = []

    for drug in drugs:
        terms = DRUG_TERM_FALLBACKS.get(drug, [drug])
        for endpoint in ("clinicalAnnotation", "variantAnnotation"):
            found = False
            for term in terms:
                payload = fetch_json(endpoint, term)
                ann_type = "clinical" if endpoint == "clinicalAnnotation" else "variant"
                for rec in payload.get("data", []):
                    loc = rec.get("location") or {}
                    rec_genes = {g.get("symbol") for g in (loc.get("genes") or []) if g.get("symbol")}
                    keep = sorted(rec_genes & genes_keep)
                    if not keep:
                        continue
                    ev = ((rec.get("levelOfEvidence") or {}).get("term") or "") if ann_type == "clinical" else ""
                    sig = rec.get("significance", "")
                    if isinstance(sig, dict):
                        sig = sig.get("term", "")
                    chems = ";".join(c.get("name", "") for c in (rec.get("relatedChemicals") or []) if c.get("name"))
                    for gene in keep:
                        out.append(
                            {
                                "drug_query": drug,
                                "drug_term_used": term,
                                "annotation_type": ann_type,
                                "annotation_id": rec.get("id", ""),
                                "accession_id": rec.get("accessionId", ""),
                                "gene": gene,
                                "evidence_level": ev,
                                "location_display": loc.get("displayName", ""),
                                "rsid": loc.get("rsid", ""),
                                "annotation_name": rec.get("name", ""),
                                "significance": sig if ann_type == "variant" else "",
                                "score": rec.get("score", "") if ann_type == "variant" else "",
                                "sentence": rec.get("sentence", "") if ann_type == "variant" else "",
                                "related_chemicals": chems,
                            }
                        )
                if payload.get("data"):
                    found = True
                time.sleep(0.2)
                if found and term != drug:
                    break

    uniq, seen = [], set()
    for r in out:
        k = (r["drug_query"], r["annotation_type"], r["annotation_id"], r["gene"])
        if k not in seen:
            seen.add(k)
            uniq.append(r)
    return uniq


def build_cyp_table(clin_rows: list[dict], gwas_rows: list[dict]) -> list[dict]:
    effects: dict[tuple[str, str], dict[str, str]] = {}
    for r in gwas_rows:
        gene = (r.get("Gene") or "").strip()
        drug = (r.get("drug") or "").strip().lower()
        ph = (r.get("phenotype") or "").strip()
        if not gene.startswith("CYP") or not drug:
            continue
        key = (drug, gene)
        effects.setdefault(key, {"dose_beta": "", "dose_p": "", "treatment_beta": "", "treatment_p": ""})
        if ph == PHENO_DOSE:
            effects[key]["dose_beta"] = (r.get("BETA") or "").strip()
            effects[key]["dose_p"] = (r.get("P") or "").strip()
        elif ph == PHENO_TREAT:
            effects[key]["treatment_beta"] = (r.get("BETA") or "").strip()
            effects[key]["treatment_p"] = (r.get("P") or "").strip()

    best: dict[tuple[str, str], str] = {}
    for r in clin_rows:
        gene = (r.get("gene") or "").strip()
        drug = (r.get("drug_query") or "").strip()
        if not gene.startswith("CYP") or not drug:
            continue
        lev = (r.get("evidence_level") or "").strip() or "no_level"
        key = (drug, gene)
        old = best.get(key)
        if old is None or level_key(lev) < level_key(old):
            best[key] = lev

    out = []
    for drug, gene in sorted(best):
        e = effects.get((drug, gene), {})
        out.append(
            {
                "drug_query": drug,
                "gene": gene,
                "highest_evidence_level": best[(drug, gene)],
                "dose_beta": e.get("dose_beta", ""),
                "dose_p": e.get("dose_p", ""),
                "treatment_beta": e.get("treatment_beta", ""),
                "treatment_p": e.get("treatment_p", ""),
            }
        )
    return out


def parse_hla_alleles(row: dict, gene: str) -> list[str]:
    txt = " | ".join([row.get("location_display", ""), row.get("annotation_name", ""), row.get("sentence", "")])
    out = set()
    for g, a in HLA_RE.findall(txt):
        g = g.upper()
        if g == gene:
            out.add(f"{g}*{a}")
    return sorted(out)


def subtype_of(allele: str) -> str:
    g, rest = allele.split("*", 1)
    return f"{g}*{rest.split(':', 1)[0]}"


def best_variant(cands: list[str], by_var: dict[str, dict[str, dict[str, str]]]) -> str:
    def key(v: str) -> tuple[float, str]:
        b = by_var.get(v, {})
        return (min(p_float((b.get(PHENO_DOSE, {}) or {}).get("P", "")), p_float((b.get(PHENO_TREAT, {}) or {}).get("P", ""))), v)

    return min(cands, key=key)


def variant_has_data(variant: str, by_var: dict[str, dict[str, dict[str, str]]]) -> bool:
    b = by_var.get(variant, {})
    d = b.get(PHENO_DOSE, {}) or {}
    t = b.get(PHENO_TREAT, {}) or {}
    return any((d.get("BETA", ""), d.get("P", ""), t.get("BETA", ""), t.get("P", "")))


def build_hla_table(clin_rows: list[dict], gwas_rows: list[dict]) -> list[dict]:
    keep_hla = {(r.get("Gene") or "").strip() for r in gwas_rows if (r.get("Gene") or "").strip().startswith("HLA-")}
    by_stats: dict[tuple[str, str], dict[str, dict[str, dict[str, str]]]] = {}

    for r in gwas_rows:
        gene = (r.get("Gene") or "").strip()
        drug = (r.get("drug") or "").strip().lower()
        var = (r.get("Variant") or "").strip()
        ph = (r.get("phenotype") or "").strip()
        if gene not in keep_hla or not drug or not var or ph not in {PHENO_DOSE, PHENO_TREAT}:
            continue
        bvar = by_stats.setdefault((drug, gene), {})
        bph = bvar.setdefault(var, {})
        new = {"BETA": (r.get("BETA") or "").strip(), "P": (r.get("P") or "").strip()}
        old = bph.get(ph)
        if old is None or p_float(new["P"]) < p_float(old.get("P", "")):
            bph[ph] = new

    out: list[dict] = []
    for r in clin_rows:
        gene = (r.get("gene") or "").strip()
        drug = (r.get("drug_query") or "").strip()
        if gene not in keep_hla:
            continue
        if NEG_PATTERN in ((r.get("sentence") or "").lower()):
            continue

        bvar = by_stats.get((drug, gene), {})
        vars_all = sorted(bvar.keys())
        matched, level = "", "no_match"

        alleles = parse_hla_alleles(r, gene)
        exact = [a for a in alleles if a in bvar]
        exact_data = [v for v in exact if variant_has_data(v, bvar)]
        if exact_data:
            matched = best_variant(exact_data, bvar)
            level = "exact"
        else:
            subs = sorted({subtype_of(a) for a in alleles})
            sub_hits = [v for v in vars_all if any(v == s or v.startswith(s + ":") for s in subs)]
            sub_data = [v for v in sub_hits if variant_has_data(v, bvar)]
            if sub_data:
                matched = best_variant(sub_data, bvar)
                level = "subtype"
            else:
                gene_data = [v for v in vars_all if variant_has_data(v, bvar)]
                if gene_data:
                    matched = best_variant(gene_data, bvar)
                    level = "gene_level"
                elif exact:
                    matched = exact[0]
                    level = "exact"
                elif sub_hits:
                    matched = sub_hits[0]
                    level = "subtype"
                elif vars_all:
                    matched = vars_all[0]
                    level = "gene_level"
                else:
                    matched = ""
                    level = "no_match"

        dose = (bvar.get(matched, {}) or {}).get(PHENO_DOSE, {}) if matched else {}
        trt = (bvar.get(matched, {}) or {}).get(PHENO_TREAT, {}) if matched else {}
        row = dict(r)
        row["matched_variant"] = matched
        row["overlap_level"] = level
        row["dose_beta"] = dose.get("BETA", "")
        row["dose_p"] = dose.get("P", "")
        row["treatment_beta"] = trt.get("BETA", "")
        row["treatment_p"] = trt.get("P", "")
        out.append(row)
    return out


def dedupe_hla_by_drug_variant(rows: list[dict]) -> list[dict]:
    """Keep one row per drug+ClinPGx variant using best ClinPGx evidence, else first."""
    best_idx: dict[tuple[str, str], int] = {}
    for i, r in enumerate(rows):
        drug = (r.get("drug_query") or "").strip()
        gene = (r.get("gene") or "").strip()
        clin_var = (r.get("location_display") or "").strip()
        if not clin_var:
            clin_var = (r.get("rsid") or "").strip()
        if not clin_var:
            clin_var = (r.get("annotation_name") or "").strip()
        if not clin_var:
            clin_var = (r.get("matched_variant") or "").strip()
        key = (drug, gene, clin_var)
        lev = (r.get("evidence_level") or "").strip() or "no_level"
        j = best_idx.get(key)
        if j is None:
            best_idx[key] = i
            continue
        cur = rows[j]
        cur_lev = (cur.get("evidence_level") or "").strip() or "no_level"
        if level_key(lev) < level_key(cur_lev):
            best_idx[key] = i
    keep = set(best_idx.values())
    return [r for i, r in enumerate(rows) if i in keep]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("input_tsv", nargs="?", default="supplementary_data_hla_pgx.tsv")
    ap.add_argument("--out-cyp", default="clinpgx_cyp_gene_drug_summary.tsv")
    ap.add_argument("--out-hla", default="clingpx_hla_filtered.tsv")
    args = ap.parse_args()

    gwas = read_tsv(Path(args.input_tsv))
    clin = fetch_clinpgx_rows(gwas)
    cyp = build_cyp_table(clin, gwas)
    hla = dedupe_hla_by_drug_variant(build_hla_table(clin, gwas))

    write_tsv(Path(args.out_cyp), cyp, ["drug_query", "gene", "highest_evidence_level", "dose_beta", "dose_p", "treatment_beta", "treatment_p"])
    if hla:
        hla_cols = list(hla[0].keys())
        write_tsv(Path(args.out_hla), hla, hla_cols)
    else:
        write_tsv(Path(args.out_hla), [], ["drug_query", "gene", "matched_variant", "overlap_level", "dose_beta", "dose_p", "treatment_beta", "treatment_p"])

    print(f"saved={args.out_cyp} rows={len(cyp)}")
    print(f"saved={args.out_hla} rows={len(hla)}")


if __name__ == "__main__":
    main()
