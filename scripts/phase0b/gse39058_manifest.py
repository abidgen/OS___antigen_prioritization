#!/usr/bin/env python3
"""GSE39058 platform -> GSM -> patient manifest, from series-matrix HEADERS only.

Usage:
    python3 -I gse39058_manifest.py <out_tsv> <series_matrix.txt.gz> [<series_matrix.txt.gz> ...]

GSE39058 mixes an mRNA platform (GPL14951, Illumina HumanHT-12 WG-DASL v4, FFPE-oriented)
and a miRNA platform (GPL15762) over overlapping patients. Characteristics columns are NOT
aligned across samples (samples carry different numbers of fields), so each
`!Sample_characteristics_ch1` cell is parsed as its own `key: value` pair, never by column
position.

Output columns: platform, molecule, gsm, title, specimen, title_id, source_name, every
characteristics key, relation, plus two DERIVED columns:

  patient_key   '<platform>:pair<N>' when a 'biopsy/resection pair' is stated, else
                '<platform>:biopsy<title_id>'. Scoped per platform: the headers give no
                cross-platform patient link, so none is asserted.
  analysis_role pretreatment_biopsy  one per patient; the prevalence denominator
                reanalysis_duplicate 'Reanalysis of: GSM...' - the SAME arrays re-normalized
                                     in the pair batch (verified 2026-11-24: r = 0.9970,
                                     identical across all 5 mRNA pairs, vs median 0.62
                                     between distinct samples). Never counted.
                post_chemo_resection second specimen from an already-counted patient,
                                     different clinical setting. Excluded from prevalence.
"""
import csv
import gzip
import re
import sys
from collections import Counter, defaultdict

TITLE = re.compile(r"^OS_(?P<specimen>[A-Za-z]+)_(?P<id>[^ ]+)\s*\((?P<mol>[^)]+)\)\s*$")


def parse(path: str) -> list[dict]:
    fields = defaultdict(list)
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("!series_matrix_table_begin"):
                break
            if line.startswith("!Sample_"):
                key, *vals = next(csv.reader([line.rstrip("\n")], delimiter="\t"))
                fields[key].append(vals)
    gsms = fields["!Sample_geo_accession"][0]
    out = []
    for i, gsm in enumerate(gsms):
        rec = {
            "platform": fields["!Sample_platform_id"][0][i],
            "gsm": gsm,
            "title": fields["!Sample_title"][0][i],
            "source_name": fields["!Sample_source_name_ch1"][0][i],
            "relation": " ; ".join(v[i] for v in fields.get("!Sample_relation", []) if v[i]),
        }
        m = TITLE.match(rec["title"])
        rec["specimen"], rec["title_id"], rec["molecule"] = (
            (m["specimen"], m["id"], m["mol"]) if m else ("", "", ""))
        for col in fields.get("!Sample_characteristics_ch1", []):
            cell = col[i]
            if ":" in cell:
                k, v = cell.split(":", 1)
                rec[k.strip()] = v.strip()
        pair = rec.get("biopsy/resection pair", "NA")
        rec["patient_key"] = (f"{rec['platform']}:pair{pair}" if pair not in ("", "NA")
                              else f"{rec['platform']}:biopsy{rec['title_id']}")
        if rec["relation"].startswith("Reanalysis of:"):
            rec["analysis_role"] = "reanalysis_duplicate"
        elif rec["specimen"] == "Resection":
            rec["analysis_role"] = "post_chemo_resection"
        elif rec["specimen"] == "Biopsy":
            rec["analysis_role"] = "pretreatment_biopsy"
        else:
            raise SystemExit(f"unclassifiable GSM {gsm}: {rec['title']!r}")
        out.append(rec)
    return out


def main() -> None:
    out_tsv, paths = sys.argv[1], sys.argv[2:]
    recs = [r for p in paths for r in parse(p)]
    cols = ["platform", "molecule", "gsm", "patient_key", "analysis_role", "title",
            "specimen", "title_id", "source_name"]
    extra = sorted({k for r in recs for k in r} - set(cols) - {"relation"})
    cols += extra + ["relation"]
    with open(out_tsv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", restval="")
        w.writeheader()
        w.writerows(recs)
    print(f"wrote {out_tsv}: {len(recs)} GSMs")

    for plat in sorted({r["platform"] for r in recs}):
        rs = [r for r in recs if r["platform"] == plat]
        print(f"\n== {plat}: {len(rs)} GSMs, molecule={dict(Counter(r['molecule'] for r in rs))}")
        print("  specimen:", dict(Counter(r["specimen"] for r in rs)))
        print("  source_name:", dict(Counter(r["source_name"] for r in rs).most_common(6)))
        pairs = Counter(r.get("biopsy/resection pair", "<absent>") for r in rs)
        print("  biopsy/resection pair:", dict(pairs))
        print("  with relation:", sum(bool(r["relation"]) for r in rs),
              "e.g.", [r["relation"] for r in rs if r["relation"]][:2])
        print("  analysis_role:", dict(Counter(r["analysis_role"] for r in rs)))
        pts = {r["patient_key"] for r in rs}
        pre = [r for r in rs if r["analysis_role"] == "pretreatment_biopsy"]
        print(f"  patients: {len(pts)}; pretreatment biopsies: {len(pre)}")
        if len(pre) != len(pts) or len({r['patient_key'] for r in pre}) != len(pre):
            raise SystemExit(f"{plat}: expected exactly one pretreatment biopsy per patient")


if __name__ == "__main__":
    main()
