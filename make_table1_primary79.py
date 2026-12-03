#!/usr/bin/env python3
"""Table 1 (participant characteristics) for the PRIMARY analysis sample only (N = 79).
Sample: roi_definition/post_xcpd_qc/final_analysis_sets.tsv, column PRIMARY_included == yes.
Variables: participants.tsv (course folder). Labels: participants.json (group, ethnicity).
Writes table1_primary79.tsv and table1_primary79.html inside demographics/. Read-only on inputs."""
import csv, os, statistics, html
from collections import Counter

ROOT = "/hickory/users/l/u/luabm/derivatives"
OUT = ROOT + "/demographics"
PT = "/hickory/users/l/u/luabm/NSCI270 FINAL PROJECT/participants.tsv"
SETS = ROOT + "/roi_definition/post_xcpd_qc/final_analysis_sets.tsv"

text = open(PT, encoding="utf-8", errors="replace").read().replace("\r\n", "\n").replace("\r", "\n")
people = {r["participant_id"].strip()[4:]: r for r in csv.DictReader(text.splitlines(), delimiter="\t")}
sets = list(csv.DictReader(open(SETS), delimiter="\t"))
primary_ids = [r["subject"] for r in sets if r["PRIMARY_included"] == "yes"]
assert len(primary_ids) == 79, len(primary_ids)
P = [people[s] for s in primary_ids]

columns = [("Whole sample (N = %d)" % len(P), P),
           ("Early-acquisition bilinguals (EB)", [p for p in P if p["group"].strip() == "EB"]),
           ("Late-acquisition bilinguals (LB)", [p for p in P if p["group"].strip() == "LB"]),
           ("Monolingual controls (MC)", [p for p in P if p["group"].strip() == "MC"])]

def num(group, key):
    out = []
    for p in group:
        try:
            out.append(float(p[key]))
        except ValueError:
            pass
    return out

def desc(group, key):
    v = num(group, key)
    if not v:
        return "n/a"
    sd = statistics.stdev(v) if len(v) > 1 else 0.0
    mode = Counter(int(x) for x in v).most_common(1)[0][0]
    return "Range: %g–%g; Mean: %.1f (SD %.1f); Median: %g; Mode: %d; n = %d" % (
        min(v), max(v), statistics.mean(v), sd, statistics.median(v), mode, len(v))

def prof(group, key):
    v = num(group, key)
    if not v:
        return "n/a"
    sd = statistics.stdev(v) if len(v) > 1 else 0.0
    return "Mean: %.1f (SD %.1f); n = %d" % (statistics.mean(v), sd, len(v))

def cats(group, key, codes, labels, missing_label=None):
    vals = [p[key].strip() for p in group]
    n = len(vals)
    c = Counter(vals)
    lines = []
    for code, lab in zip(codes, labels):
        k = c.get(code, 0)
        lines.append("%s: %d (%.0f%%)" % (lab, k, 100.0 * k / n))
    other = n - sum(c.get(code, 0) for code in codes)
    if missing_label and other:
        lines.append("%s: %d (%.0f%%)" % (missing_label, other, 100.0 * other / n))
    return "\n".join(lines)

rows = []
rows.append(("n", [str(len(g)) for _, g in columns]))
rows.append(("Gender", [cats(g, "sex", ["F", "M"], ["Female", "Male"]) for _, g in columns]))
rows.append(("Age (years)", [desc(g, "age") for _, g in columns]))
rows.append(("Ethnicity (self-reported)", [cats(g, "ethnicity", ["1", "2", "3"],
             ["White", "Hispanic or Latino/a", "Hispanic or Latino/a, White"]) for _, g in columns]))
rows.append(("Years of education", [desc(g, "years_education") for _, g in columns]))
rows.append(("Number of languages", [cats(g, "num_lang", ["1", "2", "3", "4", "5", "6"],
             ["1", "2", "3", "4", "5", "6"], missing_label="n/a") for _, g in columns]))
rows.append(("English proficiency score", [prof(g, "eng_proficiency_score") for _, g in columns]))
rows.append(("Spanish proficiency score", [prof(g, "sp_proficiency_score") for _, g in columns]))
rows.append(("Age of acquisition, second language (years)", [prof(g, "aoa") for _, g in columns]))

hdr = ["Variable"] + [name for name, _ in columns]
with open(OUT + "/table1_primary79.tsv", "w", newline="") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(hdr)
    for label, cells in rows:
        w.writerow([label] + [c.replace("\n", "; ") for c in cells])

body = "".join("<tr><th>%s</th>%s</tr>" % (html.escape(label),
               "".join("<td>%s</td>" % html.escape(c).replace("\n", "<br>") for c in cells))
               for label, cells in rows)
page = """<!doctype html><html><head><meta charset='utf-8'><title>Table 1 (primary sample, N = 79)</title>
<style>body{font-family:Arial,sans-serif;font-size:11pt;margin:24px}
table{border-collapse:collapse;font-size:10pt}
th,td{border:1px solid #666;padding:5px 7px;vertical-align:top;text-align:left}
th{background:#e8e8e8}</style></head><body>
<h3>Table 1. Participant characteristics, primary analysis sample (N = 79)</h3>
<p style='font-size:9pt'>Sample: 90 subjects with T1w and resting BOLD, minus 9 excluded by coverage (threshold 0.20) and 2 excluded by censoring above 50 %% (sub-3882, sub-3941). Group and ethnicity labels from participants.json. Profession and education categories are not in the source file.</p>
<table><tr>%s</tr>%s</table></body></html>""" % (
    "".join("<th>%s</th>" % html.escape(h) for h in hdr), body)
open(OUT + "/table1_primary79.html", "w", encoding="utf-8").write(page)

print("\t".join(hdr))
for label, cells in rows:
    print(label + "\t" + "\t".join(c.replace("\n", "; ") for c in cells))
