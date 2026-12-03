import csv, glob, os, statistics, html
from collections import Counter
OUT = "/hickory/users/l/u/luabm/derivatives/demographics"
t = open("/hickory/users/l/u/luabm/NSCI270 FINAL PROJECT/participants.tsv", encoding="utf-8", errors="replace").read().replace("\r\n","\n").replace("\r","\n")
rows = {r["participant_id"].strip(): r for r in csv.DictReader(t.splitlines(), delimiter="\t")}
bids = sorted(os.path.basename(d) for d in glob.glob("/hickory/users/l/u/luabm/bids_fmriprep/sub-*"))
assert len(bids) == 90
people = [rows[s] for s in bids]
groups = [("Whole group", people), ("Early-acquisition bilinguals (EB)", [p for p in people if p["group"].strip()=="EB"]),
          ("Late-acquisition bilinguals (LB)", [p for p in people if p["group"].strip()=="LB"]),
          ("Monolingual controls (MC)", [p for p in people if p["group"].strip()=="MC"])]

def num(vals):
    out = []
    for v in vals:
        try: out.append(float(v))
        except ValueError: pass
    return out
def fmt(x):
    return ("%d" % x) if float(x).is_integer() else ("%.1f" % x)
def desc(vals):
    v = num(vals)
    if not v: return "n/a"
    m = Counter([int(x) for x in v]).most_common(1)[0][0]
    return "Range: %s–%s; Mean: %.1f (SD %.1f); Mode: %d" % (fmt(min(v)), fmt(max(v)), statistics.mean(v), statistics.stdev(v) if len(v)>1 else 0, m)
def count_block(vals, cats):
    n = len(vals); c = Counter(vals)
    lines = ["%s: %d (%.0f%%)" % (k, c.get(k,0), 100*c.get(k,0)/n) for k in cats if c.get(k,0)]
    na = sum(c.get(k,0) for k in c if k not in cats)
    if na: lines.append("n/a: %d (%.0f%%)" % (na, 100*na/n))
    return lines

rowsdef = []
rowsdef.append(("n=", [str(len(g)) for _, g in groups]))
rowsdef.append(("Gender", [ "\n".join(count_block([p["sex"].strip() for p in g], ["F","M"]) ).replace("F:", "Female:").replace("M:", "Male:") for _, g in groups]))
rowsdef.append(("Age (years)", [desc([p["age"] for p in g]) for _, g in groups]))
rowsdef.append(("Ethnicity (self-reported)", [ "\n".join(count_block([p["ethnicity"].strip() for p in g], ["1","2","3"]) ).replace("1:", "White:").replace("2:", "Hispanic or Latino/a:").replace("3:", "Hispanic or Latino/a, White:") for _, g in groups]))
rowsdef.append(("Years of education", [desc([p["years_education"] for p in g]) for _, g in groups]))
rowsdef.append(("Number of languages", [ "\n".join(count_block([p["num_lang"].strip() for p in g], ["1","2","3","4","5","6"])) for _, g in groups]))
rowsdef.append(("English proficiency score", [ ("Mean %.1f (SD %.1f); n=%d" % (statistics.mean(num([p["eng_proficiency_score"] for p in g])), statistics.stdev(num([p["eng_proficiency_score"] for p in g])), len(num([p["eng_proficiency_score"] for p in g])))) if num([p["eng_proficiency_score"] for p in g]) else "n/a" for _, g in groups]))
rowsdef.append(("Spanish proficiency score", [ ("Mean %.1f (SD %.1f); n=%d" % (statistics.mean(num([p["sp_proficiency_score"] for p in g])), statistics.stdev(num([p["sp_proficiency_score"] for p in g])), len(num([p["sp_proficiency_score"] for p in g])))) if num([p["sp_proficiency_score"] for p in g]) else "n/a" for _, g in groups]))
rowsdef.append(("Age of acquisition (second language)", [ ("Mean %.1f; range %s–%s; n=%d" % (statistics.mean(num([p["aoa"] for p in g])), fmt(min(num([p["aoa"] for p in g]))), fmt(max(num([p["aoa"] for p in g]))), len(num([p["aoa"] for p in g])))) if num([p["aoa"] for p in g]) else "n/a" for _, g in groups]))

hdr = ["Variable"] + [name for name, _ in groups]
with open(OUT + "/table1_90subjects.tsv", "w") as f:
    f.write("\t".join(hdr) + "\n")
    for r, vals in rowsdef:
        f.write("\t".join([r] + [v.replace("\n", "; ") for v in vals]) + "\n")
body = []
for r, vals in rowsdef:
    cells = "".join("<td>%s</td>" % html.escape(v).replace("\n", "<br>") for v in vals)
    body.append("<tr><th>%s</th>%s</tr>" % (html.escape(r), cells))
page = """<!doctype html><html><head><meta charset='utf-8'><title>Table 1 (90 subjects)</title>
<style>body{font-family:Arial,sans-serif;margin:24px}table{border-collapse:collapse;font-size:13px}
th,td{border:1px solid #999;padding:6px 8px;vertical-align:top;text-align:left}th{background:#f0f0f0}</style></head><body>
<h3>Participant characteristics (90 subjects with fMRI and T1w)</h3>
<p>Source: participants.tsv (course folder). Group and ethnicity labels from participants.json. Profession, education categories and countries of residence are not in the file.</p>
<table><tr>%s</tr>%s</table></body></html>""" % ("".join("<th>%s</th>" % html.escape(h) for h in hdr), "".join(body))
open(OUT + "/table1_90subjects.html", "w", encoding="utf-8").write(page)
print(open(OUT + "/table1_90subjects.tsv").read())
