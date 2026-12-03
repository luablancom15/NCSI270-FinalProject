import csv, glob, os, statistics
from collections import Counter, defaultdict
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

SRC = "/hickory/users/l/u/luabm/NSCI270 FINAL PROJECT/participants.tsv"
BIDS = "/hickory/users/l/u/luabm/bids_fmriprep"
OUT = "/hickory/users/l/u/luabm/derivatives/demographics"

text = open(SRC, encoding="utf-8", errors="replace").read().replace("\r\n", "\n").replace("\r", "\n")
rows = list(csv.DictReader(text.splitlines(), delimiter="\t"))
bids = sorted(os.path.basename(d) for d in glob.glob(BIDS + "/sub-*"))
assert len(bids) == 90, len(bids)
info = {r["participant_id"].strip(): r for r in rows}
missing = [s for s in bids if s not in info]
print("BIDS subjects:", len(bids), "missing from participants.tsv:", missing)
sel = [info[s] for s in bids if s in info]
print("sex values:", Counter(r["sex"].strip() for r in sel))
print("group values:", Counter(r["group"].strip() for r in sel))

def age_of(r):
    try:
        return float(r["age"])
    except ValueError:
        return None
ages = [(r["group"].strip(), r["sex"].strip(), age_of(r)) for r in sel]
print("non-numeric ages:", sum(a[2] is None for a in ages))
groups = ["MC", "EB", "LB"]
sexes = sorted(set(a[1] for a in ages))

# table
with open(OUT + "/group_sex_table.tsv", "w") as f:
    f.write("group\t" + "\t".join(sexes) + "\ttotal\tpct_of_total\n")
    for g in groups:
        c = Counter(a[1] for a in ages if a[0] == g)
        tot = sum(c.values())
        f.write(g + "\t" + "\t".join(str(c.get(s, 0)) for s in sexes) + "\t%d\t%.1f\n" % (tot, 100 * tot / len(ages)))
    c = Counter(a[1] for a in ages)
    f.write("Total\t" + "\t".join(str(c.get(s, 0)) for s in sexes) + "\t%d\t100.0\n" % len(ages))

with open(OUT + "/age_summary.tsv", "w") as f:
    f.write("group\tn\tn_age_missing\tmean\tsd\tmin\tmax\tmedian\n")
    for g in groups + ["All"]:
        a = [x[2] for x in ages if (g == "All" or x[0] == g) and x[2] is not None]
        nm = sum(1 for x in ages if (g == "All" or x[0] == g) and x[2] is None)
        f.write("%s\t%d\t%d\t%.1f\t%.1f\t%.0f\t%.0f\t%.1f\n" % (g, len(a), nm, statistics.mean(a),
                statistics.stdev(a), min(a), max(a), statistics.median(a)))
print(open(OUT + "/group_sex_table.tsv").read())
print(open(OUT + "/age_summary.tsv").read())

# figure 1: counts by group and sex
colors = {"F": "#DD8452", "M": "#4C72B0"}
fig, ax = plt.subplots(figsize=(7, 4.5), dpi=150)
x = np.arange(len(groups)); w = 0.38
for i, s in enumerate(sexes):
    vals = [sum(1 for a in ages if a[0] == g and a[1] == s) for g in groups]
    bars = ax.bar(x + (i - (len(sexes)-1)/2) * w, vals, w, label=s, color=colors.get(s, "grey"))
    ax.bar_label(bars, fontsize=8)
ax.set_xticks(x, [f"{g} (n={sum(1 for a in ages if a[0]==g)})" for g in groups])
ax.set_ylabel("Number of participants")
ax.set_title("Group and sex distribution (90 subjects with fMRI and T1w)")
ax.legend(title="Sex", frameon=False)
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout(); fig.savefig(OUT + "/group_sex_counts.png"); plt.close(fig)

# figure 2: percent of sex within group (stacked 100%)
fig, ax = plt.subplots(figsize=(7, 4.5), dpi=150)
bottom = np.zeros(len(groups))
for s in sexes:
    pct = []
    for g in groups:
        tot = sum(1 for a in ages if a[0] == g)
        pct.append(100 * sum(1 for a in ages if a[0] == g and a[1] == s) / tot)
    pct = np.array(pct)
    ax.bar(groups, pct, bottom=bottom, label=s, color=colors.get(s, "grey"))
    for i, p in enumerate(pct):
        if p > 4:
            ax.text(i, bottom[i] + p/2, "%.0f%%" % p, ha="center", va="center", fontsize=8, color="white")
    bottom += pct
ax.set_ylabel("Percent of group")
ax.set_ylim(0, 100)
ax.set_title("Sex composition within each group")
ax.legend(title="Sex", frameon=False, loc="upper left", bbox_to_anchor=(1.0, 1.0))
ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout(); fig.savefig(OUT + "/group_sex_percent.png"); plt.close(fig)

# figure 3: age distribution overall and by group
fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 4.5), dpi=150, gridspec_kw={"width_ratios": [1.4, 1]})
gcol = {"MC": "#4C72B0", "EB": "#55A868", "LB": "#C44E52"}
allages = [a[2] for a in ages if a[2] is not None]
bins = np.arange(np.floor(min(allages)), np.ceil(max(allages)) + 2, 1)
a1.hist([[a[2] for a in ages if a[0] == g and a[2] is not None] for g in groups], bins=bins,
        stacked=True, color=[gcol[g] for g in groups], label=groups, edgecolor="white")
a1.set_xlabel("Age (years)"); a1.set_ylabel("Number of participants")
a1.set_title("Age distribution (stacked by group)")
a1.legend(title="Group", frameon=False)
data = [[a[2] for a in ages if a[0] == g and a[2] is not None] for g in groups]
bp = a2.boxplot(data, labels=[f"{g}" for g in groups], patch_artist=True)
for patch, g in zip(bp["boxes"], groups):
    patch.set_facecolor(gcol[g]); patch.set_alpha(0.6)
a2.set_ylabel("Age (years)"); a2.set_title("Age by group")
for ax in (a1, a2):
    ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout(); fig.savefig(OUT + "/age_distribution.png"); plt.close(fig)
print("figures written")
