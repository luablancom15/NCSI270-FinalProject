import csv, glob, os
from collections import Counter
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SRC = "/hickory/users/l/u/luabm/NSCI270 FINAL PROJECT/participants.tsv"
BIDS = "/hickory/users/l/u/luabm/bids_fmriprep"
OUT = "/hickory/users/l/u/luabm/derivatives/demographics"
text = open(SRC, encoding="utf-8", errors="replace").read().replace("\r\n", "\n").replace("\r", "\n")
info = {r["participant_id"].strip(): r for r in csv.DictReader(text.splitlines(), delimiter="\t")}
bids = sorted(os.path.basename(d) for d in glob.glob(BIDS + "/sub-*"))
c = Counter(info[s]["sex"].strip() for s in bids)
labels = {"F": "Female", "M": "Male"}
order = ["F", "M"]
vals = [c[k] for k in order]
total = sum(vals)
colors = ["#DD8452", "#4C72B0"]
fig, ax = plt.subplots(figsize=(5.5, 5), dpi=150)
wedges, _ = ax.pie(vals, colors=colors, startangle=90, counterclock=False,
                   wedgeprops=dict(width=0.38, edgecolor="white"))
for w, k in zip(wedges, order):
    ang = (w.theta2 + w.theta1) / 2.0
    import math
    x = 0.81 * math.cos(math.radians(ang)); y = 0.81 * math.sin(math.radians(ang))
    ax.text(x, y, "%s\n%d (%.0f%%)" % (labels[k], c[k], 100 * c[k] / total), ha="center", va="center",
            fontsize=9, color="white", fontweight="bold")
ax.text(0, 0, "n = %d" % total, ha="center", va="center", fontsize=12)
ax.set_title("Sex distribution (90 subjects)")
ax.set_aspect("equal")
fig.tight_layout(); fig.savefig(OUT + "/sex_overall_donut.png"); plt.close(fig)
with open(OUT + "/sex_overall.tsv", "w") as f:
    f.write("sex\tn\tpct\n")
    for k in order:
        f.write("%s\t%d\t%.1f\n" % (labels[k], c[k], 100 * c[k] / total))
print("written", dict(c))
