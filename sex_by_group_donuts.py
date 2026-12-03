import csv, glob, os, math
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
groups = ["MC", "EB", "LB"]
names = {"F": "Female", "M": "Male"}
colors = ["#DD8452", "#4C72B0"]
fig, axes = plt.subplots(1, 3, figsize=(11, 4.2), dpi=150)
rows = []
for ax, g in zip(axes, groups):
    c = Counter(info[s]["sex"].strip() for s in bids if info[s]["group"].strip() == g)
    order = ["F", "M"]
    vals = [c.get(k, 0) for k in order]
    total = sum(vals)
    rows.append((g, c.get("F", 0), c.get("M", 0), total))
    wedges, _ = ax.pie(vals, colors=colors, startangle=90, counterclock=False,
                       wedgeprops=dict(width=0.38, edgecolor="white"))
    for w, k, v in zip(wedges, order, vals):
        if v == 0:
            continue
        ang = (w.theta2 + w.theta1) / 2.0
        x = 0.81 * math.cos(math.radians(ang)); y = 0.81 * math.sin(math.radians(ang))
        ax.text(x, y, "%s\n%d (%.0f%%)" % (names[k], v, 100 * v / total), ha="center", va="center",
                fontsize=8, color="white", fontweight="bold")
    ax.text(0, 0, "n = %d" % total, ha="center", va="center", fontsize=11)
    ax.set_title("Group %s" % g, fontsize=12)
    ax.set_aspect("equal")
fig.suptitle("Sex distribution within each group (90 subjects)", fontsize=13)
fig.tight_layout()
fig.savefig(OUT + "/sex_by_group_donuts.png")
plt.close(fig)
with open(OUT + "/sex_by_group.tsv", "w") as f:
    f.write("group\tF\tM\ttotal\tpct_F\tpct_M\n")
    for g, F, M, T in rows:
        f.write("%s\t%d\t%d\t%d\t%.1f\t%.1f\n" % (g, F, M, T, 100*F/T, 100*M/T))
print(open(OUT + "/sex_by_group.tsv").read())
