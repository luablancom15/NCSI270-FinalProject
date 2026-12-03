#!/usr/bin/env python3
"""ROI definition for DMN-FPN coupling (Gordon333Ext).
Reads: atlas label table; existing XCP-D coverage and matrix headers (read only).
Computes no connectivity values and uses no group labels."""
import csv, re, os, glob
from collections import Counter

ROOT = "/hickory/users/l/u/luabm/derivatives"
OUT = ROOT + "/roi_definition"
ATLAS_DIR = "/proj/grwulab/ACMLab_Skills/brain-mri-preprocess/assets/shared_atlases/atlas-Gordon333Ext"
DSEG = ATLAS_DIR + "/atlas-Gordon333Ext_dseg.tsv"
RUNS = ["xcpd_36P", "xcpd_acompcor"]
BASE = "sub-%s_task-rest_run-01_space-MNI152NLin2009cAsym_seg-Gordon333Ext"
APPLIED_MIN_COV = 0.35
THRESHOLDS = [("gt0", None), ("ge0.35", 0.35), ("ge0.50", 0.50), ("ge0.80", 0.80), ("ge1.00", 1.00)]

def read_tsv(p):
    with open(p) as f:
        return [r for r in csv.reader(f, delimiter="\t")]

def is_missing(v):
    s = v.strip().lower()
    if s in ("n/a", "na", "nan", ""):
        return True
    try:
        float(s)
        return False
    except ValueError:
        return True

# ---------- 1. atlas parcels ----------
atlas = []
for pos, r in enumerate(read_tsv(DSEG)[1:], 1):
    idx, lab = int(r[0]), r[1]
    if re.match(r"^[LR]_", lab):
        parts = lab.split("_")
        tclass, hemi = "cortical", parts[0]
        net = parts[1]
        network = net if net else "(blank in label)"
        assigned = "yes" if net not in ("", "None") else "no"
        pset = "DMN" if net == "Default" else ("FPN" if net == "FrontoParietal" else "")
    elif lab.startswith("CIT168Subcortical") or lab.startswith("Thalamus"):
        tclass = "subcortical"
        u = lab.upper()
        hemi = "R" if "_RH" in u else ("L" if "_LH" in u else "not labelled")
        network, assigned, pset = "(no network label)", "no", ""
    elif lab.startswith("Cerebellum_Region"):
        tclass, hemi = "cerebellar", "not labelled"
        network, assigned, pset = "(no network label)", "no", ""
    else:
        raise SystemExit("unexpected atlas label: " + lab)
    atlas.append(dict(pos=pos, idx=idx, name=lab, network=network, assigned=assigned,
                      hemi=hemi, tclass=tclass, pset=pset))
names = [a["name"] for a in atlas]
assert len(atlas) == 385, len(atlas)

inv_cols = ["matrix_position", "parcel_index", "parcel_name", "network", "network_assigned",
            "hemisphere", "tissue_class", "parcel_set"]
with open(OUT + "/atlas_parcel_inventory.tsv", "w") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(inv_cols)
    for a in atlas:
        w.writerow([a["pos"], a["idx"], a["name"], a["network"], a["assigned"], a["hemi"], a["tclass"], a["pset"]])

roi = [a for a in atlas if a["pset"]]
roi_cols = ["parcel_index", "parcel_name", "network", "hemisphere", "matrix_position", "tissue_class", "parcel_set"]
with open(OUT + "/rois_DMN_FPN.tsv", "w") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(roi_cols)
    for a in roi:
        w.writerow([a["idx"], a["name"], a["network"], a["hemi"], a["pos"], a["tclass"], a["pset"]])

print("== COUNTS (atlas)")
print("total parcels:", len(atlas))
print("cortical:", sum(a["tclass"] == "cortical" for a in atlas),
      " subcortical:", sum(a["tclass"] == "subcortical" for a in atlas),
      " cerebellar:", sum(a["tclass"] == "cerebellar" for a in atlas))
nets = Counter(a["network"] for a in atlas if a["tclass"] == "cortical")
print("cortical network strings:", dict(nets))
print("cortical, network 'None':", sum(a["network"] == "None" for a in atlas),
      " cortical, blank network:", sum(a["network"] == "(blank in label)" for a in atlas))
print("no network assigned (all parcels):", sum(a["assigned"] == "no" for a in atlas))
print("DMN (Default):", sum(a["pset"] == "DMN" for a in atlas),
      " L:", sum(a["pset"] == "DMN" and a["hemi"] == "L" for a in atlas),
      " R:", sum(a["pset"] == "DMN" and a["hemi"] == "R" for a in atlas))
print("FPN (FrontoParietal):", sum(a["pset"] == "FPN" for a in atlas),
      " L:", sum(a["pset"] == "FPN" and a["hemi"] == "L" for a in atlas),
      " R:", sum(a["pset"] == "FPN" and a["hemi"] == "R" for a in atlas))
print("ROI table rows:", len(roi))

# ---------- 2. subjects and order check ----------
subjects = sorted(os.path.basename(d)[4:] for d in glob.glob(ROOT + "/xcpd_36P/xcp_d/sub-*"))
print("\n== SUBJECTS:", len(subjects))
order_rows = []
mismatch_total = 0
cov_store = {}
for run in RUNS:
    for sub in subjects:
        d = "%s/%s/xcp_d/sub-%s/func" % (ROOT, run, sub)
        rel = read_tsv("%s/%s_stat-pearsoncorrelation_relmat.tsv" % (d, BASE % sub))
        hdr = rel[0][1:]
        rowlab = [r[0] for r in rel[1:]]
        body = rel[1:]
        missing_per_row = [sum(is_missing(v) for v in r[1:]) for r in body]
        excl_in_matrix = [m >= 384 for m in missing_per_row]
        cov_rows = read_tsv("%s/%s_stat-coverage_bold.tsv" % (d, BASE % sub))[1:]
        cov_names = [r[0] for r in cov_rows]
        cov = {r[0]: float(r[1]) for r in cov_rows}
        cov_store[(run, sub)] = cov
        ts = read_tsv("%s/%s_stat-mean_timeseries.tsv" % (d, BASE % sub))[0]
        ts_names = ts[1:] if ts and ts[0] in ("", "Node") else ts
        exp_excl = [cov[n] < APPLIED_MIN_COV for n in names] if cov_names == names else None
        mism = None
        if exp_excl is not None:
            mism = sum(1 for a, b in zip(excl_in_matrix, exp_excl) if a != b)
        ok_hdr = hdr == names
        ok_rows = rowlab == names and len(body) == 385
        ok_cov = cov_names == names
        ok_ts = ts_names == names
        mismatch_total += (0 if ok_hdr and ok_rows and ok_cov and ok_ts and mism == 0 else 1)
        order_rows.append([run, sub, ok_hdr, ok_rows, ok_cov, ok_ts, len(body),
                           sum(excl_in_matrix), mism if mism is not None else "NA"])

with open(OUT + "/verification_order_check.tsv", "w") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["run", "subject", "relmat_header_matches_atlas", "relmat_rows_match_atlas",
                "coverage_order_matches_atlas", "timeseries_order_matches_atlas", "matrix_rows",
                "parcels_all_missing_in_matrix", "disagree_with_coverage_lt_0.35"])
    w.writerows(order_rows)
allok = all(r[2] and r[3] and r[4] and r[5] for r in order_rows)
print("order checks passed for all", len(order_rows), "run-subject pairs:", allok)
print("subjects/runs with any disagreement:", mismatch_total)
print("n/a-row vs coverage<0.35 disagreements (sum):", sum(r[8] for r in order_rows if r[8] != "NA"))

# ---------- 3. coverage rules ----------
dmn = [a for a in atlas if a["pset"] == "DMN"]
fpn = [a for a in atlas if a["pset"] == "FPN"]
summary_rows, subj_rows, parc_rows = [], [], []
for run in RUNS:
    for tname, t in THRESHOLDS:
        def passes(name):
            c = cov_store[(run, sub_cur)][name] if False else None
        common_dmn, common_fpn = None, None
        per_sub = []
        for sub in subjects:
            cov = cov_store[(run, sub)]
            def ok(a):
                c = cov[a["name"]]
                return c > 0 if t is None else c >= t
            dk = [a for a in dmn if ok(a)]
            fk = [a for a in fpn if ok(a)]
            dd = [a for a in dmn if not ok(a)]
            fd = [a for a in fpn if not ok(a)]
            exA = len(dd) + len(fd) > 0
            exB = len(dk) == 0 or len(fk) == 0
            per_sub.append((len(dk), len(fk)))
            subj_rows.append([run, tname, sub, len(dk), len(fk),
                              ";".join(a["name"] for a in dd), ";".join(a["name"] for a in fd),
                              "yes" if exA else "no", "yes" if exB else "no"])
            for a in dd + fd:
                parc_rows.append([run, tname, sub, a["idx"], a["pos"], a["name"], a["network"],
                                  a["hemi"], a["pset"], "%.4f" % cov[a["name"]]])
        dmn_ok = [a for a in dmn if all((cov_store[(run, s)][a["name"]] > 0 if t is None
                                          else cov_store[(run, s)][a["name"]] >= t) for s in subjects)]
        fpn_ok = [a for a in fpn if all((cov_store[(run, s)][a["name"]] > 0 if t is None
                                          else cov_store[(run, s)][a["name"]] >= t) for s in subjects)]
        exA_n = sum(1 for r in subj_rows if r[0] == run and r[1] == tname and r[7] == "yes")
        exB_n = sum(1 for r in subj_rows if r[0] == run and r[1] == tname and r[8] == "yes")
        dk_vals = [p[0] for p in per_sub]; fk_vals = [p[1] for p in per_sub]
        summary_rows.append([run, tname, len(dmn_ok), len(fpn_ok), min(dk_vals), max(dk_vals),
                             min(fk_vals), max(fk_vals), exA_n, exB_n])

with open(OUT + "/coverage_rule_summary.tsv", "w") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["run", "coverage_rule", "DMN_parcels_passing_in_all_subjects", "FPN_parcels_passing_in_all_subjects",
                "DMN_kept_min_across_subjects", "DMN_kept_max", "FPN_kept_min", "FPN_kept_max",
                "subjects_excluded_rule_A_any_drop", "subjects_excluded_rule_B_empty_network"])
    w.writerows(summary_rows)
with open(OUT + "/coverage_affected_subjects.tsv", "w") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["run", "coverage_rule", "subject", "DMN_kept", "FPN_kept", "DMN_dropped", "FPN_dropped",
                "excluded_rule_A", "excluded_rule_B"])
    w.writerows(subj_rows)
with open(OUT + "/coverage_affected_parcels.tsv", "w") as f:
    w = csv.writer(f, delimiter="\t", lineterminator="\n")
    w.writerow(["run", "coverage_rule", "subject", "parcel_index", "matrix_position", "parcel_name",
                "network", "hemisphere", "parcel_set", "coverage"])
    w.writerows(parc_rows)

print("\n== COVERAGE RULES")
print("run | rule | DMN_all | FPN_all | DMN_kept min-max | FPN_kept min-max | excl A | excl B")
for r in summary_rows:
    print(r[0], r[1], r[2], r[3], "%d-%d" % (r[4], r[5]), "%d-%d" % (r[6], r[7]), r[8], r[9])
