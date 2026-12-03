import csv, os, glob
ROOT = "/hickory/users/l/u/luabm/derivatives"
BASE = "sub-%s_task-rest_run-01_space-MNI152NLin2009cAsym_seg-Gordon333Ext"
subjects = sorted(os.path.basename(d)[4:] for d in glob.glob(ROOT + "/xcpd_36P_mincov0p20/xcp_d/sub-*"))
def load(run, s, kind):
    p = "%s/%s/xcp_d/sub-%s/func/%s" % (ROOT, run, s, BASE % s + ("_stat-pearsoncorrelation_relmat.tsv" if kind == "rel" else "_stat-coverage_bold.tsv"))
    rr = list(csv.reader(open(p), delimiter="\t"))
    if kind == "cov":
        return {r[0]: float(r[1]) for r in rr[1:]}
    names = rr[0][1:]
    return names, [[x for x in r[1:]] for r in rr[1:]], [r[0] for r in rr[1:]]
for run_new, run_old in [("xcpd_36P_mincov0p20", "xcpd_36P"), ("xcpd_acompcor_mincov0p20", "xcpd_acompcor")]:
    mx = 0.0; n = 0; over = 0; nan_mis = 0; worst = None
    per_subj_max = {}
    for s in subjects:
        cn = load(run_new, s, "cov"); co = load(run_old, s, "cov")
        names, Rn, _ = load(run_new, s, "rel"); _, Ro, _ = load(run_old, s, "rel")
        keep = [i for i, p in enumerate(names) if cn[p] >= 0.35 and co[p] >= 0.35]
        m = 0.0
        for i in keep:
            for j in keep:
                a, b = Rn[i][j], Ro[i][j]
                if a in ("n/a", "nan") or b in ("n/a", "nan"):
                    if a != b: nan_mis += 1
                    continue
                d = abs(float(a) - float(b)); n += 1
                if d > m: m = d
                if d > 1e-6: over += 1
                if d > mx: mx = d; worst = (s, names[i], names[j], a, b)
        per_subj_max[s] = m
    print("%s vs %s: %d cells, max |diff| = %.3e, cells with |diff| > 1e-6: %d, n/a mismatches: %d" % (run_new, run_old, n, mx, over, nan_mis))
    print("   worst:", worst)
    print("   subjects checked: %d; per-subject max diff range: %.3e to %.3e" % (len(subjects), min(per_subj_max.values()), max(per_subj_max.values())))
