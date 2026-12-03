import csv, numpy as np
ROOT = "/hickory/users/l/u/luabm/derivatives"
BASE = "sub-%s_task-rest_run-01_space-MNI152NLin2009cAsym_seg-Gordon333Ext"
roi = sorted(csv.DictReader(open(ROOT + "/roi_definition/rois_DMN_FPN.tsv"), delimiter="\t"), key=lambda r: int(r["matrix_position"]))
names = [r["parcel_name"] for r in roi]
s = "2975"; run = "xcpd_36P_mincov0p20"
d = "%s/%s/xcp_d/sub-%s/func/%s" % (ROOT, run, s, BASE % s)
tsr = list(csv.reader(open(d + "_stat-mean_timeseries.tsv"), delimiter="\t"))
hdr = tsr[0][1:] if tsr[0][0] in ("", "Node") else tsr[0]
ts = np.array([[float(x) if x != "n/a" else np.nan for x in r] for r in tsr[1:]])
print("timeseries shape", ts.shape, "header cols", len(hdr))
out = [int(r[0]) for r in list(csv.reader(open(d.rsplit("/",1)[0] + "/sub-%s_task-rest_run-01_outliers.tsv" % s), delimiter="\t"))[1:]]
out = np.array(out)
print("outlier rows", len(out), "censored", int(out.sum()))
rel = list(csv.reader(open(d + "_stat-pearsoncorrelation_relmat.tsv"), delimiter="\t"))
rn = rel[0][1:]
Rx = np.array([[float(x) if x not in ("n/a",) else np.nan for x in r[1:]] for r in rel[1:]])
idx = [hdr.index(n) for n in names]
X = ts[:, idx]
Xr = np.array([[float(rel[1+i][1+rn.index(n)]) if rel[1+i][1+rn.index(n)] != "n/a" else np.nan for n in names] for i in range(0,1)])
pos = [rn.index(n) for n in names]
Rxs = Rx[np.ix_(pos, pos)]
def cmp(label, Y):
    C = np.corrcoef(Y, rowvar=False)
    m = np.nanmax(np.abs(C - Rxs)); med = np.nanmedian(np.abs(C - Rxs))
    print("%-45s max|diff| %.4f  median|diff| %.4f  corr(ref=%s)" % (label, m, med, "n/a"))
cmp("all timepoints", X)
keep = out == 0
cmp("non-censored timepoints only", X[keep])
cmp("first 10 parcels check (all tp)", X)
# check whether XCP-D r is consistent with a different parcel set: correlation of all-385 mean ts
allc = np.corrcoef(ts[:, :385], rowvar=False) if ts.shape[1] >= 385 else None
print("ts columns", ts.shape[1])
# values of XCP-D matrix for a few pairs vs my full-timepoint and censored-only values
a, b = 0, 40
print("pair", names[a], names[b], "XCP-D", Rxs[a,b], "all-tp", np.corrcoef(X[:,a], X[:,b])[0,1], "censored-removed", np.corrcoef(X[keep,a], X[keep,b])[0,1])
