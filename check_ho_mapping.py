import re, numpy as np, nibabel as nib
HO = "/nas/longleaf/rhel9/apps/fsl/6.0.7/fsl/data/atlases/HarvardOxford/HarvardOxford-cort-maxprob-thr25-1mm.nii.gz"
XML = "/nas/longleaf/rhel9/apps/fsl/6.0.7/fsl/data/atlases/HarvardOxford-Cortical.xml"
img = nib.load(HO); d = np.asanyarray(img.dataobj).astype(int)
names = {int(i): n.strip() for i, n in re.findall(r'<label index="(\d+)"[^>]*>([^<]*)</label>', open(XML, encoding="utf-8", errors="replace").read())}
print("xml index range:", min(names), max(names), "| image values:", int(d.min()), int(d.max()))
for v in [1, 2, 3, 48]:
    ijk = np.argwhere(d == v); mni = nib.affines.apply_affine(img.affine, ijk).mean(0)
    print("image value %2d: centroid y=%6.1f z=%6.1f | xml name at same number: %-45s | xml name at number-1: %s" % (
        v, mni[1], mni[2], names.get(v, "-"), names.get(v - 1, "-")))
for lab in ["Frontal Pole", "Occipital Pole", "Insular Cortex"]:
    k = [i for i, n in names.items() if n == lab][0]
    for v in (k, k + 1):
        ijk = np.argwhere(d == v)
        if len(ijk):
            mni = nib.affines.apply_affine(img.affine, ijk).mean(0)
            print("%-16s xml index %d -> image value %d centroid y=%.1f z=%.1f" % (lab, k, v, mni[1], mni[2]))
