import os, subprocess

os.makedirs("docking_results", exist_ok=True)

targets = [
    ("CASP6", "3OD5.pdb", "3OD5_clean.pdb", "ligand"),
    ("NSUN6", "5WY2.pdb", "5WY2_clean.pdb", "ligand"),
    ("ZAK",   "3ZFP.pdb", "3ZFP_clean.pdb", "ligand"),
    ("SOX9",  "4EUW_clean.pdb", "4EUW_clean.pdb", "blind"),
]

ignore = {"HOH","SO4","PO4","GOL","EDO","PEG","DMS","ACT","CL","NA","MG","ZN","CA","K"}

def get_pts(fn, het):
    pts = []
    for line in open(fn):
        rec, res = line[:6].strip(), line[17:20].strip()
        if (het and rec == "HETATM" and res not in ignore) or (not het and rec == "ATOM"):
            pts.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    return pts

for name, pdb, clean, mode in targets:
    pts = get_pts(pdb if mode == "ligand" else clean, mode == "ligand")
    xs, ys, zs = zip(*pts)
    if mode == "ligand":
        cx, cy, cz = sum(xs)/len(xs), sum(ys)/len(ys), sum(zs)/len(zs)
        sx, sy, sz = 22.0, 22.0, 22.0
    else:
        cx, cy, cz = (min(xs)+max(xs))/2, (min(ys)+max(ys))/2, (min(zs)+max(zs))/2
        sx, sy, sz = (max(xs)-min(xs))+10.0, (max(ys)-min(ys))+10.0, (max(zs)-min(zs))+10.0

    cmd = [
        "vina",
        "--receptor", f"pdbqt_files/{name}_receptor.pdbqt",
        "--ligand", f"pdbqt_files/{name}_ligand.pdbqt",
        "--center_x", f"{cx:.2f}", "--center_y", f"{cy:.2f}", "--center_z", f"{cz:.2f}",
        "--size_x", f"{sx:.2f}", "--size_y", f"{sy:.2f}", "--size_z", f"{sz:.2f}",
        "--exhaustiveness", "16",
        "--out", f"docking_results/{name}_docked.pdbqt"
    ]
    print(f"Running {name} -> center=({cx:.1f}, {cy:.1f}, {cz:.1f}) box=({sx:.1f}, {sy:.1f}, {sz:.1f})")
    log_path = f"docking_results/{name}_log.txt"
    with open(log_path, "w") as lf:
        subprocess.run(cmd, stdout=lf, stderr=subprocess.STDOUT)
    for line in open(log_path):
        parts = line.split()
        if len(parts) >= 2 and parts[0] == "1":
            print(f"  -> {name} Top Affinity: {parts[1]} kcal/mol")
            break
