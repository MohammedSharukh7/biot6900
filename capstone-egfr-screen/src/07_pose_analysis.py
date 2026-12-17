"""
Pose validation and contact analysis for the Boltz-2 EGFR study.

1. Superposes each predicted erlotinib complex onto the 1M17 crystal structure
   using receptor CA atoms, then measures ligand heavy-atom RMSD.
2. Extracts the binding-site residue contacts for every compound.
3. Reports which native (crystallographic) contacts each prediction recovers.

Requires: pip install biopython numpy
Paths are resolved relative to the repository root, so this
runs from anywhere.

Outputs: data/pose_rmsd.csv, data/contacts.csv, data/contact_matrix.csv
"""

import csv
import glob
import os
import re
import warnings

import numpy as np
from Bio.PDB import MMCIFParser, PDBParser, Superimposer
from Bio.PDB.PDBExceptions import PDBConstructionWarning

warnings.simplefilter("ignore", PDBConstructionWarning)

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CRYSTAL = os.path.join(HERE, "data", "1M17.pdb")
RESULTS = os.path.join(HERE, "results")
DATA = os.path.join(HERE, "data")
CONTACT_CUTOFF = 5.0          # angstrom, heavy atom
OFFSET = 0                    # set below once numbering is checked

ACTIVES = ["erlotinib", "vandetanib", "maraviroc"]


# ---------- loading -------------------------------------------------------

def load_crystal(path=CRYSTAL):
    """Return (receptor residues dict, ligand atom coords, ligand resname)."""
    st = PDBParser(QUIET=True).get_structure("xtal", path)
    model = st[0]

    receptor, ligand_atoms, lig_name = {}, [], None
    for chain in model:
        for res in chain:
            het = res.id[0]
            if het == " ":                       # standard amino acid
                receptor[res.id[1]] = res
            elif res.get_resname() not in ("HOH", "WAT"):
                # take the largest non-water heteroatom group as the ligand
                atoms = [a for a in res if a.element != "H"]
                if len(atoms) > len(ligand_atoms):
                    ligand_atoms = atoms
                    lig_name = res.get_resname()
    return receptor, ligand_atoms, lig_name


def load_prediction(cif_path):
    """Return (receptor residues dict, ligand heavy atoms) from a Boltz CIF."""
    st = MMCIFParser(QUIET=True).get_structure("pred", cif_path)
    model = st[0]

    receptor, ligand_atoms = {}, []
    for chain in model:
        for res in chain:
            if res.id[0] == " " and res.get_resname() not in ("HOH", "WAT"):
                receptor[res.id[1]] = res
            else:
                ligand_atoms.extend([a for a in res if a.element != "H"])
    # Boltz writes the ligand as a HETATM-like entity; if the above caught
    # nothing, fall back to the shortest chain
    if not ligand_atoms:
        chains = sorted(model, key=lambda c: len(list(c)))
        ligand_atoms = [a for r in chains[0] for a in r if a.element != "H"]
        for r in chains[0]:
            receptor.pop(r.id[1], None)
    return receptor, ligand_atoms


# ---------- superposition and RMSD ---------------------------------------

def ca_pairs(pred_res, xtal_res, offset):
    """Matched CA atoms between prediction and crystal."""
    fixed, moving = [], []
    for pnum, pres in pred_res.items():
        xnum = pnum + offset
        xres = xtal_res.get(xnum)
        if xres is None:
            continue
        if "CA" not in pres or "CA" not in xres:
            continue
        if pres.get_resname() != xres.get_resname():
            continue                              # sequence mismatch guard
        moving.append(pres["CA"])
        fixed.append(xres["CA"])
    return fixed, moving


def ligand_rmsd(pred_lig, xtal_lig, rot, tran):
    """Symmetry-naive heavy-atom RMSD after applying the receptor transform."""
    p = np.array([a.coord for a in pred_lig]) @ rot + tran
    x = np.array([a.coord for a in xtal_lig])
    if len(p) != len(x):
        return None, len(p), len(x)
    # greedy nearest-neighbour matching (no atom correspondence in CIF vs PDB)
    d = np.linalg.norm(p[:, None, :] - x[None, :, :], axis=-1)
    used, total = set(), 0.0
    for i in np.argsort(d.min(axis=1)):
        j = min((jj for jj in range(len(x)) if jj not in used),
                key=lambda jj: d[i, jj])
        used.add(j)
        total += d[i, j] ** 2
    return float(np.sqrt(total / len(p))), len(p), len(x)


# ---------- contacts ------------------------------------------------------

def contacts(receptor, ligand_atoms, cutoff=CONTACT_CUTOFF):
    lig = np.array([a.coord for a in ligand_atoms])
    hits = set()
    for num, res in receptor.items():
        rc = np.array([a.coord for a in res if a.element != "H"])
        if rc.size == 0:
            continue
        if np.min(np.linalg.norm(rc[:, None, :] - lig[None, :, :], axis=-1)) <= cutoff:
            hits.add((num, res.get_resname()))
    return hits


# ---------- main ----------------------------------------------------------

def main():
    if not os.path.exists(CRYSTAL):
        print(f"{CRYSTAL} not found -- download it first.")
        return

    xtal_res, xtal_lig, lig_name = load_crystal()
    xnums = sorted(xtal_res)
    print(f"Crystal {CRYSTAL}: residues {xnums[0]}-{xnums[-1]} "
          f"({len(xtal_res)}), ligand {lig_name} with {len(xtal_lig)} heavy atoms")

    native = contacts(xtal_res, xtal_lig)
    print(f"Native contacts ({CONTACT_CUTOFF} A): "
          + ", ".join(f"{n}{r}" for n, r in sorted(native)))

    # work out the numbering offset from the first prediction
    probe = sorted(glob.glob(os.path.join(RESULTS, "erlotinib_seed1", "**", "*_model_0.cif"),
                             recursive=True))
    if not probe:
        print("no erlotinib model found.\n"
              "\nThis step needs the predicted structure files (*_model_0.cif),\n"
              "which are not committed: they are ~3 MB each and would make the\n"
              "repository impractically large. results/ holds the affinity and\n"
              "confidence JSON for every run, which is what steps 06 and 08-13\n"
              "need.\n"
              "\nTo reproduce this step, re-run src/04_run_predictions.py to\n"
              "regenerate the structures, then run this script again. The\n"
              "derived tables it would produce are already in data/:\n"
              "  pose_rmsd.csv  contacts.csv  contact_matrix.csv")
        return
    pred_res, _ = load_prediction(probe[0])
    pnums = sorted(pred_res)
    print(f"Prediction: residues {pnums[0]}-{pnums[-1]} ({len(pred_res)})")

    best_off, best_n = 0, -1
    for off in range(-50, 800):
        f, m = ca_pairs(pred_res, xtal_res, off)
        if len(f) > best_n:
            best_n, best_off = len(f), off
    print(f"Best numbering offset: {best_off:+d} "
          f"({best_n} matched CA atoms)\n")

    # ---- RMSD for every erlotinib model ----
    rmsd_rows = []
    for d in sorted(sorted(glob.glob(os.path.join(RESULTS, "erlotinib_seed*")))):
        seed = int(re.search(r"seed(\d+)", d).group(1))
        for cif in sorted(glob.glob(f"{d}/**/*_model_*.cif", recursive=True)):
            midx = int(re.search(r"model_(\d+)", cif).group(1))
            pr, pl = load_prediction(cif)
            fixed, moving = ca_pairs(pr, xtal_res, best_off)
            if len(fixed) < 50:
                continue
            sup = Superimposer()
            sup.set_atoms(fixed, moving)
            rms, npred, nxtal = ligand_rmsd(pl, xtal_lig, sup.rotran[0],
                                            sup.rotran[1])
            rec = contacts(pr, pl)
            rec_shift = {(n + best_off, r) for n, r in rec}
            recovered = len(rec_shift & native)
            rmsd_rows.append({
                "seed": seed, "model": midx,
                "receptor_ca_rmsd": round(sup.rms, 3),
                "ligand_rmsd": round(rms, 3) if rms else "",
                "pred_lig_atoms": npred, "xtal_lig_atoms": nxtal,
                "native_contacts_recovered": recovered,
                "native_contacts_total": len(native),
                "fnat": round(recovered / len(native), 3) if native else "",
            })

    if rmsd_rows:
        with open(os.path.join(DATA, "pose_rmsd.csv"), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rmsd_rows[0].keys()))
            w.writeheader(); w.writerows(rmsd_rows)

        good = [r["ligand_rmsd"] for r in rmsd_rows if r["ligand_rmsd"] != ""]
        print(f"Erlotinib pose vs {CRYSTAL}, {len(rmsd_rows)} models:")
        if good:
            print(f"  ligand RMSD  mean {np.mean(good):.2f} A, "
                  f"min {min(good):.2f}, max {max(good):.2f}")
            print(f"  under 2.0 A: {sum(1 for g in good if g < 2.0)}/{len(good)}")
        fn = [r["fnat"] for r in rmsd_rows if r["fnat"] != ""]
        if fn:
            print(f"  fnat         mean {np.mean(fn):.2f}")
        print(f"  receptor CA  mean {np.mean([r['receptor_ca_rmsd'] for r in rmsd_rows]):.2f} A")

    # ---- contacts for every compound, model 0 of seed 1 ----
    crows, allres = [], set()
    for d in sorted(glob.glob(os.path.join(RESULTS, "*_seed1"))):
        cmpd = os.path.basename(d)[:-len("_seed1")]
        cifs = sorted(glob.glob(f"{d}/**/*_model_0.cif", recursive=True))
        if not cifs:
            continue
        pr, pl = load_prediction(cifs[0])
        c = {(n + best_off, r) for n, r in contacts(pr, pl)}
        allres |= c
        crows.append({"compound": cmpd,
                      "n_contacts": len(c),
                      "native_overlap": len(c & native),
                      "residues": " ".join(f"{n}{r}" for n, r in sorted(c))})

    if crows:
        with open(os.path.join(DATA, "contacts.csv"), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(crows[0].keys()))
            w.writeheader(); w.writerows(crows)

        cols = sorted(allres)
        with open(os.path.join(DATA, "contact_matrix.csv"), "w", newline="") as f:
            w = csv.writer(f)
            w.writerow(["compound"] + [f"{n}{r}" for n, r in cols])
            for row in crows:
                present = set(row["residues"].split())
                w.writerow([row["compound"]]
                           + [1 if f"{n}{r}" in present else 0 for n, r in cols])

        print("\nContacts per compound (model 0, seed 1):")
        for r in crows:
            print(f"  {r['compound']:<16} {r['n_contacts']:>3} contacts, "
                  f"{r['native_overlap']:>2} overlap with native site")

    print("\nWrote data/pose_rmsd.csv, data/contacts.csv, data/contact_matrix.csv")


if __name__ == "__main__":
    main()
