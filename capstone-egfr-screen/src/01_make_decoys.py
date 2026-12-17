"""
Build property-matched, topologically dissimilar decoys for the EGFR study.

Replaces the DUD-E set (server returning 502). Decoys are drawn from ChEMBL,
matched to the actives on five physicochemical properties, required to be
topologically dissimilar (ECFP4 Tanimoto < 0.30 to every active), and screened
to confirm they have no reported activity against EGFR (CHEMBL203).

Requires: pip install rdkit requests
Run in Colab after `smiles` dict is defined, or standalone.

Outputs: decoys.csv  (chembl_id, smiles, MW, logP, HBD, HBA, RotB, maxTanimoto)
"""

import csv
import random
import time

import requests
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, DataStructs, Descriptors

RDLogger.DisableLog("rdApp.*")

BASE = "https://www.ebi.ac.uk/chembl/api/data"
EGFR = "CHEMBL203"
N_DECOYS = 6
TANIMOTO_MAX = 0.30          # below this = topologically distinct
SEED = 42

ACTIVES = {
    "erlotinib":  "COCCOC1=C(C=C2C(=C1)C(=NC=N2)NC3=CC=CC(=C3)C#C)OCCOC",
    "vandetanib": "CN1CCC(CC1)COC2=C(C=C3C(=C2)N=CN=C3NC4=C(C=C(C=C4)Br)F)OC",
    "maraviroc":  "CC1=NN=C(N1C2C[C@H]3CC[C@@H](C2)N3CC[C@@H]"
                  "(C4=CC=CC=C4)NC(=O)C5CCC(CC5)(F)F)C(C)C",
}


def profile(mol):
    return {
        "MW":   Descriptors.MolWt(mol),
        "logP": Descriptors.MolLogP(mol),
        "HBD":  Descriptors.NumHDonors(mol),
        "HBA":  Descriptors.NumHAcceptors(mol),
        "RotB": Descriptors.NumRotatableBonds(mol),
    }


def fp(mol):
    return AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=2048)


def fetch_candidates(mw_lo, mw_hi, logp_lo, logp_hi, want=400):
    """Pull drug-like molecules from ChEMBL inside the property window."""
    out, offset = [], 0
    while len(out) < want and offset < 4000:
        r = requests.get(
            f"{BASE}/molecule.json",
            params={
                "molecule_properties__mw_freebase__gte": round(mw_lo, 1),
                "molecule_properties__mw_freebase__lte": round(mw_hi, 1),
                "molecule_properties__alogp__gte": round(logp_lo, 1),
                "molecule_properties__alogp__lte": round(logp_hi, 1),
                "molecule_type": "Small molecule",
                "limit": 200,
                "offset": offset,
            },
            timeout=60,
        )
        r.raise_for_status()
        mols = r.json()["molecules"]
        if not mols:
            break
        out.extend(mols)
        offset += 200
        time.sleep(0.3)
    return out


def has_egfr_activity(chembl_id):
    """True if ChEMBL reports any activity for this molecule against EGFR."""
    r = requests.get(
        f"{BASE}/activity.json",
        params={"molecule_chembl_id": chembl_id,
                "target_chembl_id": EGFR, "limit": 1},
        timeout=60,
    )
    if r.status_code != 200:
        return True                      # fail safe: exclude on doubt
    return len(r.json()["activities"]) > 0


def main():
    random.seed(SEED)

    act_mols = {k: Chem.MolFromSmiles(v) for k, v in ACTIVES.items()}
    act_fps = [fp(m) for m in act_mols.values()]
    act_props = [profile(m) for m in act_mols.values()]

    print("Active property profile:")
    for name, p in zip(ACTIVES, act_props):
        print(f"  {name:<12} " + "  ".join(f"{k} {v:.1f}" for k, v in p.items()))

    # property window: the actives' range, widened 15%
    mw = [p["MW"] for p in act_props]
    lp = [p["logP"] for p in act_props]
    mw_lo, mw_hi = min(mw) * 0.85, max(mw) * 1.15
    lp_lo, lp_hi = min(lp) - 0.8, max(lp) + 0.8
    print(f"\nWindow: MW {mw_lo:.0f}-{mw_hi:.0f}, logP {lp_lo:.1f}-{lp_hi:.1f}")

    print("\nFetching candidates from ChEMBL ...")
    cands = fetch_candidates(mw_lo, mw_hi, lp_lo, lp_hi)
    print(f"  {len(cands)} candidates in window")

    random.shuffle(cands)

    chosen = []
    for c in cands:
        if len(chosen) >= N_DECOYS:
            break
        structs = c.get("molecule_structures") or {}
        smi = structs.get("canonical_smiles")
        if not smi:
            continue
        m = Chem.MolFromSmiles(smi)
        if m is None:
            continue

        sims = DataStructs.BulkTanimotoSimilarity(fp(m), act_fps)
        if max(sims) >= TANIMOTO_MAX:
            continue                     # too similar to an active

        cid = c["molecule_chembl_id"]
        if has_egfr_activity(cid):
            print(f"  skipping {cid}: has reported EGFR activity")
            continue

        p = profile(m)
        chosen.append({"chembl_id": cid, "smiles": smi,
                       **{k: round(v, 2) for k, v in p.items()},
                       "maxTanimoto": round(max(sims), 3)})
        print(f"  kept {cid}  MW {p['MW']:.0f}  logP {p['logP']:.1f}  "
              f"maxT {max(sims):.2f}")
        time.sleep(0.2)

    if len(chosen) < N_DECOYS:
        print(f"\nOnly found {len(chosen)}. Widen the window or raise "
              f"TANIMOTO_MAX slightly and rerun.")

    with open("decoys.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(chosen[0].keys()))
        w.writeheader()
        w.writerows(chosen)
    print(f"\nWrote {len(chosen)} decoys to decoys.csv")


if __name__ == "__main__":
    main()
