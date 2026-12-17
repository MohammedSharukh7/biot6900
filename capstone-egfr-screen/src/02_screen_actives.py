"""
Fetch SMILES for candidate EGFR compounds and screen them.

Gates, in order:
  1. parseable structure
  2. no covalent warhead (Boltz-2 cannot model bond formation)
  3. no PAINS alert (assay-interference chemotypes)
  4. inside the decoy property window (MW 334-591, logP 2.6-6.8)

Survivors still need a manual scaffold check: you already have two
4-anilinoquinazolines, so prefer different cores.
"""

import time

import requests
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, FilterCatalog
from rdkit.Chem.FilterCatalog import FilterCatalogParams
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")

# --- candidates: (chembl_id, median_pIC50, n_measurements) ---
POTENT = [
    ("CHEMBL607707", 9.36, 21), ("CHEMBL31965", 9.59, 16),
    ("CHEMBL328216", 9.92, 6), ("CHEMBL53428", 10.04, 5),
    ("CHEMBL54400", 9.89, 5), ("CHEMBL188762", 9.37, 5),
    ("CHEMBL93032", 9.77, 4), ("CHEMBL443523", 9.35, 4),
    ("CHEMBL420624", 10.00, 3), ("CHEMBL51853", 9.89, 3),
    ("CHEMBL127086", 9.21, 3),
]
WEAK = [
    ("CHEMBL309598", 5.00, 3), ("CHEMBL190651", 5.00, 3),
    ("CHEMBL324030", 5.06, 3), ("CHEMBL118321", 5.10, 3),
    ("CHEMBL78049", 5.04, 2), ("CHEMBL1095464", 5.04, 2),
    ("CHEMBL2372245", 5.05, 2), ("CHEMBL78224", 5.05, 2),
    ("CHEMBL299194", 5.06, 2), ("CHEMBL309016", 5.10, 2),
    ("CHEMBL1080506", 5.10, 2), ("CHEMBL113902", 5.12, 2),
    ("CHEMBL57300", 5.16, 2), ("CHEMBL122522", 5.17, 2),
]

WARHEADS = {
    "acrylamide": "C=CC(=O)N",
    "chloroacetamide": "ClCC(=O)N",
    "vinyl sulfone": "C=CS(=O)(=O)",
    "propiolamide": "C#CC(=O)N",
}

MW_LO, MW_HI = 334, 591
LP_LO, LP_HI = 2.6, 6.8

# your existing actives, to measure similarity against
KNOWN = {
    "erlotinib": "COCCOC1=C(C=C2C(=C1)C(=NC=N2)NC3=CC=CC(=C3)C#C)OCCOC",
    "vandetanib": "CN1CCC(CC1)COC2=C(C=C3C(=C2)N=CN=C3NC4=C(C=C(C=C4)Br)F)OC",
}

params = FilterCatalogParams()
params.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)
CATALOG = FilterCatalog.FilterCatalog(params)

WARHEAD_PATTERNS = {k: Chem.MolFromSmarts(v) for k, v in WARHEADS.items()}


def fetch(cid, tries=3):
    for attempt in range(tries):
        try:
            r = requests.get(
                f"https://www.ebi.ac.uk/chembl/api/data/molecule/{cid}.json",
                timeout=60)
            if r.status_code == 200:
                return r.json()
        except requests.RequestException:
            pass
        time.sleep(3)
    return None


def scaffold(m):
    try:
        s = MurckoScaffold.GetScaffoldForMol(m)
        return Chem.MolToSmiles(s)
    except Exception:
        return "?"


def screen(m):
    """Return (verdict, detail)."""
    for name, patt in WARHEAD_PATTERNS.items():
        if patt is not None and m.HasSubstructMatch(patt):
            return "REJECT", f"covalent warhead ({name})"
    if CATALOG.HasMatch(m):
        return "REJECT", "PAINS: " + CATALOG.GetFirstMatch(m).GetDescription()
    mw, lp = Descriptors.MolWt(m), Descriptors.MolLogP(m)
    if not (MW_LO <= mw <= MW_HI):
        return "REJECT", f"MW {mw:.0f} outside {MW_LO}-{MW_HI}"
    if not (LP_LO <= lp <= LP_HI):
        return "REJECT", f"logP {lp:.1f} outside {LP_LO}-{LP_HI}"
    return "PASS", f"MW {mw:.0f}, logP {lp:.1f}"


def run(label, candidates):
    print(f"\n{'='*74}\n{label}\n{'='*74}")
    passed = []
    for cid, median, n in candidates:
        data = fetch(cid)
        if data is None:
            print(f"{cid:<15} FETCH FAILED")
            continue
        smi = (data.get("molecule_structures") or {}).get("canonical_smiles")
        if not smi:
            print(f"{cid:<15} no structure on record")
            continue
        m = Chem.MolFromSmiles(smi)
        if m is None:
            print(f"{cid:<15} unparseable SMILES")
            continue
        verdict, detail = screen(m)
        name = data.get("pref_name") or "-"
        print(f"{cid:<15} {verdict:<7} pIC50 {median:5.2f} (n={n:<2}) "
              f"{detail}")
        if verdict == "PASS":
            passed.append((cid, name, smi, median, n, scaffold(m)))
        time.sleep(0.8)
    return passed


def main():
    keep = run("POTENT BAND (pIC50 > 7.5)", POTENT)
    keep += run("WEAK BAND (pIC50 5.0-6.5)", WEAK)

    print(f"\n{'='*74}\nSURVIVORS - pick on scaffold diversity\n{'='*74}")
    groups = {}
    for cid, name, smi, median, n, scaf in keep:
        groups.setdefault(scaf, []).append((cid, name, median, n, smi))

    for i, (scaf, members) in enumerate(groups.items(), 1):
        print(f"\nScaffold group {i}  ({len(members)} compound(s))")
        print(f"  core: {scaf}")
        for cid, name, median, n, smi in members:
            print(f"  {cid:<15} pIC50 {median:5.2f} (n={n:<2}) {name}")
            print(f"      {smi}")

    print(f"\n{len(keep)} passed, in {len(groups)} scaffold groups.")
    print("Pick ONE per group, favouring high n and cores unlike "
          "4-anilinoquinazoline.")


if __name__ == "__main__":
    main()
