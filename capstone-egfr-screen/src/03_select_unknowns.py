"""
Select approved drugs with no reported EGFR activity, stratified by
chemical similarity to the known binders.

The design question: on compounds where no measured answer exists, does
the predicted affinity track similarity to known binders? If it does,
the model is reading chemotype rather than evaluating the complex - the
same conclusion the decoys and the matched pair support, now tested on
genuine unknowns.

Filtering to kinase-like compounds would guarantee high scores and prove
nothing. Stratifying across the similarity range is what makes the
result interpretable.

Bands (ECFP4 Tanimoto to the nearest known EGFR binder):
    HIGH    >= 0.30   looks like a kinase inhibitor
    MEDIUM  0.15-0.30 some shared features
    LOW     < 0.15    chemically unrelated

Gates applied to every candidate, as for the measured compounds:
    no covalent warhead, no PAINS alert, property window, parseable.

Usage, from the project directory:
    exec(open("select_stratified_unknowns.py").read())
    cands = collect()          # fetch approved drugs, ~3 min
    chosen = stratify(cands)   # pick n per band
    write_inputs(chosen)       # YAML for each
    run(chosen)                # predictions
"""

import os
import subprocess
import time

import requests
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import Descriptors, FilterCatalog, rdFingerprintGenerator
from rdkit.Chem.FilterCatalog import FilterCatalogParams

RDLogger.DisableLog("rdApp.*")

BOLTZ = "/content/boltzenv/bin/boltz"
CACHE = "/content/drive/MyDrive/boltz_egfr/boltz_cache"

EGFR_SEQ = (
    "FKKIKVLGSGAFGTVYKGLWIPEGEKVKIPVAIKELREATSPKANKEILDEAYVMASVDNPHVCRLLG"
    "ICLTSTVQLITQLMPFGCLLDYVREHKDNIGSQYLLNWCVQIAKGMNYLEDRRLVHRDLAARNVLVKT"
    "PQHVKITDFGLAKLLGAEEKEYHAEGGKVPIKWMALESILHRIYTHQSDVWSYGVTVWELMTFGSKPY"
    "DGIPASEISSILEKGERLPQPPICTIDVYMIMVKCWMIDADSRPKFRELIIEFSKMARDPQRYL")

TEMPLATE = """sequences:
  - protein:
      id: A
      sequence: {seq}
  - ligand:
      id: B
      smiles: "{smi}"

properties:
  - affinity:
      binder: B
"""

# the five compounds with measured EGFR potency
KNOWN_BINDERS = {
    "erlotinib": "COCCOC1=C(C=C2C(=C1)C(=NC=N2)NC3=CC=CC(=C3)C#C)OCCOC",
    "vandetanib":
        "CN1CCC(CC1)COC2=C(C=C3C(=C2)N=CN=C3NC4=C(C=C(C=C4)Br)F)OC",
    "CHEMBL53428": "CN(C)c1cc2ncnc(Nc3cccc(Br)c3)c2cn1",
    "CHEMBL188762": "CCC(=O)Nc1ccc2ncnc(Nc3cccc(Br)c3)c2c1",
    "CHEMBL190651": "COCC(=O)Nc1ccc2ncnc(Nc3cc(Cl)c(Cl)cc3F)c2c1",
}

WARHEADS = {
    "acrylamide": "C=CC(=O)N",
    "chloroacetamide": "ClCC(=O)N",
    "vinyl sulfone": "C=CS(=O)(=O)",
    "propiolamide": "C#CC(=O)N",
}

MW_LO, MW_HI = 334, 591
LP_LO, LP_HI = 2.6, 6.8

BANDS = [("HIGH", 0.30, 1.01), ("MEDIUM", 0.15, 0.30), ("LOW", 0.0, 0.15)]

_params = FilterCatalogParams()
_params.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)
CATALOG = FilterCatalog.FilterCatalog(_params)
GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
WPATT = {k: Chem.MolFromSmarts(v) for k, v in WARHEADS.items()}

_known_fps = []
for _n, _s in KNOWN_BINDERS.items():
    _known_fps.append((_n, GEN.GetFingerprint(Chem.MolFromSmiles(_s))))


def nearest_binder(m):
    """Highest ECFP4 Tanimoto to any known binder, and which one."""
    fp = GEN.GetFingerprint(m)
    best, who = 0.0, None
    for name, kfp in _known_fps:
        t = DataStructs.TanimotoSimilarity(fp, kfp)
        if t > best:
            best, who = t, name
    return best, who


def gates(m):
    """Same screen used for the measured compounds."""
    for name, patt in WPATT.items():
        if patt is not None and m.HasSubstructMatch(patt):
            return f"covalent warhead ({name})"
    if CATALOG.HasMatch(m):
        return "PAINS: " + CATALOG.GetFirstMatch(m).GetDescription()
    mw, lp = Descriptors.MolWt(m), Descriptors.MolLogP(m)
    if not (MW_LO <= mw <= MW_HI):
        return f"MW {mw:.0f} outside window"
    if not (LP_LO <= lp <= LP_HI):
        return f"logP {lp:.1f} outside window"
    return None


def has_egfr_record(cid, tries=2):
    """True if ChEMBL reports any EGFR activity for this compound."""
    for _ in range(tries):
        try:
            r = requests.get(
                "https://www.ebi.ac.uk/chembl/api/data/activity.json",
                params={"molecule_chembl_id": cid,
                        "target_chembl_id": "CHEMBL203", "limit": 1},
                timeout=45)
            if r.status_code == 200:
                return len(r.json()["activities"]) > 0
        except requests.RequestException:
            pass
        time.sleep(2)
    return True          # unreachable -> assume it has one, be conservative


def collect(pages=4, per_page=1000):
    """Fetch approved drugs in the property window and score similarity."""
    out, seen = [], set()
    for page in range(pages):
        try:
            r = requests.get(
                "https://www.ebi.ac.uk/chembl/api/data/molecule.json",
                params={"max_phase": 4, "limit": per_page,
                        "offset": page * per_page,
                        "molecule_properties__full_mwt__gte": MW_LO,
                        "molecule_properties__full_mwt__lte": MW_HI,
                        "molecule_properties__alogp__gte": LP_LO,
                        "molecule_properties__alogp__lte": LP_HI},
                timeout=120)
        except requests.RequestException as exc:
            print("fetch failed:", exc)
            break
        if r.status_code != 200:
            print("stopped at page", page, "HTTP", r.status_code)
            break
        mols = r.json().get("molecules", [])
        if not mols:
            break
        for mol in mols:
            cid = mol["molecule_chembl_id"]
            if cid in seen:
                continue
            seen.add(cid)
            smi = (mol.get("molecule_structures") or {}).get(
                "canonical_smiles")
            if not smi:
                continue
            m = Chem.MolFromSmiles(smi)
            if m is None:
                continue
            why = gates(m)
            if why:
                continue
            t, who = nearest_binder(m)
            out.append({"cid": cid,
                        "name": (mol.get("pref_name") or cid),
                        "smiles": smi, "tanimoto": t, "nearest": who,
                        "mw": Descriptors.MolWt(m),
                        "logp": Descriptors.MolLogP(m)})
        print(f"  page {page + 1}: {len(out)} passed so far", flush=True)
        time.sleep(0.5)

    out.sort(key=lambda d: -d["tanimoto"])
    print(f"\n{len(out)} approved drugs passed the gates")
    for label, lo, hi in BANDS:
        n = sum(1 for d in out if lo <= d["tanimoto"] < hi)
        print(f"  {label:<7} Tanimoto {lo:.2f}-{hi:.2f}: {n}")
    return out


def stratify(candidates, per_band=2, check_egfr=True):
    """Take the top of each similarity band, confirming no EGFR record."""
    chosen = []
    for label, lo, hi in BANDS:
        band = [d for d in candidates if lo <= d["tanimoto"] < hi]
        picked = 0
        print(f"\n{label} band ({len(band)} candidates)")
        for d in band:
            if picked >= per_band:
                break
            if check_egfr and has_egfr_record(d["cid"]):
                print(f"  skip {d['name'][:26]:<28} has an EGFR record")
                continue
            d["band"] = label
            chosen.append(d)
            picked += 1
            print(f"  {d['name'][:26]:<28} T {d['tanimoto']:.3f} "
                  f"to {d['nearest']}   MW {d['mw']:.0f}  "
                  f"logP {d['logp']:.1f}")
            time.sleep(0.4)
    print(f"\n{len(chosen)} compounds chosen across {len(BANDS)} bands")
    return chosen


def write_inputs(chosen):
    os.makedirs("inputs", exist_ok=True)
    for d in chosen:
        with open(f"inputs/{d['cid']}.yaml", "w") as f:
            f.write(TEMPLATE.format(seq=EGFR_SEQ, smi=d["smiles"]))
        print(f"wrote inputs/{d['cid']}.yaml   {d['name'][:30]}")
    print(f"\n{len(chosen)} x 3 seeds = {len(chosen) * 3} runs")


def run(chosen, seeds=(1, 2, 3)):
    for d in chosen:
        for seed in seeds:
            out = f"results/{d['cid']}_seed{seed}"
            if os.path.exists(out):
                print(f"skip {d['cid']} seed {seed}")
                continue
            print(f"--- {d['cid']} ({d['name'][:24]}) seed {seed}", flush=True)
            subprocess.run([BOLTZ, "predict", f"inputs/{d['cid']}.yaml",
                            "--use_msa_server", "--diffusion_samples", "10",
                            "--sampling_steps", "250", "--seed", str(seed),
                            "--cache", CACHE, "--out_dir", out], check=False)
    print("\nbatch complete")


def summarise(chosen):
    """Does predicted affinity track similarity to known binders?"""
    import glob
    import json
    import statistics

    print(f"\n{'compound':<26}{'band':<8}{'Tanimoto':>9}"
          f"{'predicted':>11}{'P(bind)':>10}")
    print("-" * 64)
    pts = []
    for d in sorted(chosen, key=lambda x: -x["tanimoto"]):
        vals, probs = [], []
        for p in sorted(glob.glob(f"results/{d['cid']}_seed*")):
            af = glob.glob(f"{p}/**/affinity_*.json", recursive=True)
            if not af:
                continue
            a = json.load(open(af[0]))
            vals.append(6 - a["affinity_pred_value"])
            probs.append(a["affinity_probability_binary"])
        if not vals:
            print(f"{d['name'][:24]:<26}{d['band']:<8}"
                  f"{d['tanimoto']:>9.3f}{'no result':>11}")
            continue
        pred = statistics.mean(vals)
        pts.append((d["tanimoto"], pred))
        print(f"{d['name'][:24]:<26}{d['band']:<8}{d['tanimoto']:>9.3f}"
              f"{pred:>11.2f}{statistics.mean(probs):>10.3f}")

    print("\nreference:")
    print(f"{'erlotinib':<26}{'-':<8}{1.000:>9.3f}{6.46:>11.2f}{0.527:>10.3f}")
    print(f"{'decoy mean':<26}{'-':<8}{0.157:>9.3f}{4.87:>11.2f}{0.154:>10.3f}")

    if len(pts) >= 3:
        xs = [p[0] for p in pts]
        ys = [p[1] for p in pts]
        mx, my = statistics.mean(xs), statistics.mean(ys)
        sxy = sum((a - mx) * (b - my) for a, b in zip(xs, ys))
        sxx = sum((a - mx) ** 2 for a in xs)
        syy = sum((b - my) ** 2 for b in ys)
        if sxx > 0 and syy > 0:
            print(f"\npredicted affinity vs similarity: "
                  f"slope {sxy / sxx:+.2f}, r {sxy / (sxx * syy) ** 0.5:+.3f}")
            print("A positive slope means the model is reading chemotype "
                  "on compounds\nwhere no measured answer exists.")


if __name__ == "__main__":
    print(__doc__)
