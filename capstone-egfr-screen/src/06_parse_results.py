"""
Step 06 - collect every prediction into one table.

Walks results/, reads the affinity and confidence outputs of each run,
and writes two tables:

    data/boltz_summary.csv        one row per compound-seed
    data/boltz_per_compound.csv   means and standard deviations

Affinity convention
-------------------
The model reports affinity on a log scale. Following the published
protocol, the value is read as log10(IC50 in micromolar), so

    pIC50    = 6 - value
    IC50(nM) = 10**value * 1000

Reference potencies are ChEMBL medians over all IC50/Ki/Kd records for
the compound against CHEMBL203 carrying a pChEMBL value; the count
behind each is in MEASURED below.

Usage
-----
    python src/06_parse_results.py
"""

import csv
import glob
import json
import os
import statistics

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RESULTS = os.path.join(HERE, "results")
DATA = os.path.join(HERE, "data")

# compound -> (arm, ChEMBL median pIC50 or None, n measurements)
MEASURED = {
    "CHEMBL53428": ("measured", 10.04, 5),
    "CHEMBL188762": ("measured", 9.37, 5),
    "erlotinib": ("measured", 7.64, 225),
    "vandetanib": ("measured", 7.61, 50),
    "CHEMBL190651": ("measured", 5.00, 3),

    "CHEMBL263079": ("decoy", None, 0),
    "CHEMBL6638": ("decoy", None, 0),
    "CHEMBL6714": ("decoy", None, 0),
    "CHEMBL7019": ("decoy", None, 0),
    "CHEMBL6647": ("decoy", None, 0),

    "maraviroc": ("unknown", None, 0),
    "CHEMBL21869": ("unknown", None, 0),       # dibromsalan
    "CHEMBL2103873": ("unknown", None, 0),     # macitentan
    "CHEMBL916": ("unknown", None, 0),         # tirofiban
    "CHEMBL5189739": ("unknown", None, 0),     # berotralstat

    "erlotinib_vs_CA2": ("control", None, 0),
    "erlotinib_vs_scrambled": ("control", None, 0),
    "vandetanib_vs_CA2": ("control", None, 0),
    "vandetanib_vs_scrambled": ("control", None, 0),
}

FIELDS = ["compound", "arm", "seed", "aff_value", "pIC50_pred", "IC50_nM",
          "binding_prob", "iptm", "plddt", "pIC50_measured", "n_measured"]

ORDER = {"measured": 0, "unknown": 1, "decoy": 2, "control": 3,
         "unlisted": 4}


def split_name(dirname):
    """'erlotinib_vs_CA2_seed2' -> ('erlotinib_vs_CA2', 2)"""
    stem, _, seed = dirname.rpartition("_seed")
    if not stem or not seed.isdigit():
        return None, None
    return stem, int(seed)


def read_run(path):
    """Affinity and confidence numbers for one run, or None if absent."""
    aff = glob.glob(os.path.join(path, "**", "affinity_*.json"),
                    recursive=True)
    if not aff:
        return None
    a = json.load(open(aff[0]))
    value = a.get("affinity_pred_value")
    if value is None:
        return None

    out = {
        "aff_value": round(value, 4),
        "pIC50_pred": round(6 - value, 3),
        "IC50_nM": round(10 ** value * 1000, 1),
        "binding_prob": round(a.get("affinity_probability_binary", 0), 4),
        "iptm": "",
        "plddt": "",
    }

    conf = glob.glob(os.path.join(path, "**", "confidence_*_model_0.json"),
                     recursive=True)
    if conf:
        c = json.load(open(conf[0]))
        if c.get("iptm") is not None:
            out["iptm"] = round(c["iptm"], 4)
        if c.get("complex_plddt") is not None:
            out["plddt"] = round(c["complex_plddt"], 4)
    return out


def collect():
    rows, missing = [], []
    for d in sorted(os.listdir(RESULTS)):
        path = os.path.join(RESULTS, d)
        if not os.path.isdir(path):
            continue
        name, seed = split_name(d)
        if name is None:
            continue
        vals = read_run(path)
        if vals is None:
            missing.append(d)
            continue
        arm, meas, n = MEASURED.get(name, ("unlisted", None, 0))
        rows.append(dict(compound=name, arm=arm, seed=seed,
                         pIC50_measured=meas if meas is not None else "",
                         n_measured=n if n else "", **vals))
    rows.sort(key=lambda r: (ORDER.get(r["arm"], 9),
                             -r["pIC50_pred"], r["seed"]))
    return rows, missing


def summarise(rows):
    by = {}
    for r in rows:
        by.setdefault(r["compound"], []).append(r)

    per = []
    for name, rs in by.items():
        p = [r["pIC50_pred"] for r in rs]
        b = [r["binding_prob"] for r in rs]
        i = [r["iptm"] for r in rs if r["iptm"] != ""]
        arm, meas, n = MEASURED.get(name, ("unlisted", None, 0))
        per.append({
            "compound": name,
            "arm": arm,
            "n_seeds": len(rs),
            "pIC50_pred_mean": round(statistics.mean(p), 3),
            "pIC50_pred_sd": round(statistics.stdev(p), 3) if len(p) > 1
                             else 0.0,
            "binding_prob_mean": round(statistics.mean(b), 4),
            "binding_prob_sd": round(statistics.stdev(b), 4) if len(b) > 1
                               else 0.0,
            "iptm_mean": round(statistics.mean(i), 4) if i else "",
            "pIC50_measured": meas if meas is not None else "",
            "n_measured": n if n else "",
            "error": round(statistics.mean(p) - meas, 3)
                     if meas is not None else "",
        })
    per.sort(key=lambda r: (ORDER.get(r["arm"], 9), -r["pIC50_pred_mean"]))
    return per


def report(per, rows, missing):
    print(f"{len(rows)} runs across {len(per)} compounds\n")
    head = (f"{'compound':<24}{'arm':<10}{'n':>3}{'pred':>8}"
            f"{'meas':>8}{'err':>8}{'P(bind)':>9}")
    print(head)
    print("-" * len(head))
    for r in per:
        meas = r["pIC50_measured"]
        err = r["error"]
        meas_s = f"{meas:.2f}" if meas != "" else "-"
        err_s = f"{err:+.2f}" if err != "" else "-"
        print(f"{r['compound']:<24}{r['arm']:<10}{r['n_seeds']:>3}"
              f"{r['pIC50_pred_mean']:>8.2f}{meas_s:>8}{err_s:>8}"
              f"{r['binding_prob_mean']:>9.3f}")
    if missing:
        print(f"\n{len(missing)} run(s) with no affinity output: "
              f"{', '.join(missing)}")


def main():
    rows, missing = collect()
    if not rows:
        raise SystemExit("no results found - run src/04_run_predictions.py")
    per = summarise(rows)

    os.makedirs(DATA, exist_ok=True)
    with open(os.path.join(DATA, "boltz_summary.csv"), "w",
              newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(rows)
    with open(os.path.join(DATA, "boltz_per_compound.csv"), "w",
              newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(per[0]))
        w.writeheader()
        w.writerows(per)

    report(per, rows, missing)
    print("\nwrote data/boltz_summary.csv and data/boltz_per_compound.csv")


if __name__ == "__main__":
    main()
