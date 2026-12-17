"""
Step 04 - run every prediction in the study.

Writes one YAML input per compound and runs the structure-and-affinity
prediction against the EGFR kinase domain. Results land in
results/<compound>_seed<N>/.

Compounds with measured potency and compounds with no EGFR data are run
at three seeds; decoys at one, because their role is only to mark the
lower bound.

Usage
-----
    python src/04_run_predictions.py                # everything
    python src/04_run_predictions.py --arm measured # one arm
    python src/04_run_predictions.py --dry-run      # write inputs only

Requires the boltz CLI on PATH, or BOLTZ_BIN pointing at it. See the
README for environment setup; Python 3.11 is required.
"""

import argparse
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BOLTZ = os.environ.get("BOLTZ_BIN", "boltz")
CACHE = os.environ.get("BOLTZ_CACHE", os.path.join(HERE, "boltz_cache"))

# EGFR kinase domain, UniProt P00533 residues 712-979 (268 aa)
EGFR = (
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

# compound: (SMILES, arm, seeds)
COMPOUNDS = {
    # --- measured EGFR potency (ChEMBL median pIC50 in comments) ---
    "erlotinib": (
        "COCCOC1=C(C=C2C(=C1)C(=NC=N2)NC3=CC=CC(=C3)C#C)OCCOC",
        "measured", 3),                                   # 7.64, n=225
    "vandetanib": (
        "CN1CCC(CC1)COC2=C(C=C3C(=C2)N=CN=C3NC4=C(C=C(C=C4)Br)F)OC",
        "measured", 3),                                   # 7.61, n=50
    "CHEMBL53428": (
        "CN(C)c1cc2ncnc(Nc3cccc(Br)c3)c2cn1",
        "measured", 3),                                   # 10.04, n=5
    "CHEMBL188762": (
        "CCC(=O)Nc1ccc2ncnc(Nc3cccc(Br)c3)c2c1",
        "measured", 3),                                   # 9.37, n=5
    "CHEMBL190651": (
        "COCC(=O)Nc1ccc2ncnc(Nc3cc(Cl)c(Cl)cc3F)c2c1",
        "measured", 3),                                   # 5.00, n=3

    # --- property-matched decoys, no reported EGFR activity ---
    "CHEMBL263079": ("CCNc1cccc2c(S(=O)(=O)Nc3ncc(Br)nc3OC)cccc12",
                     "decoy", 1),
    "CHEMBL6638": ("CCCCCCN1CCN2CC(c3ccccc3)c3ccccc3C2C1", "decoy", 1),
    "CHEMBL6714": ("O=C(C(=O)N1CCCCC1C(=O)OCCCc1cccnc1)c1ccccc1",
                   "decoy", 1),
    "CHEMBL7019": ("CN(C)c1cccc2c(S(=O)(=O)Nc3cnc(Br)nc3)cccc12",
                   "decoy", 1),
    "CHEMBL6647": ("CN(C)c1cccc2c(S(=O)(=O)Nc3ncc(Br)nc3O)cccc12",
                   "decoy", 1),

    # --- approved drugs with no EGFR data ---
    "maraviroc": (
        "CC1=NN=C(N1C2C[C@H]3CC[C@@H](C2)N3CC[C@@H](C4=CC=CC=C4)"
        "NC(=O)C5CCC(CC5)(F)F)C(C)C",
        "unknown", 3),
    "CHEMBL21869": ("O=C(Nc1ccc(Br)cc1)c1cc(Br)ccc1O",
                    "unknown", 3),                        # dibromsalan
    "CHEMBL2103873": (
        "CCCNS(=O)(=O)Nc1ncnc(OCCOc2ncc(Br)cn2)c1-c1ccc(Br)cc1",
        "unknown", 3),                                    # macitentan
    "CHEMBL916": (
        "CCCCS(=O)(=O)N[C@@H](Cc1ccc(OCCCCC2CCNCC2)cc1)C(=O)O",
        "unknown", 3),                                    # tirofiban
    "CHEMBL5189739": (
        "N#Cc1cccc([C@@H](NCC2CC2)c2ccc(F)c(NC(=O)c3cc(C(F)(F)F)nn3-"
        "c3cccc(CN)c3)c2)c1",
        "unknown", 3),                                    # berotralstat
}

SETTINGS = ["--use_msa_server", "--diffusion_samples", "10",
            "--sampling_steps", "250"]


def write_inputs(selection):
    os.makedirs(os.path.join(HERE, "inputs"), exist_ok=True)
    for name in selection:
        smi = COMPOUNDS[name][0]
        path = os.path.join(HERE, "inputs", f"{name}.yaml")
        with open(path, "w") as f:
            f.write(TEMPLATE.format(seq=EGFR, smi=smi))
    print(f"wrote {len(selection)} YAML inputs to inputs/")


def run(selection, dry_run=False):
    total = sum(COMPOUNDS[n][2] for n in selection)
    print(f"{len(selection)} compounds, {total} predictions\n")
    if dry_run:
        print("--dry-run: inputs written, nothing executed")
        return

    done = skipped = failed = 0
    for name in selection:
        _, arm, seeds = COMPOUNDS[name]
        for seed in range(1, seeds + 1):
            out = os.path.join(HERE, "results", f"{name}_seed{seed}")
            if os.path.exists(out):
                print(f"  skip   {name} seed {seed}")
                skipped += 1
                continue
            print(f"  run    {name} seed {seed} ({arm})", flush=True)
            cmd = ([BOLTZ, "predict",
                    os.path.join(HERE, "inputs", f"{name}.yaml")]
                   + SETTINGS
                   + ["--seed", str(seed), "--cache", CACHE,
                      "--out_dir", out])
            r = subprocess.run(cmd)
            if r.returncode == 0:
                done += 1
            else:
                failed += 1
                print(f"  FAILED {name} seed {seed} "
                      f"(exit {r.returncode})")

    print(f"\n{done} completed, {skipped} already present, {failed} failed")
    if failed:
        print("Re-run to retry failures; completed runs are skipped.")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--arm", choices=["measured", "decoy", "unknown"],
                    help="run only one arm")
    ap.add_argument("--only", nargs="+", help="run only these compounds")
    ap.add_argument("--dry-run", action="store_true",
                    help="write inputs without predicting")
    args = ap.parse_args()

    selection = list(COMPOUNDS)
    if args.arm:
        selection = [n for n in selection if COMPOUNDS[n][1] == args.arm]
    if args.only:
        missing = [n for n in args.only if n not in COMPOUNDS]
        if missing:
            sys.exit(f"unknown compound(s): {', '.join(missing)}")
        selection = args.only

    write_inputs(selection)
    run(selection, dry_run=args.dry_run)


if __name__ == "__main__":
    main()
