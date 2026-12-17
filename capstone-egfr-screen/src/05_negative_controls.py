"""
Negative-receptor control for the Boltz-2 EGFR study.

Tests whether the affinity score responds to target identity by running the
two known binders against two negative receptors:

  scrambled  - EGFR kinase domain sequence shuffled (same composition,
               no fold, no homologs, so no MSA)
  CA2        - human carbonic anhydrase II, UniProt P00918, 260 residues:
               a real, well folded protein of similar size with no ATP site
               and a real MSA. This is the controlled comparison, since only
               the target changes.

Writes four YAML inputs and runs them at three seeds each.
Run from the working directory holding inputs/ and results/.
"""

import os
import random
import subprocess

BOLTZ = "/content/boltzenv/bin/boltz"
CACHE = "/content/drive/MyDrive/boltz_egfr/boltz_cache"
SEED_FOR_SCRAMBLE = 42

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

EGFR = ("FKKIKVLGSGAFGTVYKGLWIPEGEKVKIPVAIKELREATSPKANKEILDEAYVMASVDNPHVCRLLG"
        "ICLTSTVQLITQLMPFGCLLDYVREHKDNIGSQYLLNWCVQIAKGMNYLEDRRLVHRDLAARNVLVKT"
        "PQHVKITDFGLAKLLGAEEKEYHAEGGKVPIKWMALESILHRIYTHQSDVWSYGVTVWELMTFGSKPY"
        "DGIPASEISSILEKGERLPQPPICTIDVYMIMVKCWMIDADSRPKFRELIIEFSKMARDPQRYL")

# UniProt P00918, carbonic anhydrase 2, Homo sapiens
CA2 = ("MSHHWGYGKHNGPEHWHKDFPIAKGERQSPVDIDTHTAKYDPSLKPLSVSYDQATSLRILNNGHAFNVEF"
       "DDSQDKAVLKGGPLDGTYRLIQFHFHWGSLDGQGSEHTVDKKKYAAELHLVHWNTKYGDFGKAVQQPDGL"
       "AVLGIFLKVGSAKPGLQKVVDVLDSIKTKGKSADFTNFDPRGLLPESLDYWTYPGSLTTPPLLECVTWIV"
       "LKEPISVSSEQVLKFRKLNFNGEGEPEELMVDNWRPAQPLKNRQIKASFK")

LIGANDS = {
    "erlotinib":  "COCCOC1=C(C=C2C(=C1)C(=NC=N2)NC3=CC=CC(=C3)C#C)OCCOC",
    "vandetanib": "CN1CCC(CC1)COC2=C(C=C3C(=C2)N=CN=C3NC4=C(C=C(C=C4)Br)F)OC",
}


def scramble(seq, seed=SEED_FOR_SCRAMBLE):
    chars = list(seq)
    random.Random(seed).shuffle(chars)
    return "".join(chars)


def write_inputs():
    os.makedirs("inputs", exist_ok=True)
    assert len(CA2) == 260, f"CA2 is {len(CA2)} residues, expected 260"

    scrambled = scramble(EGFR)
    receptors = {"scrambled": scrambled, "CA2": CA2}

    written = []
    for rec_name, rec_seq in receptors.items():
        for lig_name, smi in LIGANDS.items():
            name = f"{lig_name}_vs_{rec_name}"
            with open(f"inputs/{name}.yaml", "w") as f:
                f.write(TEMPLATE.format(seq=rec_seq, smi=smi))
            written.append(name)

    print(f"EGFR          {len(EGFR)} aa")
    print(f"scrambled     {len(scrambled)} aa, "
          f"same composition: {sorted(EGFR) == sorted(scrambled)}")
    print(f"CA2           {len(CA2)} aa")
    print(f"\nwrote {len(written)} YAML files:")
    for n in written:
        print(f"  {n}")
    return written


def run(names, seeds=(1, 2, 3)):
    for name in names:
        for seed in seeds:
            out = f"results/{name}_seed{seed}"
            if os.path.exists(out):
                print(f"skip {name} seed {seed} (exists)")
                continue
            print(f"--- {name} seed {seed}", flush=True)
            subprocess.run([BOLTZ, "predict", f"inputs/{name}.yaml",
                            "--use_msa_server", "--diffusion_samples", "10",
                            "--sampling_steps", "250", "--seed", str(seed),
                            "--cache", CACHE, "--out_dir", out], check=False)
    print("\ncontrol batch complete")


if __name__ == "__main__":
    names = write_inputs()
    print(f"\n{len(names)} inputs x 3 seeds = {len(names) * 3} runs, "
          "roughly an hour.")
    print("Call run(names) to launch.")
