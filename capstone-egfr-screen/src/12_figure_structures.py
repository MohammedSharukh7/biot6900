"""Every compound in the study, one figure."""

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, Descriptors
from rdkit.Chem.Draw import rdMolDraw2D

RDLogger.DisableLog("rdApp.*")

ALL = [
    # name, smiles, annotation
    ("CHEMBL53428", "CN(C)c1cc2ncnc(Nc3cccc(Br)c3)c2cn1",
     "binder  |  pIC50 10.04 (n=5)"),
    ("CHEMBL188762", "CCC(=O)Nc1ccc2ncnc(Nc3cccc(Br)c3)c2c1",
     "binder  |  pIC50 9.37 (n=5)  |  matched pair"),
    ("Erlotinib", "COCCOC1=C(C=C2C(=C1)C(=NC=N2)NC3=CC=CC(=C3)C#C)OCCOC",
     "binder  |  pIC50 7.64 (n=225)"),
    ("Vandetanib",
     "CN1CCC(CC1)COC2=C(C=C3C(=C2)N=CN=C3NC4=C(C=C(C=C4)Br)F)OC",
     "binder  |  pIC50 7.61 (n=50)"),
    ("CHEMBL190651", "COCC(=O)Nc1ccc2ncnc(Nc3cc(Cl)c(Cl)cc3F)c2c1",
     "weak binder  |  pIC50 5.00 (n=3)  |  matched pair"),
    ("Maraviroc",
     "CC1=NN=C(N1C2C[C@H]3CC[C@@H](C2)N3CC[C@@H](C4=CC=CC=C4)"
     "NC(=O)C5CCC(CC5)(F)F)C(C)C",
     "test arm  |  no measured EGFR value"),
    ("D1  CHEMBL263079", "CCNc1cccc2c(S(=O)(=O)Nc3ncc(Br)nc3OC)cccc12",
     "decoy  |  T 0.178 to actives"),
    ("D2  CHEMBL6638", "CCCCCCN1CCN2CC(c3ccccc3)c3ccccc3C2C1",
     "decoy  |  T 0.159 to actives"),
    ("D3  CHEMBL6714", "O=C(C(=O)N1CCCCC1C(=O)OCCCc1cccnc1)c1ccccc1",
     "decoy  |  T 0.152 to actives"),
    ("D4  CHEMBL7019", "CN(C)c1cccc2c(S(=O)(=O)Nc3cnc(Br)nc3)cccc12",
     "decoy  |  T 0.147 to actives"),
    ("D5  CHEMBL6647", "CN(C)c1cccc2c(S(=O)(=O)Nc3ncc(Br)nc3O)cccc12",
     "decoy  |  T 0.136 to actives"),
    ("CHEMBL6986",
     "COC(=O)CC/C=C\\CC[C@H]1C(=O)C[C@@H](O)[C@@H]1/C=C/CC(C)(O)CCCCO",
     "decoy, EXCLUDED  |  no affinity output"),
]

mols, legends = [], []
print(f"{'compound':<20}{'MW':>8}{'logP':>7}{'HBD':>5}{'HBA':>5}{'RotB':>6}")
print("-" * 51)
for name, smi, note in ALL:
    m = Chem.MolFromSmiles(smi)
    if m is None:
        print(f"{name}: PARSE FAILED")
        continue
    AllChem.Compute2DCoords(m)
    mw = Descriptors.MolWt(m)
    lp = Descriptors.MolLogP(m)
    hbd = Descriptors.NumHDonors(m)
    hba = Descriptors.NumHAcceptors(m)
    rb = Descriptors.NumRotatableBonds(m)
    print(f"{name:<20}{mw:>8.1f}{lp:>7.2f}{hbd:>5}{hba:>5}{rb:>6}")
    mols.append(m)
    legends.append(f"{name}\n{note}\n"
                   f"MW {mw:.0f}   logP {lp:.1f}   HBD {hbd}   "
                   f"HBA {hba}   RotB {rb}")

W, H, COLS = 540, 430, 3
rows = (len(mols) + COLS - 1) // COLS
d = rdMolDraw2D.MolDraw2DCairo(W * COLS, H * rows, W, H)
o = d.drawOptions()
o.legendFontSize = 16
o.bondLineWidth = 2
o.padding = 0.06
d.DrawMolecules(mols, legends=legends)
d.FinishDrawing()
out = "/home/claude/figs/fig_all_structures.png"
open(out, "wb").write(d.GetDrawingText())
print(f"\n{len(mols)} structures -> {out}  ({W*COLS} x {H*rows} px)")
