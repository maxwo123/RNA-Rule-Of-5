"""
Verify the R-BIND 2.0 compound count, and test whether the two supporting
information files can be joined.

Run from the project root:
    uv run python notebooks/02_rbind_count.py

This settles the count: the spreadsheet's 1,494 rows are measurements, not
molecules, and its 159 identifiers include six duplicate A/B entries, leaving
153 distinct compounds.

It also demonstrates, on real data, why standardisation has to happen before
anything is compared or joined.
"""

import warnings
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")
warnings.filterwarnings("ignore")

A = "data/raw/rbind/NIHMS1824842-supplement-RBIND_Info_A.xlsx"
B = "data/raw/rbind/NIHMS1824842-supplement-RBIND_Info_B.xlsx"


def load(path, sheet):
    """Row 1 holds the real header; row 0 is a merged section banner."""
    d = pd.read_excel(path, sheet_name=sheet, header=1)
    d.columns = [str(c).strip() for c in d.columns]
    d["id"] = d[d.columns[0]].astype(str).str.strip()
    return d[d.id.str.startswith("R-BIND")]


def smiles_col(d):
    return [c for c in d.columns if "SMILES" in c.upper()][0]


# ---------------------------------------------------------------- the count
a = load(A, "SM")
a["num"] = a.id.str.extract(r"(\d+)")[0]

print("HOW MANY SMALL MOLECULES ARE IN R-BIND 2.0?")
print(f"  rows in Info_A / SM                : {len(a):,}")
print(f"  unique full IDs                    : {a.id.nunique()}")
print(f"  unique compound numbers (0001-0153): {a.num.nunique()}   <-- the answer")

suffixed = sorted(a[a.id.str.contains(r"\d[A-Za-z]")].id.unique())
print(f"\n  {len(suffixed)} IDs carry a letter suffix:")
print(f"    {suffixed}")

print("\n  Are the A/B pairs actually different molecules?")
for n in sorted({s.split()[-1][:4] for s in suffixed}):
    g = a[a.num == n]
    smis = [g[g.id == i][smiles_col(a)].iloc[0] for i in sorted(g.id.unique())]
    keys = [Chem.MolToInchiKey(Chem.MolFromSmiles(s)) for s in smis]
    print(f"    {n}: identical structure = {keys[0] == keys[1]}")

print("\n  => 153 distinct compounds. The 159 figure counts IDs, not molecules;")
print("     six compounds are entered twice with A/B suffixes for separate")
print("     assay contexts. The ~1,500 rows are one row per measurement.")

# --------------------------------------------------- the standardisation lesson
b = load(B, "SM")
sa, sb = smiles_col(a), smiles_col(b)
merged = (
    a.drop_duplicates("id")[["id", sa]]
    .merge(b.drop_duplicates("id")[["id", sb]], on="id")
    .rename(columns={sa: "smi_a", sb: "smi_b"})
)

norm = rdMolStandardize.Normalizer()
lfc = rdMolStandardize.LargestFragmentChooser()
unc = rdMolStandardize.Uncharger()
taut = rdMolStandardize.TautomerEnumerator()


def key(s, level):
    m = Chem.MolFromSmiles(str(s))
    if m is None:
        return None
    if level >= 1:
        m = lfc.choose(norm.normalize(m))
    if level >= 2:
        m = unc.uncharge(m)
    if level >= 3:
        try:
            m = taut.Canonicalize(m)
        except Exception:
            pass
    try:
        return Chem.MolToInchiKey(m)
    except Exception:
        return None


print("\n\nCAN THE TWO FILES BE JOINED ON STRUCTURE?")
print(f"  {len(merged)} IDs appear in both files\n")
for lvl, label in [
    (0, "raw InChIKey, no cleaning"),
    (1, "+ normalise, strip salts"),
    (2, "+ neutralise charges"),
    (3, "+ canonical tautomer"),
]:
    ka = merged.smi_a.map(lambda s: key(s, lvl))
    kb = merged.smi_b.map(lambda s: key(s, lvl))
    ok = (ka == kb) & ka.notna()
    print(f"  {label:28} -> {ok.sum():3}/{len(merged)} match ({100 * ok.sum() / len(merged):3.0f}%)")

def charge(s):
    """Return None rather than raising when a SMILES will not parse."""
    m = Chem.MolFromSmiles(str(s))
    return Chem.GetFormalCharge(m) if m is not None else None


qa = merged.smi_a.map(charge)
qb = merged.smi_b.map(charge)
print(f"\n  unparseable SMILES: Info_A {qa.isna().sum()}   Info_B {qb.isna().sum()}")
print(f"  neutral entries   : Info_A {(qa == 0).sum()}/{qa.notna().sum()}"
      f"   Info_B {(qb == 0).sum()}/{qb.notna().sum()}")
print("  => Info_A stores charged forms, Info_B stores neutral forms.")
print("     Joining them without neutralising loses about two thirds of the data,")
print("     silently. This is the error the whole project is about.")

multi = a.groupby("num")[sa].nunique()
print(f"\n  Internal inconsistency: {(multi > 1).sum()} compound(s) carry more than")
print(f"  one SMILES string across their own rows -> {list(multi[multi > 1].index)}")
