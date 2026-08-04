import pandas as pd, numpy as np, warnings
from pathlib import Path
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, Crippen, rdMolDescriptors
RDLogger.DisableLog('rdApp.*'); warnings.filterwarnings('ignore')

# Paths resolve from this file's location, so the script runs from any directory.
ROOT=Path(__file__).resolve().parent.parent
RAW=str(ROOT/'data'/'raw'/'robin')+'/'
PROC=ROOT/'data'/'processed'; PROC.mkdir(parents=True, exist_ok=True)
hits=pd.read_csv(RAW+'SMM_Target_Hits.csv')
rates=pd.read_csv(RAW+'SMM_Sequence_Table_hit_rates.csv')

rna=[t.strip() for t,b in zip(rates['Nucleic Acid Target'],rates['Biomolecule Type']) if b.strip().upper()=='RNA']
dna=[t.strip() for t,b in zip(rates['Nucleic Acid Target'],rates['Biomolecule Type']) if b.strip().upper()=='DNA']
rna_cols=[f'{t}_hit' for t in rna if f'{t}_hit' in hits.columns]
dna_cols=[f'{t}_hit' for t in dna if f'{t}_hit' in hits.columns]
print(f'RNA targets {len(rna)} -> cols {len(rna_cols)} | DNA targets {len(dna)} -> cols {len(dna_cols)}')

R=hits[rna_cols].apply(pd.to_numeric,errors='coerce').fillna(0)
D=hits[dna_cols].apply(pd.to_numeric,errors='coerce').fillna(0)
hits['n_rna']=(R>=1).sum(axis=1); hits['n_dna']=(D>=1).sum(axis=1)
print(f'binds >=1 RNA : {(hits.n_rna>=1).sum():,}   (published: 2,003)')

# ---- data quality ----
print('\n=== DATA QUALITY ===')
n0=len(hits)
mols=[Chem.MolFromSmiles(s) if isinstance(s,str) else None for s in hits['Smile']]
bad=sum(m is None for m in mols)
print(f'rows                : {n0:,}')
print(f'unparseable SMILES  : {bad:,}  ({100*bad/n0:.2f}%)')
hits['mol']=mols
ok=hits[hits.mol.notnull()].copy()
ok['inchikey']=[Chem.MolToInchiKey(m) for m in ok.mol]
dups=ok.inchikey.duplicated().sum()
print(f'duplicate InChIKeys : {dups:,}  ({100*dups/len(ok):.2f}%)   <- BEFORE any standardisation')
multi=sum('.' in s for s in ok['Smile'])
print(f'multi-fragment (salts/mixtures): {multi:,}  ({100*multi/len(ok):.2f}%)')

# ---- descriptors ----
def desc(m):
    return dict(MW=Descriptors.MolWt(m), cLogP=Crippen.MolLogP(m), TPSA=Descriptors.TPSA(m),
        HBD=rdMolDescriptors.CalcNumHBD(m), HBA=rdMolDescriptors.CalcNumHBA(m),
        RotB=rdMolDescriptors.CalcNumRotatableBonds(m), ArRings=rdMolDescriptors.CalcNumAromaticRings(m),
        FracCSP3=rdMolDescriptors.CalcFractionCSP3(m), Rings=rdMolDescriptors.CalcNumRings(m),
        Hetero=rdMolDescriptors.CalcNumHeteroatoms(m), MolMR=Crippen.MolMR(m),
        NumN=sum(1 for a in m.GetAtoms() if a.GetSymbol()=='N'),
        NumO=sum(1 for a in m.GetAtoms() if a.GetSymbol()=='O'),
        Charge=Chem.GetFormalCharge(m),
        Stereo=rdMolDescriptors.CalcNumAtomStereoCenters(Chem.AddHs(m)) if m.GetNumAtoms()<150 else np.nan)
print('\ncomputing descriptors ...')
dd=pd.DataFrame([desc(m) for m in ok.mol], index=ok.index)
ok=pd.concat([ok,dd],axis=1)
ok['relPSA']=ok.TPSA/(ok.TPSA+ok.MolMR*10+1e-9)   # rough proxy; STaR uses TPSA/total SA
ok.to_pickle(PROC/'robin_desc.pkl')

binders=ok[ok.n_rna>=1]; nonb=ok[(ok.n_rna==0)&(ok.n_dna==0)]
print(f'\nbinders (>=1 RNA)                     : {len(binders):,}')
print(f'screened non-binders (0 RNA, 0 DNA)   : {len(nonb):,}')
print(f'excluded (DNA-only binders)           : {len(ok)-len(binders)-len(nonb):,}')
