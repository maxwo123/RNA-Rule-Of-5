import pandas as pd, numpy as np, warnings
from pathlib import Path
from scipy.stats import mannwhitneyu
from rdkit.Chem import rdMolDescriptors
warnings.filterwarnings('ignore')

# Paths resolve from this file's location, so the script runs from any directory.
SP=str(Path(__file__).resolve().parent.parent/'data'/'processed')+'/'
ok=pd.read_pickle(SP+'robin_desc.pkl')
ok['LabuteASA']=[rdMolDescriptors.CalcLabuteASA(m) for m in ok.mol]
ok['relPSA']=ok.TPSA/ok.LabuteASA
ok.to_pickle(SP+'robin_desc.pkl')

B=ok[ok.n_rna>=1]; N=ok[(ok.n_rna==0)&(ok.n_dna==0)]
DESC=['MW','cLogP','TPSA','HBD','HBA','RotB','ArRings','FracCSP3','Rings','Hetero','MolMR','NumN','NumO','Charge','Stereo','relPSA']

def cliffs(a,b):
    a=np.asarray(a,float); b=np.asarray(b,float)
    a=a[~np.isnan(a)]; b=b[~np.isnan(b)]
    if len(a)<5 or len(b)<5: return np.nan,np.nan
    U,p=mannwhitneyu(a,b,alternative='two-sided')
    return 2*U/(len(a)*len(b))-1, p

def boot_ci(a,b,n=200,seed=0):
    rng=np.random.default_rng(seed)
    a=np.asarray(a,float); b=np.asarray(b,float)
    a=a[~np.isnan(a)]; b=b[~np.isnan(b)]
    out=[]
    for _ in range(n):
        d,_=cliffs(rng.choice(a,len(a),replace=True), rng.choice(b,min(len(b),4000),replace=True))
        out.append(d)
    return np.nanpercentile(out,2.5), np.nanpercentile(out,97.5)

def mag(d):
    a=abs(d)
    return 'negligible' if a<0.147 else 'small' if a<0.33 else 'medium' if a<0.474 else 'LARGE'

print('='*86)
print('RNA BINDERS (n=2,002) vs SCREENED NON-BINDERS (n=22,383)  -- the FAIR control')
print('='*86)
print(f"{'descriptor':<10} {'binder med':>11} {'nonbind med':>12} {'Cliff d':>9} {'95% CI':>16} {'magnitude':>11}")
print('-'*86)
rows=[]
for d in DESC:
    delta,p=cliffs(B[d],N[d])
    lo,hi=boot_ci(B[d],N[d])
    rows.append((d,delta,p,lo,hi))
    print(f"{d:<10} {B[d].median():>11.2f} {N[d].median():>12.2f} {delta:>+9.3f} "
          f"{f'[{lo:+.2f},{hi:+.2f}]':>16} {mag(delta):>11}")
pd.DataFrame(rows,columns=['desc','delta','p','lo','hi']).to_csv(SP+'fair_effects.csv',index=False)

print('\n'+'='*86)
print('STaR RULES  (pass if >=2 of 4: cLogP>=1.5, MolMR>=130, ArRings>=4, relPSA<=0.30)')
print('='*86)
def star(df):
    c=((df.cLogP>=1.5).astype(int)+(df.MolMR>=130).astype(int)
       +(df.ArRings>=4).astype(int)+(df.relPSA<=0.30).astype(int))
    return c>=2
pb=star(B).mean(); pn=star(N).mean()
print(f'binders passing      : {100*pb:.1f}%')
print(f'non-binders passing  : {100*pn:.1f}%')
print(f'enrichment           : {pb/pn:.2f}x')
rng=np.random.default_rng(1); es=[]
sb=star(B).values; sn=star(N).values
for _ in range(2000):
    es.append(rng.choice(sb,len(sb)).mean()/rng.choice(sn,len(sn)).mean())
print(f'95% CI on enrichment : [{np.percentile(es,2.5):.2f}, {np.percentile(es,97.5):.2f}]')
print(f"published (Allen 2024, on ROBIN): binders 34%, non-binders 26% -> ~1.31x")

print('\n'+'='*86)
print('PROMISCUITY  -- does the signal come from sticky molecules?')
print('='*86)
sel=ok[(ok.n_rna>=1)&(ok.n_rna<=2)]; pro=ok[ok.n_rna>5]
print(f'selective binders (1-2 RNA targets): {len(sel):,}')
print(f'promiscuous binders (>5 targets)   : {len(pro):,}')
print(f"\n{'descriptor':<10} {'ALL binders':>12} {'SELECTIVE':>12} {'drop':>8}")
print('-'*46)
for d in ['ArRings','cLogP','FracCSP3','MolMR','relPSA','TPSA']:
    da,_=cliffs(B[d],N[d]); ds,_=cliffs(sel[d],N[d])
    print(f"{d:<10} {da:>+12.3f} {ds:>+12.3f} {100*(1-abs(ds)/max(abs(da),1e-9)):>7.0f}%")
