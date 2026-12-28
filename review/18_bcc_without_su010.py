"""SCC-BCC branch DAR overlap with su010 removed from BCC. su010 had both tumor types, so it is in both cohorts
(checked here: identical paired TRA+TRB clonotypes between SCC and BCC samples). Same rules as script 13. dcp env.
Output: results/bcc/bcc_overlap_without_su010.csv"""
import pandas as pd, numpy as np
from scipy.stats import mannwhitneyu, fisher_exact
from statsmodels.stats.multitest import multipletests
R='/home/roger/Itx_anl/Itx_anl/revision2/'; B=R+'results/bcc/'
zs=lambda a:(a-a.mean())/a.std()
s=pd.read_csv(B+'auc_scc_rescored.csv',index_col=0)
b=pd.concat([pd.read_csv(B+f,index_col=0)[s.columns] for f in ['auc_bcc.csv','auc_bcc_extra_branch_cells.csv']])
b=b[~b.index.str.contains('su010')]
z={'SCC':zs(s.loc[:,s.std()>0]),'BCC':zs(b.loc[:,b.std()>0])}; U=z['SCC'].columns.intersection(z['BCC'].columns)
pt=pd.read_csv(R+'results/branch_pseudotime.csv',dtype={'branch':str}); pt=pt[pt.lineage=='CD8']
def dar(ds,br,e):
    q=pt[(pt.dataset==ds)&(pt.branch==br)&pt.cell.isin(z[ds].index)]
    o,d=[z[ds].loc[q.cell[q.state==x],U] for x in e]; p=[mannwhitneyu(d[c],o[c]).pvalue for c in U]
    f=pd.DataFrame({'d':(d.mean()-o.mean())},index=U); f['D']=(multipletests(np.nan_to_num(p,nan=1),method='fdr_bh')[1]<.05)&(f.d.abs()>.5); return f,len(o),len(d)
M,A=('CD8_mem','CD8_act'),('CD8_mem','CD8_ex'); rows=[]
for a,c,e in [('2','B2',('CD8_mem','CD8_eff')),('8','B8',A),('8','B8pre',A),('3','B3',M),('9','B9',M)]:
    x,_,_=dar('SCC',a,e); y,n1,n2=dar('BCC',c,e); sh=x.D&y.D
    t=[[sh.sum(),(x.D&~y.D).sum()],[(~x.D&y.D).sum(),(~x.D&~y.D).sum()]]
    rows.append(dict(SCC_branch=a,BCC=c,n_origin=n1,n_dest=n2,n_SCC=x.D.sum(),n_BCC=y.D.sum(),shared=sh.sum(),fisher_p=fisher_exact(t,alternative='greater')[1],concordance_pct=100*(np.sign(x.d[sh])==np.sign(y.d[sh])).mean())) # cells',n1,n2,'SCC',x.D.sum(),'BCC',y.D.sum(),'shared',sh.sum(),'P %.1e'%fisher_exact(t,alternative='greater')[1],'concord',(np.sign(x.d[sh])==np.sign(y.d[sh])).mean())
o=pd.DataFrame(rows); o.to_csv(B+'bcc_overlap_without_su010.csv',index=False); print(o.to_string())
def clon(f):
    d=pd.read_csv(f,sep='\t',index_col=0)['cdr3s_nt'].dropna(); d=d[d.str.contains('TRA:')&d.str.contains('TRB:')]
    return d.groupby(d.index.str.extract(r'\.(su\d+)\.')[0].values).agg(set)
a,b=clon('/home/roger/Baixades/GSE123813_scc_tcr.txt.gz'),clon('/home/roger/Github/Master_thesis/GSE123813_bcc_tcr.txt.gz')
print('shared paired clonotypes:',{(i,j):len(a[i]&b[j]) for i in a.index for j in b.index if a[i]&b[j]})

# does the BCC result depend on which Branch 8 list is used? stored-AUCell DARs (SI Fig. 8) vs BCC (all cells)
A0=pd.read_csv(R+'results/branch_dars_CD8.csv',dtype={'branch':str}); A0=A0[A0.branch=='8'].set_index('regulon'); r2=[]
for c in ['B8','B8pre']:
    y=pd.read_csv(B+f'branch_dars_BCC_{c}_allcells.csv',index_col=0); V=A0.index.intersection(y.index)
    x,w=A0.DAR[V].astype(bool),y.DAR[V].astype(bool); s=x&w
    t=[[s.sum(),(x&~w).sum()],[(~x&w).sum(),(~x&~w).sum()]]
    r2.append(dict(SCC_branch='8 (stored AUCell, SI Fig. 8)',BCC=c,n_SCC=x.sum(),n_BCC=w.sum(),shared=s.sum(),fisher_p=fisher_exact(t,alternative='greater')[1],concordance_pct=100*(np.sign(A0.delta_z[V][s])==np.sign(y.delta_z[V][s])).mean()))
r2=pd.DataFrame(r2); r2.to_csv(B+'bcc_overlap_original_branch8_list.csv',index=False); print(r2.to_string())
