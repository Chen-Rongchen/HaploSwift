"""全常染色体的连续物理窗双轨提名。输入仅为 RNA 原始计数、表达参照和面板相位。"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.sparse import coo_matrix

src,out=map(Path,sys.argv[1:])
def tab(name):
    return pd.read_csv(src/name,sep='\t')
g=tab('gene.tsv')
c=tab('cells.tsv')
a=tab('allele.tsv.gz')
mat=mmread(src/'Y.mtx').tocsr()
cells=pd.Index(c.cell)
n=len(cells)
k=int(np.ceil(np.sqrt(n)))
depth=np.zeros(n)
for ref in c.ref.unique():
    j=np.flatnonzero(c.ref==ref)
    rf=g[ref].to_numpy()
    depth[j]=np.asarray(mat[rf>0][:,j].sum(axis=0)).ravel()/rf.sum()
grid=1_000_000
results=[]
for chrom in range(1,23):
    genes=np.flatnonzero(g.CHROM==chrom); snps=a[a.CHROM==chrom]
    if not len(genes):
        continue
    bins=((g.gene_start.to_numpy()[genes]-1)//grid).astype(int)
    snp_bins=((snps.POS.to_numpy()-1)//grid).astype(int)
    size=max(bins.max(),snp_bins.max(initial=0))+1
    pool=coo_matrix((np.ones(len(genes)),(bins,np.arange(len(genes)))),shape=(size,len(genes))).tocsr()
    observed=np.zeros((size,n));expected=np.zeros((size,n))
    for ref in c.ref.unique():
        j=np.flatnonzero(c.ref==ref)
        rf=g[ref].to_numpy()[genes]
        observed[:,j]=(pool[:,rf>0] @ mat[genes[rf>0]][:,j]).toarray()
        expected[:,j]=(pool@rf)[:,None]*depth[j]
    phased=(2*snps.AD.to_numpy(dtype=float)-snps.DP.to_numpy())*np.where(snps.GT=='1|0',1,-1)
    phased=np.clip(phased/np.sqrt(snps.DP.to_numpy()),-3,3)
    ci=cells.get_indexer(snps.cell)
    assert (ci>=0).all()
    signed=np.zeros((size,n));sites=np.zeros((size,n))
    np.add.at(signed,(snp_bins,ci),phased);np.add.at(sites,(snp_bins,ci),1)
    pref=[np.vstack([np.zeros(n),v.cumsum(axis=0)]) for v in (observed,expected,signed,sites)]
    for width in [2,8,32]:
        half=width//2
        for start in range(0,size-width+1,half):
            halves=[]
            for lo in (start,start+half):
                y,e,u,m=[v[lo+half]-v[lo] for v in pref]
                logratio=np.log2((y+1)/(e+1))
                exp_score=np.minimum(logratio,logratio-np.median(logratio))
                exp_score[(y==0)|(e==0)]=0
                halves.append((exp_score,u/np.sqrt(np.maximum(m,1))))
            left,right=halves
            for track,options in [('表达',[np.minimum(left[0],right[0])]),
                                  ('等位',[np.minimum(t*left[1],t*right[1]) for t in (1,-1)])]:
                best=None
                for strength in options:
                    ids=np.argsort(-strength,kind='stable')[:k]
                    ids=ids[strength[ids]>0]
                    if len(ids)<2:continue
                    # 不足 k 核时剩余位置贡献零，以相同预算衡量支持。
                    score=float(strength[ids].sum()/k)
                    if best is None or score>best[0]:best=(score,ids)
                if best is not None:
                    results.append((track,chrom,start*grid+1,(start+width)*grid,width,*best))
picked=[]
for track in ('表达','等位'):
    seen=set()
    for hit in sorted((r for r in results if r[0]==track),key=lambda r:-r[5]):
        if hit[1] in seen:continue
        picked.append(hit);seen.add(hit[1])
        if len(seen)==8:break
raw=[];unions=[]
for track,chrom,start,end,width,score,ids in sorted(picked,key=lambda r:(r[1],r[2],r[3])):
    if not unions or unions[-1]['CHROM']!=chrom or start>unions[-1]['end']:
        unions.append(dict(sample=f'U{len(unions)+1:02d}',CHROM=chrom,start=start,end=end,tracks=[],members=set()))
    block=unions[-1]
    block['end']=max(block['end'],end)
    block['members'].update(cells[ids]);block['tracks'].append(track)
    raw.append((block['sample'],track,chrom,start,end,width,score,len(ids)))
pd.DataFrame(raw,columns='sample 轨道 CHROM start end 尺度Mb 分数 提名核数'.split()).to_csv(out/'分轨提名.tsv',sep='\t',index=False)
pd.DataFrame([(b['sample'],b['CHROM'],b['start'],b['end'],'+'.join(b['tracks']),len(b['members'])) for b in unions],
             columns='sample CHROM start end tracks size'.split()).to_csv(out/'并集.tsv',sep='\t',index=False)
pd.DataFrame([(b['sample'],x) for b in unions for x in sorted(b['members'])],columns=['sample','cell']).to_csv(out/'成员.tsv.gz',sep='\t',index=False)
