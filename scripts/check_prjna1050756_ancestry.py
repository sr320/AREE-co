"""Pairwise allele-frequency distances and PCA: PRJNA1050756 libraries beside the PRJEB91724 hybrids.

Both sets are allele counts from scripts/check_replicate_genotypes.py pileup on the same 1,500 target transcripts.
usage: check_prjna1050756_ancestry.py DATA_ROOT   (holds PRJNA1050756/, PRJEB91724/ and reference/)
"""
import sys,glob,os,gzip,numpy as np
A=sys.argv[1].rstrip('/')+'/'
p=sorted(x for x in glob.glob(A+'PRJNA1050756/genotype/*.npz') if '.part' not in x)+sorted(glob.glob(A+'PRJEB91724/genotype/*.npz'))
nm=[os.path.basename(x)[:-4] for x in p]; own=np.array(['1050756' in x for x in p]); D=[np.load(x) for x in p]
tg=set(open(A+'PRJNA1050756/genotype/targets.txt').read().split()); seq={};k=None
for l in gzip.open(A+'reference/GCF_963676685.1/rna.fna.gz','rt'):
    if l[0]=='>': k=l[1:].split()[0]; k=k if k in tg else None; seq[k]=[]
    elif k: seq[k].append(l.strip())
F=[];C=[];NR=[]
for t in D[0].files:
    s=np.stack([d[t] for d in D]).astype(float); dp=s.sum(2); r=np.array(['ACGT'.find(c) for c in ''.join(seq[t]).upper()]); ok=r>=0
    pos=np.arange(s.shape[1]); ref=s[:,pos,np.maximum(r,0)]; af=1-ref/np.maximum(dp,1); c=dp>=10
    keep=ok&(c[own].sum(0)>=.8*own.sum())&(c[~own].sum(0)>=.4*(~own).sum())
    F.append(af[:,keep]);C.append(c[:,keep])
F=np.concatenate(F,1);C=np.concatenate(C,1); print('sites',F.shape[1])
M=np.where(C,F,np.nan); 
fixed=np.nanmean(M>.9,1); het=np.nanmean((M>.2)&(M<.8),1)
m=np.nanmean(M,0); v=(m>.05)&(m<.95); X=M[:,v]; print('variable',v.sum())
n=len(p); dist=np.full((n,n),np.nan)
for i in range(n):
    for j in range(n):
        if i!=j: dist[i,j]=np.nanmean(np.abs(X[i]-X[j]))
Z=np.where(np.isnan(X),np.nanmean(X,0),X); Z=Z-Z.mean(0); u,s,_=np.linalg.svd(Z,full_matrices=False); pc=u*s; print('var',(s[:4]**2/(s**2).sum()).round(3))
for i in range(n): print(f"{nm[i]:22s} sites {C[i].sum():6d} fixed_nonref {fixed[i]:.4f} het {het[i]:.4f} d_own {np.nanmean(dist[i,own]):.3f} d_hyb {np.nanmean(dist[i,~own]):.3f} min {np.nanmin(dist[i]):.3f} {nm[int(np.nanargmin(dist[i]))]:20s} PC {pc[i,0]:.1f} {pc[i,1]:.1f}")
o=np.where(own)[0]; Y=M[own]; w=(np.nanmean(Y,0)>.05)&(np.nanmean(Y,0)<.95);Y=Y[:,w];Z=np.where(np.isnan(Y),np.nanmean(Y,0),Y);Z-=Z.mean(0);u,s,_=np.linalg.svd(Z,full_matrices=False);print('own-only var',(s[:4]**2/(s**2).sum()).round(3))
for i in range(len(o)): print(nm[o[i]],(u*s)[i,:3].round(1))
