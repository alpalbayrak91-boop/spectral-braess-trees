# Bagimsiz hakem betigi: ikiz yaprak / ikiz kol sayimlari (CSV + numpy + flint gcd)
import gzip, csv, sys, collections
import numpy as np, networkx as nx
from flint import fmpz_mat, fmpz_poly
import os as _os; DATA=_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "data")
def twin_arm(G,u,v):
    if G.degree(u)!=1 or G.degree(v)!=1: return None
    path=nx.shortest_path(G,u,v); d=len(path)-1
    if d%2: return None
    m=d//2
    for i in list(range(1,m))+list(range(m+1,d)):
        if G.degree(path[i])!=2: return None
    return m
def chiB(m,plus):
    B=fmpz_mat(m,m)
    for i in range(m):
        B[i,i]=2
        if i+1<m: B[i,i+1]=-1;B[i+1,i]=-1
    B[0,0]=3 if plus else 1
    return B.charpoly()
kind=sys.argv[1]
for n in map(int,sys.argv[2:]):
    tl=tlA=tlL=0; armL=collections.Counter(); armAmbL=collections.Counter(); e3pos=e3posamb=0
    twins_graph=0; ties=0; tiefail=0; passtest_nontie=0
    cacheG={}
    for r in csv.DictReader(gzip.open(f"{DATA}/{kind}_n{n:02d}.csv.gz","rt")):
        g=r["g6"]; u=int(r["u"]); v=int(r["v"])
        if g not in cacheG: cacheG[g]=nx.from_graph6_bytes(g.encode())
        G=cacheG[g]
        if kind=="graphs":
            if set(G[u])==set(G[v]): twins_graph+=1
            continue
        m=twin_arm(G,u,v)
        if m is None: continue
        sL=int(r["sL"]); sA=int(r["sA"])
        armL[m]+=1
        if sL==1: armAmbL[m]+=1
        if m==1:
            tl+=1; tlA+=(sA==1); tlL+=(sL==1)
            if n==12:
                L=nx.laplacian_matrix(G,nodelist=range(n)).toarray().astype(float)
                w,V=np.linalg.eigh(L); idx=np.abs(w-3)<1e-7
                e3=float((V[u,idx]**2).sum())
                if e3>1e-9: e3pos+=1; e3posamb+=(sL==1)
        if n<=13 and m>=1:
            # sufficient test gcd(chi_sym, chi_B chi_{4I-B}) == 1
            L=fmpz_mat(nx.laplacian_matrix(G,nodelist=range(n)).toarray().astype(int).tolist())
            chiL=L.charpoly(); cb=chiB(m,False); cbp=chiB(m,True)
            q,rem=divmod(chiL,cb); assert rem==0
            passed = (q.gcd(cb*cbp).degree()==0)
            if sL==0:
                ties+=1; tiefail+=(not passed)
            elif passed: passtest_nontie+=1
    if kind=="graphs": print(n,"twin chords",twins_graph); continue
    print(n,dict(twinleaf=tl,twinleaf_AMB_A=tlA,twinleaf_AMB_L=tlL,arm_by_m=dict(armL),arm_AMB_L_by_m=dict(armAmbL),
       n12_E3pos=e3pos,n12_E3pos_AMB=e3posamb,ties_arm=ties,ties_failing_test=tiefail,passing_test_but_not_tie=passtest_nontie),flush=True)
