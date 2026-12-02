# L-ties: are all s(lambda_k)=0 (theorem's tie criterion) or is it cancellation?
import sys, gzip, csv; import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import networkx as nx
from flint import fmpq_mat, fmpq
from exact_check import proj_ker, matpoly, charpoly_B, twin_arm, lap
import os as _os; DATA=_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "data")
for n in map(int,sys.argv[1:]):
    zero=canc=0
    for r in csv.DictReader(gzip.open(f"{DATA}/trees_n{n:02d}.csv.gz","rt")):
        if int(r["sL"])!=0: continue
        G=nx.from_graph6_bytes(r["g6"].encode()); u=int(r["u"]); v=int(r["v"]); m=twin_arm(G,u,v); L=lap(G,n)
        ep=fmpq_mat(n,1); ep[u,0]=fmpq(1,2); ep[v,0]=fmpq(1,2)
        so=(ep.transpose()*proj_ker(matpoly(charpoly_B(m,False),L))*ep)[0,0]
        se=(ep.transpose()*proj_ker(matpoly(charpoly_B(m,True),L))*ep)[0,0]
        if so==0 and se==0: zero+=1
        else: canc+=1
    print(n,"ties with all s(lambda_k)=0:",zero," ties by cancellation (some s>0):",canc,flush=True)
