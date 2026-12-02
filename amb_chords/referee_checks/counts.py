# Bagimsiz hakem betigi: tablo sayilarini ham CSV'den yeniden say.
import gzip, csv, sys, math, collections
import networkx as nx
import os as _os; DATA=_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "data")
def twin_arm(G,u,v):
    if G.degree(u)!=1 or G.degree(v)!=1: return None
    path=nx.shortest_path(G,u,v); d=len(path)-1
    if d%2: return None
    m=d//2
    for i in list(range(1,m))+list(range(m+1,d)):
        if G.degree(path[i])!=2: return None
    return m
def phi(x,y):
    a=sum(1 for p,q in zip(x,y) if p and q); b=sum(1 for p,q in zip(x,y) if p and not q)
    c=sum(1 for p,q in zip(x,y) if not p and q); d=len(x)-a-b-c
    return (a*d-b*c)/math.sqrt((a+b)*(c+d)*(a+c)*(b+d)), (a*d)/(b*c)
pool=collections.defaultdict(list)
kind=sys.argv[1]
for n in map(int,sys.argv[2:]):
    f=f"{DATA}/{kind}_n{n:02d}.csv.gz"
    trees=set(); tA=set(); tL=set(); c=bA=bL=bAL=tieA=tieL=sync=0
    dist=collections.Counter(); distA=collections.Counter(); distL=collections.Counter()
    armfail=0; armm=collections.Counter(); exflag=collections.Counter()
    for r in csv.DictReader(gzip.open(f,"rt")):
        g=r["g6"]; trees.add(g); c+=1
        sA=int(r["sA"]); sL=int(r["sL"]); d=int(r["d"]); sy=int(r["sync"])
        exflag[r["exact"]]+=1
        dist[d]+=1
        if sA==1: bA+=1; tA.add(g); distA[d]+=1
        if sL==1: bL+=1; tL.add(g); distL[d]+=1
        if sA==1 and sL==1: bAL+=1
        if sA==0: tieA+=1; print("  A-tie",n,g,r["u"],r["v"],"d=",d)
        if sL==0:
            tieL+=1
            if kind=="trees":
                G=nx.from_graph6_bytes(g.encode()); m=twin_arm(G,int(r["u"]),int(r["v"]))
                if m is None: armfail+=1
                else: armm[m]+=1
        if sy==1: sync+=1
        if n>=10 and kind=="trees":
            pool["A"].append(sA==1); pool["L"].append(sL==1); pool["S"].append(sy==1); pool["K"].append(int(r["kem"])==1)
    T=len(trees)
    exp_c = T*(n*(n-1)//2-(n-1)) if kind=="trees" else None
    print(n,dict(trees=T,chords=c,expected_chords=exp_c,bA=bA,fA=round(bA/c,4),tA=round(len(tA)/T,4),bL=bL,fL=round(bL/c,4),
        tL=round(len(tL)/T,4),bAL=bAL,tieA=tieA,tieL=tieL,sync=sync,tieL_not_twinarm=armfail,arm_m=dict(armm),exact_flags=dict(exflag)),flush=True)
    if n in (13,15) and kind=="trees":
        print("  dist",n,[(k,dist[k],round(distA[k]/dist[k],3),round(distL[k]/dist[k],3)) for k in sorted(dist)])
if pool:
    print("pooled n=10..(given) phi/OR A-L",phi(pool["A"],pool["L"]),"A-sync",phi(pool["A"],pool["S"]),"L-Kem",phi(pool["L"],pool["K"]))
