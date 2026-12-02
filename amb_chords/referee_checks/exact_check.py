# Bagimsiz hakem betigi: n<=9 butun agaclarda kesin (Q) aritmetikle teorem denetimi.
import gzip, csv, sys, itertools
import networkx as nx
from flint import fmpz_mat, fmpq_mat, fmpq, fmpz_poly, fmpq_poly
import os as _os; DATA=_os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "data")
def lap(G,n):
    L=[[0]*n for _ in range(n)]
    for a,b in G.edges():
        L[a][b]-=1;L[b][a]-=1;L[a][a]+=1;L[b][b]+=1
    return L
def adj(G,n):
    A=[[0]*n for _ in range(n)]
    for a,b in G.edges(): A[a][b]=A[b][a]=1
    return A
def mbar(H):
    # Mh = R G^{-1} R^T, commutant of H (Frobenius-orthogonal projection)
    n=len(H); N2=n*n
    K=fmpz_mat(N2,N2)
    for i in range(n):
        for j in range(n):
            r=i*n+j
            for k in range(n):
                if H[i][k]: K[r,k*n+j]+=H[i][k]
                if H[k][j]: K[r,i*n+k]-=H[k][j]
    Nb,r=K.nullspace()
    N=fmpq_mat(N2,r,[Nb[a,b] for a in range(N2) for b in range(r)])
    G=N.transpose()*N
    R=fmpq_mat(n,r,[N[i*n+i,b] for i in range(n) for b in range(r)])
    return R*G.inv()*R.transpose()
def proj_ker(M):
    # orthogonal projection onto ker M (M integer symmetric list)
    n=len(M); Mz=fmpz_mat(M); Nb,r=Mz.nullspace()
    if r==0: return fmpq_mat(n,n)
    N=fmpq_mat(n,r,[Nb[a,b] for a in range(n) for b in range(r)])
    return N*(N.transpose()*N).inv()*N.transpose()
def matpoly(p,H):
    # evaluate integer poly p (fmpz_poly) at integer matrix H
    n=len(H); Hm=fmpz_mat(H); R=fmpz_mat(n,n); P=fmpz_mat(n,n)
    for i in range(n): P[i,i]=1
    cs=p.coeffs()
    for c in cs:
        R+=P*int(c); P=P*Hm
    return [[int(R[i,j]) for j in range(n)] for i in range(n)]
def charpoly_B(m,plus):
    # B = 2I - A_m - E11 (plus=False) ; B' = 2I - A_m + E11 ; returns char poly of B (int)
    B=fmpz_mat(m,m)
    for i in range(m):
        B[i,i]=2
        if i+1<m: B[i,i+1]=-1;B[i+1,i]=-1
    B[0,0]=3 if plus else 1
    return B.charpoly()
def twin_arm(G,u,v):
    if G.degree(u)!=1 or G.degree(v)!=1: return None
    path=nx.shortest_path(G,u,v); d=len(path)-1
    if d%2: return None
    m=d//2
    for i in list(range(1,m))+list(range(m+1,d)):
        if G.degree(path[i])!=2: return None
    return m
def ent(M,i,j): return fmpq(M[i,j])
def run(n):
    rows=list(csv.DictReader(gzip.open(f"{DATA}/trees_n{n:02d}.csv.gz","rt")))
    cache={}; stats=dict(chords=0,bA=0,bL=0,tA=0,tL=0,bAL=0,mismA=0,mismL=0,valerr=0.0,
        twinleaf=0,twinleaf_ok=0,twinleaf_amb=0,arm=0,arm_ok=0,arm_amb=0,ties_L_nonarm=0,
        trees_A=set(),trees_L=set(),thmviol=0,tieA_dist=[])
    for r in rows:
        g6=r["g6"]; u=int(r["u"]); v=int(r["v"])
        if g6 not in cache:
            G=nx.from_graph6_bytes(g6.encode())
            cache[g6]=(G,mbar(adj(G,n)),mbar(lap(G,n)),lap(G,n))
        G,MA,ML,L=cache[g6]
        G1=G.copy(); G1.add_edge(u,v)
        MA1=mbar(adj(G1,n)); ML1=mbar(lap(G1,n))
        dA=ent(MA1,u,v)-ent(MA,u,v); dL=ent(ML1,u,v)-ent(ML,u,v)
        stats["chords"]+=1
        sA=(dA<0)-(dA>0); sL=(dL<0)-(dL>0)   # +1 = AMB
        if sA==1: stats["bA"]+=1; stats["trees_A"].add(g6)
        if sL==1: stats["bL"]+=1; stats["trees_L"].add(g6)
        if sA==1 and sL==1: stats["bAL"]+=1
        if dA==0: stats["tA"]+=1; stats["tieA_dist"].append(nx.shortest_path_length(G,u,v))
        if dL==0: stats["tL"]+=1
        if int(r["sA"])!=sA: stats["mismA"]+=1
        if int(r["sL"])!=sL: stats["mismL"]+=1
        for col,ex in (("PA0",ent(MA,u,v)),("PA1",ent(MA1,u,v)),("PL0",ent(ML,u,v)),("PL1",ent(ML1,u,v))):
            stats["valerr"]=max(stats["valerr"],abs(float(r[col])-float(ex.p)/float(ex.q)))
        m=twin_arm(G,u,v)
        if dL==0 and m is None: stats["ties_L_nonarm"]+=1
        if m is None: continue
        # twin-arm theorem: Delta = (1/N)[<e+,(4I-L)P_odd e+> - <e+, L P_even e+>]
        N=2*m+1
        Podd=proj_ker(matpoly(charpoly_B(m,False),L))
        Pev=proj_ker(matpoly(charpoly_B(m,True),L))   # roots of chi_{B'} = 4 - lambda_k
        Lq=fmpq_mat(L); I4=fmpq_mat(n,n); 
        for i in range(n): I4[i,i]=4
        ep=fmpq_mat(n,1); ep[u,0]=fmpq(1,2); ep[v,0]=fmpq(1,2)
        T1=(ep.transpose()*(I4-Lq)*Podd*ep)[0,0]; T2=(ep.transpose()*Lq*Pev*ep)[0,0]
        formula=(T1-T2)/N
        stats["arm"]+=1
        if formula==dL: stats["arm_ok"]+=1
        else: print("ARM FAIL",g6,u,v,m,formula,dL)
        if sL==1: stats["arm_amb"]+=1
        if m==1:
            stats["twinleaf"]+=1
            E1=proj_ker([[L[i][j]-(i==j) for j in range(n)] for i in range(n)])
            E3=proj_ker([[L[i][j]-3*(i==j) for j in range(n)] for i in range(n)])
            f2=(ent(E1,u,u)-fmpq(1,2))-ent(E3,u,u)
            if f2==dL: stats["twinleaf_ok"]+=1
            else: print("TWINLEAF FAIL",g6,u,v,f2,dL)
            if sL==1: stats["twinleaf_amb"]+=1
            if n%3 and (dL<0 or ((dL==0)!=(ent(E1,u,u)==fmpq(1,2)))): stats["thmviol"]+=1
    stats["trees"]=len(cache); stats["t_A"]=len(stats.pop("trees_A")); stats["t_L"]=len(stats.pop("trees_L"))
    print(n,stats,flush=True)
if __name__=="__main__":
    for n in range(int(sys.argv[1]),int(sys.argv[2])+1): run(n)
