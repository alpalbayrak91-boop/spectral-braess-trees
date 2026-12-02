import sys; import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import networkx as nx
from flint import fmpq
from exact_check import mbar, adj, lap
def M(G,H): n=G.number_of_nodes(); return mbar(H(G,n))
bad=0
for n in range(3,17):
    P=nx.path_graph(n); C=P.copy(); C.add_edge(0,n-1)
    a0=fmpq(M(P,adj)[0,n-1]); l0=fmpq(M(P,lap)[0,n-1]); a1=fmpq(M(C,adj)[0,n-1]); l1=fmpq(M(C,lap)[0,n-1])
    ok = a0==fmpq(3,2*(n+1)) and l0==fmpq(3*n-2,2*n*n) and a1==l1==(fmpq(n-1,n*n) if n%2 else fmpq(n-2,n*n)) \
         and (l0-l1)==(fmpq(1,2*n) if n%2 else fmpq(n+2,2*n*n))
    bad+= not ok
    print("path",n,a0,l0,a1,l1,ok)
for k in range(2,15):
    S=nx.star_graph(k)  # centre 0, leaves 1..k
    S1=S.copy(); S1.add_edge(1,2)
    dL=fmpq(M(S1,lap)[1,2])-fmpq(M(S,lap)[1,2]); a0=fmpq(M(S,adj)[1,2]); a1=fmpq(M(S1,adj)[1,2])
    cf=fmpq(k**3-4*k*k+20*k-25,2*(k**3-2*k*k+19*k-29))
    print("star",k,"dL",dL,"exp",fmpq(1,2)-fmpq(1,k),"A0",a0,"exp",fmpq(3,2*k*k),"A1",a1,">=1/3",a1>=fmpq(1,3),"closedform",a1==cf)
