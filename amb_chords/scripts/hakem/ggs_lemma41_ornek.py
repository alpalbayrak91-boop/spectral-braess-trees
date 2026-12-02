#!/usr/bin/env python3
"""Exact check of the two examples in the Monotonicity paragraph (Section 6): P_3 -> K_3 and the leaf chord of K_{1,3}.
Godsil-Guo-Sobchuk (2023) Lemma 4.1: if every idempotent of L(Y) is a sum of idempotents of L(X), then Mhat_L(Y) - Mhat_L(X) is PSD.
Needs sympy.  Output: ggs_lemma41_ornek.txt"""
import sympy as sp
def idem(L):
    L=sp.Matrix(L); ev=L.eigenvects(); out={}
    for lam,mult,vecs in ev:
        Q=sp.Matrix.hstack(*[v for v in sp.GramSchmidt(vecs,True)])
        out[sp.nsimplify(lam)]=sp.simplify(Q*Q.T)
    return out
def mhat(L):
    E=idem(L); n=sp.Matrix(L).shape[0]
    M=sp.zeros(n)
    for P in E.values(): M+=P.multiply_elementwise(P)
    return sp.simplify(M),E
P3=[[1,-1,0],[-1,2,-1],[0,-1,1]]; K3=[[2,-1,-1],[-1,2,-1],[-1,-1,2]]
M0,E0=mhat(P3); M1,E1=mhat(K3)
print("idem P3",{k:v.tolist() for k,v in E0.items()}); print("idem K3",{k:v.tolist() for k,v in E1.items()})
print("F3==E1+E3:", sp.simplify(E1[3]-(E0[1]+E0[3]))==sp.zeros(3))
D=sp.simplify(M1-M0); print("Mhat P3",M0.tolist()); print("Mhat K3",M1.tolist()); print("diff",D.tolist(),"eig",D.eigenvals())
# star K_{1,3} leaf chord
def lap(n,edges):
    L=sp.zeros(n)
    for a,b in edges: L[a,a]+=1;L[b,b]+=1;L[a,b]-=1;L[b,a]-=1
    return L
S=lap(4,[(0,1),(0,2),(0,3)]); S2=lap(4,[(0,1),(0,2),(0,3),(1,2)])
Ma,Ea=mhat(S); Mb,Eb=mhat(S2)
print("star eig before",list(Ea.keys()),"after",list(Eb.keys()))
Dd=sp.simplify(Mb-Ma); print("star diff (after-before)",Dd.tolist(),"eig",Dd.eigenvals(), "entry(1,2)",Dd[1,2])
# check each idempotent of L(star) is sum of idempotents of L(star+e)
print([ [k for k in Eb] for _ in [0]])
print("E1(star)== E1'+E3':", sp.simplify(Ea[1]-(Eb[1]+Eb[3]))==sp.zeros(4))
