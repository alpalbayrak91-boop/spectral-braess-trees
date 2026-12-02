#!/usr/bin/env python3
"""HAKEM (2026-12-02): Onerme 1 ve 2 kapali formullerinin kesin aritmetikle sinanmasi.
Kesin Mbar: qbraess.mbar_exact_sym (komutant izdusumu, Q uzerinde).
Calistir: nice -n 19 venv/bin/python hakem/hakem_aileler.py
"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from flint import fmpq
from qbraess import mbar_exact_sym

def A_of(n, edges):
    A = [[0]*n for _ in range(n)]
    for a, b in edges: A[a][b] = A[b][a] = 1
    return A
def L_of(A):
    n = len(A); return [[(sum(A[i]) if i == j else -A[i][j]) for j in range(n)] for i in range(n)]
def M(H, u, v): return mbar_exact_sym(H)[u, v]

ok = True
print("Onerme 1: P_n uc-uc -> C_n komsu")
for n in range(3, 15):
    P = [(i, i+1) for i in range(n-1)]; C = P + [(0, n-1)]
    AP, AC = A_of(n, P), A_of(n, C)
    a0, a1 = M(AP, 0, n-1), M(AC, 0, n-1)
    l0, l1 = M(L_of(AP), 0, n-1), M(L_of(AC), 0, n-1)
    fa0 = fmpq(3, 2*(n+1)); fl0 = fmpq(3*n-2, 2*n*n)
    f1 = fmpq(n-2, n*n) if n % 2 == 0 else fmpq(n-1, n*n)
    good = (a0 == fa0 and l0 == fl0 and a1 == f1 and l1 == f1 and a1 < a0 and l1 < l0)
    ok &= good
    print(f" n={n:2d} A {a0} -> {a1}   L {l0} -> {l1}   formul_uyumu={good}")
print("Onerme 2: K_{1,k} iki yaprak")
for k in range(2, 13):
    n = k+1; S = [(0, i) for i in range(1, n)]
    AS = A_of(n, S); AS1 = A_of(n, S + [(1, 2)])
    a0, a1 = M(AS, 1, 2), M(AS1, 1, 2)
    l0, l1 = M(L_of(AS), 1, 2), M(L_of(AS1), 1, 2)
    fa0 = fmpq(3, 2*k*k)
    fa1 = fmpq(k**3-4*k**2+20*k-25, 2*(k**3-2*k**2+19*k-29))
    fl0 = fmpq(2*k*k+2*k+2, k*k*(k+1)**2)
    fl1 = fl0 + fmpq(1, 2) - fmpq(1, k)
    if k >= 3:
        good = (a0 == fa0 and a1 == fa1 and l0 == fl0 and l1 == fl1 and a1 >= fmpq(1, 3) and a1 > a0 and l1 > l0)
    else:
        good = (a0 == fa0 and l0 == fl0 and a1 < a0 and l1 < l0)  # P3 istisnasi
    ok &= good
    print(f" k={k:2d} A {a0} -> {a1}   L {l0} -> {l1}   formul_uyumu={good}")
print("HEPSI_TAMAM" if ok else "UYUMSUZLUK VAR")
