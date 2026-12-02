#!/usr/bin/env python3
"""Interval re-check of the numerical constants used in the hand-checkable ('crude') bounds of Appendix A.4 (main.tex)."""
from mpmath import iv
iv.dps = 40
def tpt(l):
    l = iv.mpf(l); s = 2 - l; return (s + iv.sqrt(s*s - 4))/2
def show(n, v): print(f"{n:55s} {iv.nstr(v, 8)}")
# S on [4.4, 9/2]
t44 = tpt('4.4'); show('t(4.4)', t44); show('|t(4.4)|^2', t44**2)
show('f_inf_S(4.4) = 3-4.4-3t', 3 - iv.mpf('4.4') - 3*t44)
show('3*|t(4.4)|^6 (k=3 error term)', 3*t44**6)
# F on [4.4, 4.6]
t46 = tpt('4.6'); show('t(4.6)', t46)
show('f_inf_F(4.6)', 3 - iv.mpf('4.6') - 3*t46)
T = iv.mpf([t44.a, t46.b])
q = (T + iv.mpf(1)/2)**2 - iv.mpf(5)/4; show('t^2+t-1 = (t+1/2)^2-5/4 on t([4.4,4.6])', q)
# p(t) = t^3(t^2-t-1): evaluate on a fine grid of subintervals for a rigorous minimum
N = 400; pmin = None
for i in range(N):
    ti = iv.mpf([t44.a + (t46.b - t44.a)*i/N, t44.a + (t46.b - t44.a)*(i+1)/N])
    p = ti**3*(ti**2 - ti - 1); pmin = p.a if pmin is None else min(pmin, p.a)
show('min t^3(t^2-t-1) on t([4.4,4.6])', iv.mpf(pmin))
cF = (1 - t46**2)*iv.mpf(5)/4/(abs(t46)*pmin)   # |t^2+t-1| <= 5/4, 1-t^2 <= 1-t(4.6)^2, |t| >= |t(4.6)|
show('|r_c - t|/U  <=  (1-t(4.6)^2)(5/4)/(|t(4.6)| min p)', cF); show('1-t(4.6)^2', 1-t46**2)
show('total constant 2 + that', 2 + cF)
show('(2+c)*|t(4.4)|^(2k) at k=5', (2+cF)*t44**10); show('(2+c)*|t(4.4)|^(2k) at k=6', (2+cF)*t44**12)
# F+ on [5, 5.4]
t5 = tpt(5); t54 = tpt('5.4'); show('t(5)', t5); show('t(5.4)', t54)
show('phi_inf(5) = 3-5-3t(5)  (upper bound for Delta_k)', 3 - 5 - 3*t5)
a = abs(t5)
c = a**7 + a + (1 + a**3)**2/abs(3 - 5 - 3*t5)
show('constant |t|^7+|t|+(1+|t|^3)^2/0.854 at |t|=|t(5)|', c)
show('f_inf_F+(5)', 4 - 5 - 2*t5 + iv.mpf(2)/4); show('f_inf_F+(5.4)', 4 - iv.mpf('5.4') - 2*t54 + 2/(iv.mpf('5.4') - 1))
show('|t(5)|^2', t5**2); show('c*|t(5)|^2 (k=4)', c*t5**2)
# S+ : f_inf(9/2)
show('f_inf_S+(9/2) = 4-4.5+0.5+1/3.5', 4 - iv.mpf('4.5') + iv.mpf('0.5') + 1/iv.mpf('3.5'))
# lambda_2 constant
show('50 pi^2', 50*iv.pi**2)
