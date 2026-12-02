#!/usr/bin/env python3
"""Symbolic derivation of the secular equations (sympy, exact).
Variables: t in (-1,0) with lambda = 2 - t - 1/t ; T = t^k treated as independent symbol."""
import sympy as sp
t, T, lam, x0 = sp.symbols('t T lambda x0')
LAM = 2 - t - 1/t

# --- limit equations -> cubics
def cubic_from(expr):
    # expr(t) = 0 with lambda=LAM; eliminate t via resultant with t^2 + (lam-2) t + 1 = 0
    num = sp.numer(sp.together(expr.subs(sp.Symbol('L'), LAM)))
    res = sp.resultant(sp.expand(num), t**2 + (lam-2)*t + 1, t)
    return sp.factor(res)
L = sp.Symbol('L')
h_inf   = 4 - L - t - 1/(1-L)                 # sym chord, antisym sector, vertex a_{k-1}
Phi_inf = 4 - L - 2*t - 2/(1-L)               # forked chord, vertex f=c_{k-2}
phi_inf = 3 - L - 3*t                         # hub of S(k,k,k) / Forked
psi_inf = 3 - L - t - 2/(1-L)                 # fork vertex of c-arm block (no chord)
for name,e in [('h_inf (sym)',h_inf),('Phi_inf (fork chord)',Phi_inf),('phi_inf (hub)',phi_inf),('psi_inf (fork vertex, no chord)',psi_inf)]:
    print(name, ' resultant in lambda:', cubic_from(e))

# --- exact finite-k pieces
# (i) free-leaf arm of length k, ratio x1/x0
r_leaf = (t + T**2)/(1 + t*T**2)
print('r_leaf - t =', sp.factor(sp.simplify(r_leaf - t)))
# (ii) sym: antisym sector, ratio x_{k-2}/x_{k-1} with x_j = t^-j - t^j : uses t^{k}
xj = lambda j: t**(-j) - t**j
r_sym = sp.simplify((xj(sp.Symbol('k')-2)/xj(sp.Symbol('k')-1)))
k = sp.Symbol('k', integer=True, positive=True)
r_sym_T = (T/t**2 - t**2/T)/(T/t - t/T)   # x_{k-2}/x_{k-1}, with t^{-(k-2)}=t^2/T ... careful below
# do it properly: x_{k-2} = t^{-(k-2)} - t^{k-2} = t^2/T - T/t^2 ; x_{k-1} = t/T - T/t
r_sym_T = (t**2/T - T/t**2)/(t/T - T/t)
print('t - r_sym =', sp.factor(sp.simplify(t - r_sym_T)))
# (iii) Forked hub: c-arm ratio x_{c1}/x0, chain length m=k-2 to fork vertex with virtual ratio kappa
kap = (1+L)/(1-L)
P,Q = sp.symbols('P Q')
m_ = None
# x_j = P t^j + Q t^-j, j=0..m, x_0=x0 (=1), x_{m+1} = kap x_m ; t^m = T/t^2
tm = T/t**2
sol = sp.solve([P+Q-1, P*tm*t + Q/(tm*t) - kap*(P*tm + Q/tm)],[P,Q], dict=True)[0]
r_c = sp.simplify(sol[P]*t + sol[Q]/t)
print('r_c - t =', sp.factor(sp.simplify((r_c - t).subs(L,LAM))))
# (iv) forked chord: solve with x_f = 1
Pa,Qa,Pc,Qc = sp.symbols('Pa Qa Pc Qc')
# arm a: x_{a_j}=Pa t^j + Qa t^-j, j=0..k+1 ; x_{a_{k+1}} = 1 ; t^{k+1}=T t
# arm c: x_{c_j}=Pc t^j + Qc t^-j, j=0..k-2 ; x_{c_{k-2}} = 1 ; t^{k-2}=T/t^2
eqs = [Pa+Qa-x0, Pa*T*t + Qa/(T*t) - 1, Pc+Qc-x0, Pc*T/t**2 + Qc*t**2/T - 1,
       (3-L)*x0 - ((Pa*t+Qa/t) + r_leaf*x0 + (Pc*t+Qc/t))]
s = sp.solve(eqs,[Pa,Qa,Pc,Qc,x0],dict=True)[0]
xak  = s[Pa]*T + s[Qa]/T
xck3 = s[Pc]*T/t**3 + s[Qc]*t**3/T
E = sp.factor(sp.simplify((xak + xck3 - 2*t).subs(L,LAM)))
print('E_k = x_{a_k}+x_{c_{k-3}}-2t =', E)
import pickle
pickle.dump({'r_c_minus_t': sp.factor(sp.simplify((r_c - t).subs(L,LAM))), 'E': E}, open('closed_forms.pkl','wb'))

# --- cross-check of the readable decomposition used in Appendix A, Lemma A.4 of main.tex:
# E_k = (gam_{k+1}-t) + (gam_{k-2}-t) + (alp_{k+1}+alp_{k-2})^2 / Delta_k
# gam_l = (t - t^(2l-1))/(1 - t^(2l)), alp_l = t^(l-1)(1-t^2)/(1 - t^(2l)), Delta_k = 3 - lam - rN_k - gam_{k+1} - gam_{k-2}
def gam(tl, tl2):      # tl = t^l, returns gam_l
    return (t - tl**2/t)/(1 - tl**2)
def alp(tl):
    return (tl/t)*(1 - t**2)/(1 - tl**2)
ta, tc = T*t, T/t**2          # t^(k+1), t^(k-2)
Delta = 3 - LAM - r_leaf - gam(ta, None) - gam(tc, None)
E2 = (gam(ta,None) - t) + (gam(tc,None) - t) + (alp(ta) + alp(tc))**2/Delta
print('decomposition == solved E_k :', sp.simplify(sp.together(E2 - E)) == 0)
# --- r_c readable form check: r_c - t == U (t^2-1)(t^2+t-1) / ( t [ t^3 (t^2-t-1) - U (t^2+t-1) ] ),  U = T^2
U = T**2
rc_read = U*(t**2-1)*(t**2+t-1)/(t*(t**3*(t**2-t-1) - U*(t**2+t-1)))
print('r_c readable form OK          :', sp.simplify(sp.together(rc_read - (r_c - t).subs(L, LAM))) == 0)
# psi_inf root: lambda = 2+sqrt5 <-> t = (1-sqrt5)/2
tt = (1 - sp.sqrt(5))/2
print('psi_inf(2+sqrt5)=0 :', sp.simplify((psi_inf.subs(L, LAM)).subs(t, tt)) == 0, ' lambda(t)=', sp.nsimplify(sp.simplify(LAM.subs(t, tt))))
