#!/usr/bin/env python3
"""Star K_{1,k} + ab, adjacency walk: symbolic value of Mbar(a,b) = 1/4 + (1/4) sum_theta (2 theta^2/q(theta))^2,
sum over the roots of chi_B = x^3 - x^2 - k x + (k-2), q(x) = x^2 (x-1)^2 + 2 x^2 + (k-2)(x-1)^2
(norm of the quotient eigenvector (theta(theta-1), sqrt2 theta, sqrt(k-2)(theta-1))). Computed in Q(k)[x]/(chi_B)
via inverse mod chi_B and Newton power sums; prints the closed form and its difference from the stated one."""
import sympy as sp
k,x=sp.symbols('k x')
chi=sp.Poly(x**3-x**2-k*x+(k-2),x,domain=sp.QQ.frac_field(k))
d=chi.diff(x)
# inverse of chi' modulo chi
s,t,g=sp.gcdex(d.as_expr(),chi.as_expr(),x)  # s*d + t*chi = g
g=sp.simplify(g); inv=sp.Poly(sp.simplify(s/g),x,domain=chi.domain)
q=sp.Poly(x**2*(x-1)**2+2*x**2+(k-2)*(x-1)**2,x,domain=chi.domain)
sq,tq,gq=sp.gcdex(q.rem(chi).as_expr(),chi.as_expr(),x)
qinv=sp.Poly(sp.simplify(sq/gq),x,domain=chi.domain)
y2=(sp.Poly(2*x**2,x,domain=chi.domain)*qinv).rem(chi)
el=(y2*y2).rem(chi)
# trace of multiplication by el in Q(k)[x]/(chi): use power sums
c=el.all_coeffs()[::-1]
p0=3; e1=1; # roots sum = 1
# Newton: p1=e1, p2=e1^2-2e2 ; chi = x^3 - e1 x^2 + e2 x - e3 with e1=1, e2=-k, e3=-(k-2)
e2=-k; e3=-(k-2)
p1=e1; p2=e1*p1-2*e2
tr=sp.simplify(c[0]*p0+(c[1] if len(c)>1 else 0)*p1+(c[2] if len(c)>2 else 0)*p2)
M=sp.factor(sp.Rational(1,4)+tr/4)
print(M)
print(sp.simplify(M-(k**3-4*k**2+20*k-25)/(2*(k**3-2*k**2+19*k-29))))
