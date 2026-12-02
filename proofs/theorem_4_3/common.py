"""Shared definitions: graphs, closed-form secular functions (mpmath)."""
import mpmath as mp

def spider_edges(k, forked=False):
    """vertex 0 hub; a_r = r, b_r = k+r, c_r = 2k+r (1<=r<=k)."""
    E = []
    for arm in range(3):
        prev = 0
        for r in range(1, k+1):
            v = arm*k + r
            if forked and arm == 2 and r == k:
                E.append((2*k + (k-2), v)); continue   # c_k hangs from c_{k-2}
            E.append((prev, v)); prev = v
    return 3*k+1, E
A = lambda k, r: r
B = lambda k, r: k + r
C = lambda k, r: 2*k + r
def graphs(k):
    n, S = spider_edges(k); _, F = spider_edges(k, True)
    return {'S': (n, S), 'Gs': (n, S + [(A(k,k-1), B(k,k-1))]),
            'F': (n, F), 'Gf': (n, F + [(A(k,k), C(k,k-2))])}
def laplacian(n, E):
    L = mp.zeros(n, n)
    for u, v in E:
        L[u,u] += 1; L[v,v] += 1; L[u,v] -= 1; L[v,u] -= 1
    return L

# --- closed forms; lambda = 2 - t - 1/t, t in (-1,0)
def t_of(lam):
    lam = mp.mpf(lam); s = 2 - lam
    return (s + mp.sqrt(s*s - 4))/2          # root in (-1,0) for lam>4
def rN(t, Lr):   # leaf arm of length Lr
    return (t + t**(2*Lr))/(1 + t**(2*Lr+1))
def rD(t, Lr):   # Dirichlet arm of length Lr
    return (t - t**(2*Lr+1))/(1 - t**(2*Lr+2))
def r_c_fork(t, k):   # c-arm of Forked spider seen from hub (chain to fork vertex at depth k-2)
    U = t**(2*k)
    return t + U*(t**2-1)*(t**2+t-1)/(t*(t**3*(t**2-t-1) - U*(t**2+t-1)))
def E_fork_chord(t, k):
    U = t**(2*k)
    num = -U*(t**2-1)*(-2*U**2*t**3 - 4*U**2*t**2 + U*t**6 + 2*U*t**4 + 2*U*t**3 - 2*U*t + U - t**6 + 2*t**3 + 2*t**2 - 1)
    den = t*(-U**3*t**3 - 2*U**3*t**2 + U**2*t**6 - U**2*t + U**2 - U*t**6 + U*t**5 - U + 2*t**4 + t**3)
    return num/den
# secular functions (decreasing in lambda on the relevant ranges)
def F_S(lam, k):  t = t_of(lam); lam = mp.mpf(lam); return 3 - lam - 3*rN(t, k)
def F_Gs(lam, k): t = t_of(lam); lam = mp.mpf(lam); return 4 - lam - rD(t, k-2) - 1/(1-lam)
def F_F(lam, k):  t = t_of(lam); lam = mp.mpf(lam); return 3 - lam - 2*rN(t, k) - r_c_fork(t, k)
def F_Gf(lam, k): t = t_of(lam); lam = mp.mpf(lam); return 4 - lam - 2/(1-lam) - 2*t - E_fork_chord(t, k)
def F_inf(name, lam):
    t = t_of(lam); lam = mp.mpf(lam)
    return {'S': 3-lam-3*t, 'F': 3-lam-3*t, 'Gs': 4-lam-t-1/(1-lam), 'Gf': 4-lam-2*t-2/(1-lam)}[name]
def mu_sym():  return mp.findroot(lambda m: 2*m**3-12*m**2+13*m-4, mp.mpf('4.71'))
def mu_fork(): return mp.findroot(lambda m: m**3-6*m**2+5*m-4, mp.mpf('5.18'))
