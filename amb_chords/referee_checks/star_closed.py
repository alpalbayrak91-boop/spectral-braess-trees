# Mh'(a,b) = 1/4 + 1/4 * sum_x E_x(g,g)^2, E_x(g,g)=2x^2/(x^2(x-1)^2+2x^2+(k-2)(x-1)^2), x roots of chi_B
from flint import fmpq_mat, fmpq
def val(k):
    C=fmpq_mat([[0,0,-(k-2)],[1,0,k],[0,1,1]])   # companion of x^3 - x^2 - kx + (k-2)
    I=fmpq_mat([[1,0,0],[0,1,0],[0,0,1]]); X=C; X2=X*X; Xm1=X-I
    q=X2*Xm1*Xm1+X2*2+Xm1*Xm1*(k-2)
    h=X2*2*q.inv(); H=h*h
    tr=sum(H[i,i] for i in range(3))
    return fmpq(1,4)+tr/4
bad=[k for k in range(3,81) if val(k)!=fmpq(k**3-4*k*k+20*k-25,2*(k**3-2*k*k+19*k-29))]
print("closed form fails for k in",bad, "; val(3)=",val(3),"val(14)=",val(14))
