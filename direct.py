"""Finite equal-noise arrays and direct antenna-pattern checks."""
import numpy as np
from math import isqrt
def need(ok):
    if not ok:raise ValueError('failed finite check')

def rings(N):
    need(type(N) is int and N>=28)
    B=N//4; J=isqrt(B//7)
    out=[]
    for sign in [1,-1]:
        for j in range(1,J+1):
            m=B*j*j//(J*J)-B*(j-1)**2//(J*J)
            M=m+(N%4 if sign==1 and j==J else 0)
            start=4*(B*(j-1)**2//(J*J))/N
            width=2*(m+M)/N
            out+= [(sign*(1-start-width*(.5-np.sqrt(M/(12*m)))),m),
                   (sign*(1-start-width*(.5+np.sqrt(m/(12*M)))),M)]
    return out

def points(A):
    v=[]
    for z,m in A:
        phi=2*np.pi*np.arange(m)/m
        s=np.sqrt(1-z*z)
        v.append(np.stack([s*np.cos(phi),s*np.sin(phi),np.full(m,z)],axis=1))
    return np.concatenate(v)

def direct(P,t,phi):
    s=np.sqrt(1-t*t)
    u,v=np.cos(phi),np.sin(phi)
    x=P[:,0]*u+P[:,1]*v
    y=P[:,1]*u-P[:,0]*v
    m=x*s+P[:,2]*t
    h=x*t-P[:,2]*s+1j*y
    # Same polarization, written via tangent angle to avoid small divisors.
    return np.sum(((1+m)/2)**2*(h/np.abs(h))**4)

def closed(z,m,t,phi):
    if z>t:
        z,t,phi=-z,-t,-phi
    J=(1-t)**2*((3*t*t+12*t+15)*z*z+4*(t+4)*z+3-4*t-t*t)/(8*(1+t)**2)
    if z==t:return m*J
    x=np.arctanh(t)-np.arctanh(z)
    Q=np.exp(-m*(x+1j*phi))
    alias=np.exp(2*x)*4*m*np.sinh(x)**2*((1+z)/(1+t))**2*Q/(1-Q)*(m/(1-Q)-1/np.tanh(x)-2*t)
    return m*J+alias
if __name__=='__main__':
    count=0
    worst=0
    for N in (28,29,30,31,112,119,450,1403,5645,14339):
        A=rings(N);P=points(A)
        need(len(P)==N)
        need(np.linalg.norm(P.sum(0))<1e-9)
        need(np.linalg.norm(P.T@P-N/3*np.eye(3))<1e-8)
        for t in [-.993,-.71,-.04,.0,.213,.823,.99999,A[0][0],A[-1][0]]:
            for phi in [.117,.4,1.456]:
                y=sum(closed(z,m,t,phi) for z,m in A)
                v=direct(P,t,phi)
                need(abs(v-y)<1.e-8)
                worst=max(worst,abs(v-y))
                count+=1
    print(count,'antenna sums agree within 1e-8 for ten sizes, all four remainders')
    print('maximum diagnostic difference below',10.**np.ceil(np.log10(worst)))
