"""Separate algebraic and numerical tests of both sides of the bound."""
from pathlib import Path
import json
import numpy as np
import sympy as sy
from scipy.special import roots_legendre

def need(t):
    if not t:raise ArithmeticError('second check failed')

# Derive the ring coefficients by expanding the rational function in longitude.
z,t,w,r,xi,M=sy.symbols('z t w r xi M')
G=sy.Poly((r*xi-w)**2*(xi+w*r)**4,xi)
T=1/((1+r*r)**2*(1+w*w)**2)
def harmonic(j,last):
    return T/r**2*sum((j+3-k)*(w/r)**(2-k)*G.nth(k) for k in range(last+1))
J=sy.factor(harmonic(0,2))
B=sy.factor(harmonic(M,6))
sub={w**2:(1-t)/(1+t),r**2:(1-z)/(1+z)}
mean=(1-t)**2*((3*t*t+12*t+15)*z*z+4*(t+4)*z+3-4*t-t*t)/(8*(1+t)**2)
need(sy.factor(J.subs(sub,simultaneous=True)-mean)==0)
D=(r*r-w*w)**2/(r*r*w*w)
ratio=r*r/(1+r*r)**2*(1+w*w)**2/(w*w)
need(sy.factor(B-D*ratio*(M-(r*r+w*w)/(r*r-w*w)-2*(1-w*w)/(1+w*w)))==0)
jump=4*(z-t)/(1-t*t)-12*t*(z-t)**2/(1-t*t)**2
need(sy.factor(mean-mean.subs({z:-z,t:-t},simultaneous=True)-jump)==0)
print('ring mean, high harmonics and quadratic jump checked symbolically')

# Evaluate the integral in Cartesian strips, splitting at the lens boundary.
data=json.loads(Path('dual.json').read_text())
def h(z):
    s=z/np.abs(z)
    return np.polynomial.polynomial.polyval(s,[0]*3+data['amplitudes'])/data['scale']
def integral(n):
    q,v=roots_legendre(n)
    q=(q+1)/2;v=v/2
    value=0
    for low,length in [(-1,1),(0,.5)]:
        x=low+length*q
        top=np.sqrt(1-x*x)
        mid=np.sqrt((2*x-x*x).clip(min=0))
        for ymin,ymax,both in [(0,mid,True),(mid,top,False)]:
            if low<0 and both:continue
            y=ymin+(ymax-ymin)*q[:,None]
            Z=x+1j*y
            f=h(Z)
            if both:f+=h(1-Z)
            value+=length*((v@np.abs(f))*(ymax-ymin))@v
    return value
I=[integral(n) for n in [180,360,720]]
need(max(I)-min(I)<2e-5 and 1.243<I[-1]<1.245)
print('direct quadrature of quarter integral',round(I[-1],6))
