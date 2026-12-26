"""Ball integration of a two-center angular dual bound."""
from flint import arb as R,acb as C,ctx
from pathlib import Path
import json,sys
ctx.prec=128

def need(ok):
    if not ok:raise ValueError('invalid or inconclusive certificate')

def validate(data):
    need(type(data) is dict and set(data)=={'amplitudes','scale','grid','target'})
    a=data['amplitudes']
    d=data['scale']
    m=data['grid']
    t=data['target']
    need(type(d) is int and d>0 and type(m) is int and 10<=m<=1024)
    need(type(t) is list and len(t)==2 and all(type(k) is int and k>0 for k in t))
    need(2*t[0]>t[1])
    need(type(a) is list and 2<=len(a)<=32 and all(type(i) is int for i in a))
    need(a[1]==d)
    for j,b in enumerate((3,15,76)):
        need(sum(abs(v)*k**j for k,v in enumerate(a,3))<=d*b)
    return a,d,m,R(t[0])/t[1]

def bound(data):
    a,d,m,target=validate(data)
    def poly(z):
        v=C(0);w=C(0)
        for k in reversed(range(len(a))):
            v=v*z+a[k]
            w=w*z+(k+3)*a[k]
        s=z*z*z/d
        return s*v,C(0,1)*s*w
    total=R(0)
    dy=R(1)/m
    for part,(lo,hi) in enumerate([(0,R.pi()/3),(R.pi()/3,R.pi()/2),(R.pi()/2,R.pi())]):
        dx=(hi-lo)/m
        remainder=(6500*dx**2+650*dy**2)/24+1950*dx*dy/16
        for j in range(m):
            x=lo+(R(2*j+1)/2)*dx
            s,c=x.sin(),x.cos()
            z=C(c,s)
            f,g=poly(z)
            if part==2:
                total+=dx*((abs(f)**2+abs(g)**2*dx**2/12).sqrt()/2+38*dx**2/24)
                continue
            r=1/(2*c) if part==0 else 2*c
            u=r*s/c if part==0 else -2*s
            if part==1:
                A=(1-r*r)*f/2
                B=(1-r*r)*g/2-r*u*f
                total+=dx*((abs(A)**2+abs(B)**2*dx**2/12).sqrt()+140*dx**2/24)
            for i in range(m):
                y=R(2*i+1)*dy/2
                w=1-z*r*y
                F,H=poly(w/abs(w))
                P=f+F
                Q=g+H*(-z*C(u,r)*y/w).imag
                S=H*(-z*r/w).imag
                A=r*r*y*P
                B=(2*r*u*P+r*r*Q)*y
                D=r*r*(P+y*S)
                total+=dx*dy*((abs(A)**2+(abs(B)**2*dx**2+abs(D)**2*dy**2)/12).sqrt()+remainder)
    need(4*total*target<R.pi())
    print('quarter integral at most',total.str(12))
    print('lower bound exceeds',target.str(12))
    return R.pi()/(4*total)
if __name__=='__main__':
    src=Path(sys.argv[1] if len(sys.argv)>1 else 'dual.json')
    bound(json.loads(src.read_text()))
