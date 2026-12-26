"""Uniform bounds on the limiting errors of the latitude designs."""
from flint import arb as R,ctx
from functools import lru_cache
ctx.prec=128
a=(1-1/R(3).sqrt())/2
b=1-a
c=7
def need(t):
    if not t:raise ArithmeticError('ring verification failed')

def crude(s):return 7*s*s*(-R(5)*s/7).exp()

def tails():
    # Below 0.044 for all omitted rings, including the two bulk tails.
    positive=8*crude(R(21))
    single=2*crude(7*R(11).log())
    # 7*(21 log(x))^2/x^15 <= 3087 * 0.14/x^13 for x=(offset+1)/2.
    v=R(5)/2
    negative=2*3087*R(14)/100*(v**(-13)+v**(-12)/6)
    print('tail contributions',*[d.str(6) for d in (positive,single,negative)])
    need(positive+single+negative<R(44)/1000)

@lru_cache(None)
def table(m,inward):
    values=[7*R(36)**2*(-R(108)/7).exp()]
    for k in range(36*64-1,-1,-1):
        l=R(k)/64; h=R(k+1)/64
        S=2 if k==0 else l/(l/2).sinh()
        T=(h/m).sinh()/(h/m) if m else 1
        r=1 if k==0 else (1-(-l).exp())/l
        d=1-(-h).exp()
        if m==0:
            B=S**2*(1-d/h+(-l/2).exp()*r/2)
        elif m==119:
            B=(2*h/m).exp()*(S*T)**2*(1-d/h+(-l/2).exp()*r/2+3*d/m)
        else:
            x=l/m; y=h/m
            left=1 if k==0 else x/x.tanh()
            right=y/y.tanh()
            H=R(left).union(right)
            E=(d/h).union(r)
            def polar(sign):
                V=(H+2*sign*x.union(y))*E
                return (S*T)**2*(2*(y if sign>0 else -x)).exp()*(abs(1-V)+abs(V)*(-l/2).exp()/2)
            B=polar(-1) if inward else polar(1).max(polar(-1))
        values.append(values[-1].max(B))
    return values[::-1]

def envelope(s,m,inward=False):
    index=min(36*64,max(0,int(float(s.lower())*64)))
    while index and not s>=R(index)/64:index-=1
    return table(min(m,119),inward)[index]

def D(x,zone):
    if zone==2:
        d,e=D(1-x,0)
        return d,-e
    t=0 if zone==0 else x-a
    return (t-x*x)/2,t*t/2-x*x*x/3

def fixed(n,l,r,x,zone):
    p=2*n-1
    z=(n-1)**2+p*x
    u=z/p**2
    d,e=D(x,zone)
    radial=R(0) if n==1 and zone==0 else 4*c*abs(d/u-3*e/(2*p*u*u))
    value=radial
    for j in range(1,n+4):
        m=c*(2*j-1)
        for v in (a,b):
            w=(j-1)**2+(2*j-1)*v
            lo=(n-1)**2+p*l
            hi=(n-1)**2+p*r
            if hi<w:s=m/2*(w/hi).log()
            elif lo>w:s=m/2*(lo/w).log()
            else:s=R(0)
            value+=envelope(s,m,j<n)
    return value

def large(x,zone,Y):
    y=R(0).union(R(1)/23) if Y else R(0)
    u=(1-y)**2/4+y*x
    d,e=D(x,zone)
    value=4*c*abs(d/u-3*y*e/(2*u*u)) if Y else 32*c*abs(d)
    for k in range(-3,4):
        tau=1+2*k*y
        for v in (a,b):
            h=k+(k*k-k)*y+tau*v-x
            s=c*tau*abs(h)/(2*u+y*h)
            value+=envelope(s,119 if Y else 0)
    return value

def check(resolution=1024):
    tails()
    maxima=[R(0) for _ in range(13)]
    for v,(lo,hi) in enumerate(((0,a),(a,b),(b,1))):
        for i in range(resolution):
            l=lo+(hi-lo)*i/resolution
            r=lo+(hi-lo)*(i+1)/resolution
            x=l.union(r)
            row=[fixed(n,l,r,x,v) for n in range(1,12)]
            row+=[large(x,v,True),large(x,v,False)]
            maxima=[p.max(q) for p,q in zip(maxima,row)]
    for i,w in enumerate(maxima):print('zone',i+1,'bound before tails',w.upper().str(9))
    bounds=[7042, 5825, 5379, 5242, 5191, 5165, 5146, 5132, 5215, 5294, 5282, 6118, 7553]
    need(all(w*1000<v for w,v in zip(maxima,bounds,strict=True)))
    need(all(u+R(44)/1000<R(38)/5 for u in maxima))
if __name__=='__main__':check()
