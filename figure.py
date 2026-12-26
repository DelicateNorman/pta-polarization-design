"""A two-center test and the equal-noise response of one latitude design."""
import numpy as np
import matplotlib.pyplot as plt
import json
from pathlib import Path
from direct import rings
d=json.loads(Path('dual.json').read_text())
def H(z):
    u=z/np.maximum(1e-30,np.abs(z))
    return np.where(np.abs(z)<1,np.polynomial.polynomial.polyval(u,[0]*3+d['amplitudes'])/d['scale'],0)
fig=plt.figure(figsize=(12,4.35))
ink='#16324B'
fig.text(.04,.88,'Local cancellation and a finite pulsar array',weight='bold',size=18,color=ink)
fig.text(.04,.794,'Left, cancellation between the two angular tests. Right, the polarization-dependent loss for 112 equal-noise pulsars.',size=11,color=ink)
ax=fig.add_axes([.02,.11,.39,.61]);ay=fig.add_axes([.44,.13,.54,.6],projection='mollweide')
y,x=np.mgrid[-1.02:1.02:540j,-1.05:2.05:808j];z=x+1j*y
p=H(z);q=H(1-z);s=np.abs(p)+np.abs(q)-np.abs(p+q)
s=np.where(np.abs(p)+np.abs(q)>0,s,np.nan)
ax.imshow(s,origin='lower',extent=[-1.05,2.05,-1.02,1.02],cmap='YlGnBu',vmin=0,vmax=4)
for j in [0,1]:
    ax.add_patch(plt.Circle((j,0),1,fill=False,ec=ink,lw=1))
    ax.scatter(j,0,s=20,color=ink)
ax.axis('off')
Y,X=np.mgrid[-np.pi/2:np.pi/2:221j,-np.pi:np.pi:411j]
t=np.sin(Y)
S=np.zeros_like(Y,dtype=complex)
for h,m in rings(112):
    w=np.sqrt(1-h*h)
    for j in range(m):
        v=2*np.pi*j/m-X
        b=w*t*np.cos(v)-np.cos(Y)*h+1j*w*np.sin(v)
        S+=((1+w*np.cos(Y)*np.cos(v)+h*t)/2)**2*(b/np.abs(b))**4
    xs=2*np.pi*np.arange(m)/m
    ay.scatter((xs+np.pi)%(2*np.pi)-np.pi,np.full(m,np.arcsin(h)),s=5,c='white',edgecolor=ink,lw=.4,zorder=3)
im=ay.pcolormesh(X,Y,np.abs(S)/2,cmap='viridis',shading='auto',vmin=0,vmax=2.2)
ay.set_xticks([]);ay.set_yticks([]);ay.spines['geo'].set_color(ink)
bar=fig.colorbar(im,cax=fig.add_axes([.576,.075,.27,.022]),orientation='horizontal',ticks=[0,.5,1,1.5,2])
bar.ax.tick_params(labelsize=9,length=2,color=ink)
fig.text(.099,.063,'Darker regions indicate stronger cancellation.',size=10,color=ink)
fig.savefig('sky.png',dpi=190)
