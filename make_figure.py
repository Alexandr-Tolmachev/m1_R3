"""Render the projection of neighbor directions and the directional supports in Fig. 1."""
from pathlib import Path
import math
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from verify import load_points

base = Path(__file__).resolve().parent
scale,d,h,layers = load_points(base/'data/hcp.txt.gz')
p = np.array([(x,y,z) for z,poly in layers for x,y in poly],dtype=float)
p *= np.array([1,math.sqrt(3),math.sqrt(6)])/scale
triple = np.deg2rad([30,150,270])
xy = np.column_stack([np.cos(triple),np.sin(triple)])/math.sqrt(3)
up = np.column_stack([xy,np.full(3,math.sqrt(2/3))])
down = up.copy(); down[:,2] *= -1
az = np.arange(6)*math.pi/3
ring = np.column_stack([np.cos(az),np.sin(az),np.zeros(6)])
normals=np.vstack([ring,up,down])
q=math.sqrt(3/11); a=7*q/8
theta=np.linspace(34,77,220)
radians=np.deg2rad(theta)
w=np.column_stack([-np.cos(triple[0])*np.cos(radians),-np.sin(triple[0])*np.cos(radians),np.sin(radians)])
# Evaluate supports of the projected point cloud. Plotting is illustrative.
horizontal = p[:,:2]@np.array([-np.cos(triple[0]),-np.sin(triple[0])])
new = [np.max(horizontal*np.cos(t)+p[:,2]*np.sin(t)) for t in radians]
mu=np.max(normals@w.T,axis=0)
ball=np.where(mu/2<=a,.5,a*mu+math.sqrt(.25-a*a)*np.sqrt(np.maximum(0,1-mu**2)))
apex = np.maximum(ball, q*np.max(-np.vstack([up,down])@w.T,axis=0))
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42})
fig,axes=plt.subplots(1,3,figsize=(7.4,2.52),gridspec_kw={'width_ratios':[1,1,2.15]},layout='constrained')
for ax,title,below in zip(axes[:2],('FCC site','HCP site'),(-xy,xy)):
    ax.plot(*np.vstack([ring[:,:2],ring[0,:2]]).T,color='#9eabb4',lw=.85)
    ax.scatter(*ring[:,:2].T,s=14,c='#677782')
    ax.scatter(*xy.T,marker='^',s=73,facecolors='none',edgecolors='#216e86',linewidths=1.5)
    ax.scatter(*below.T,marker='o',s=14,c='#bb481b')
    ax.scatter(0,0,marker='+',s=24,c='black')
    ax.set_aspect('equal'); ax.set_title(title,fontsize=10); ax.axis('off')
ax=axes[2]
ax.plot(theta,new,color='#216e86',lw=2,label='HCP witness')
ax.plot(theta,apex,color='#bb481b',ls='--',lw=1.6,label='Six-apex hull')
ax.axhline(q,color='#474747',ls=':',lw=1.2,label='Swept-body upper bound')
ax.set_xlabel('Elevation (degrees)'); ax.set_ylabel('Support');ax.set_xlim(34,77)
ax.grid(axis='y',alpha=.25);ax.spines[['right','top']].set_visible(False)
ax.legend(loc='lower center',fontsize=7,frameon=False)
fig.savefig(base/'neighbor-support.pdf',metadata={'Author':'','Title':'Neighbour configurations and support functions'})
