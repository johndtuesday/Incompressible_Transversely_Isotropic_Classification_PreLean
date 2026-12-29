"""The circular fiber cut by the positive Cauchy disk in Section 48.8."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Wedge,Circle,Polygon
import numpy as np
plt.rcParams.update({'font.family':'DejaVu Serif','mathtext.fontset':'cm','pdf.fonttype':42,'axes.unicode_minus':False})
ink='#203751';teal='#006f70';rust='#a74220';gold='#ac6006';left='#fcefe7';right='#e3f2f1'
fig,(a,b)=plt.subplots(1,2,figsize=(7.2,2.51))
fig.subplots_adjust(left=.01,right=.99,top=.845,bottom=.015,wspace=.04)
for ax,title in [(a,'Along the circular fiber'),(b,'Face of the disk')]:
    ax.axis('off');ax.set_aspect('equal')
    ax.set(xlim=(-1.66,1.66),ylim=(-1.02,1.02))
    ax.set_title(title,fontsize=11,fontweight='bold',color=ink,pad=5)
def text(ax,x,y,s,col=ink,sz=10):
    ax.text(x,y,s,ha='center',va='center',color=col,fontsize=sz)
def segment(ax,x,y,c,style='-',lw=1.4):
    ax.plot(x,y,style,color=c,lw=lw,solid_capstyle='round')
def arrow(ax,p,q):
    ax.annotate('',xy=q,xytext=p,arrowprops=dict(arrowstyle='-|>',color=ink,shrinkA=0,shrinkB=0,lw=1.25))
a.fill_between([-1.5,0],-1,1,color=left)
a.fill_between([0,1.5],-1,1,color=right)
segment(a,[0,0],[-1,1],teal,'--',1.05)
for sign in [1,-1]:
    ell=sign*np.linspace(0,1.21,200)
    theta=np.pi/4-ell/(3*np.sqrt(2))
    x=3*np.sqrt(2)*np.cos(theta)-3;z=3-3*np.sqrt(2)*np.sin(theta)
    assert np.max(abs((x+3)**2+(z-3)**2-18))<1e-13
    assert (np.sign(x[1:])==sign).all() and (np.sign(theta[1:]-np.pi/4)==-sign).all()
    segment(a,x,z,gold,'-' if sign>0 else '--',2.2)
v=.88/np.sqrt(2)
segment(a,[-v,v],[v,-v],ink)
for sign in [-1,1]:a.scatter([-v*sign],[v*sign],s=18,color=ink,zorder=7)
text(a,-.80,.59,r'$P_+$');text(a,.83,-.59,r'$P_-$')
text(a,-1.03,.05,'Other side',rust,9.5);text(a,1.02,.05,'Given side',teal,9.5)
text(a,-.18,-.8,r'$s=0$',teal);text(a,.92,-.82,'Disk edge-on',ink,9)
arrow(a,[0,0],[.51,.51]);text(a,.33,.6,r'$N$',ink,11)
arrow(a,[-1.31,.44],[-1.31,.78]);text(a,-1.15,.72,r'$z$')
arrow(a,[-1.31,.44],[-.99,.44]);text(a,-1,.31,r'$x$')
b.add_patch(Wedge((0,0),.88,90,270,fc=left));b.add_patch(Wedge((0,0),.88,-90,90,fc=right))
b.add_patch(Circle((0,0),.88,fill=False,ec=ink,lw=1.25))
segment(b,[0,0],[-.88,.88],teal,'--',1.05)
segment(b,[-.88,.88],[0,0],ink,'-',.88)
b.scatter([-.88,.88],[0,0],s=18,color=ink,zorder=7)
text(b,-1.13,0,r'$P_+$');text(b,1.13,0,r'$P_-$')
text(b,-.39,.29,r'$s>0$',rust,11);text(b,.39,.29,r'$s<0$',teal,11)
text(b,-.38,-.25,'Other',rust);text(b,.38,-.25,'Given',teal)
for ax in (a,b):
    ax.scatter([0],[0],s=40,c=gold,ec='white',lw=.75,zorder=9)
fig.savefig(Path(__file__).resolve().parents[1]/'figures'/'crosscut.pdf',bbox_inches='tight',pad_inches=.035,metadata={'CreationDate':None,'ModDate':None})
