import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import numpy as np
fig,ax=plt.subplots(figsize=(16,12));fig.subplots_adjust(0,0,1,1)
ax.set(xlim=(0,16),ylim=(0,12));ax.axis('off')
ink='#172638'; red='#a32743'; grey='#52677b'; blue='#2b659d'; brown='#986421'
def put(x,y,s,z=13,c=ink,ha='left'):ax.text(x,y,s,fontsize=z,color=c,ha=ha,va='center')
def line(a,b,k):
    a,b=np.array(a),np.array(b);v=b-a;n=np.array([-v[1],v[0]])/np.linalg.norm(v)
    t=np.linspace(0,1,330);w=a+t[:,None]*v
    if k=='v':w+=.040*np.sin(2*np.pi*round(7*np.linalg.norm(v))*t)[:,None]*n
    ax.plot(*w.T,c={'v':blue,'l':ink,'c':brown,'a':grey}[k],lw=1.6,ls={'c':':','a':'--'}.get(k,'-'))
def node(z,mark=False):
    ax.add_patch(Circle(z,.055,facecolor='white' if mark else ink,edgecolor=red if mark else ink,lw=1.6,zorder=5))
# Every displayed amplitude is in the common prefactor printed with all factors.
anti=r'\lambda^{\ddagger-,A}'
danti=r'(\partial_{+\dot a}\lambda^{\ddagger-,A})c^BV_+^{\dot a C}'
dc=anti+r'(\partial_{+\dot a}c^B)V_+^{\dot a C}'
dv=anti+r' c^B\partial_{+\dot a}V_+^{\dot a C}'
def panel(x,y,kind,title,terms):
    m=(x+1.64,y+.42);b=(x+.44,y-.61);f=(x+2.86,y-.61)
    mx={'fermion':(x+1.04,y-.095),'ghost':(x+1.65,y-.61),'vector':(x+2.25,y-.095)}.get(kind)
    for e,k in [((m,b),'l'),((b,f),'c'),((f,m),'v')]:line(*e,k)
    line(b,(x+.11,y-.83),'a');put(x+.025,y-.96,r'$\lambda^{\ddagger-}$',11,grey)
    line(f,(x+3.19,y-.83),'c');put(x+3.19,y-.96,r'$c$',11,brown)
    node(m,True);node(b);node(f)
    if mx is not None:
        node(mx)
        endpoint={'fermion':(x+.64,y+.13),'ghost':(x+1.65,y-1.01),'vector':(x+2.66,y+.13)}[kind]
        line(mx,endpoint,'v')
        put(endpoint[0],endpoint[1]+(.11 if kind!='ghost' else -.12),r'$V$',11,blue,'center')
    else:
        line(m,(x+1.16,y+.68),'v');put(x+1.04,y+.73,r'$V$',11,blue)
    put(x+.01,y+1.00,title,16)
    marked={'nonlinear':r'$\bar f_{++}^{(2)}(-2i\Gamma^m\hat\partial_m\lambda_+)/8$',
            'connection':r'$\bar f_{++}^{(1)}(-2igC\hat V_m\Gamma^m\lambda_+)/8$'}.get(kind,
             r'$\bar f_{++}^{(1)}(-2i\Gamma^m\hat\partial_m\lambda_+)/8$')
    put(x+3.42,y+.53,marked,11.2,red)
    if kind=='fermion':put(x+3.42,y+.19,r'$\frac{g}{2} C\bar\lambda\gamma^\mu V_\mu\lambda$',12.0)
    if kind=='ghost':put(x+3.42,y+.19,r'$+gC(\partial^\mu c^\prime)V_\mu c$ on the ghost edge',11.2)
    if kind=='vector':put(x+3.42,y+.19,r'$gC(\partial_\mu V_\nu)V^\mu V^\nu$',11.8)
    put(x-.05,y-1.24,r'$+g Cc\lambda\lambda^{\ddagger-}$',11.0)
    put(x+2.51,y-1.24,r'$+g C(\partial^\mu c^\prime)V_\mu c$',11.0)
    for i,formula in enumerate(terms):put(x+3.42,y-.27-i*.35,'$'+formula+'$',13.8,red)
put(.39,11.65,r'BMHV $s_1(bb)$: one exterior vector with $c,\lambda^{\ddagger-}$',24)
put(.39,11.19,r'Pure $\mathcal{N}=1$ SYM, $d=4-2\epsilon$. Third order in $g$, coefficient of the chosen rigid supercharge ghost.',14,grey)
put(.39,10.71,r'Each displayed amplitude multiplies $-ig^3 C_{\mathrm{adj}} C_{ABC}/[96(4\pi)^2]$.',14)
panel(.50,9.26,'fermion','Vector attached to the gaugino line',[r'-2'+dc])
panel(8.31,9.26,'ghost','Vector attached to the ghost line',[dc])
panel(.50,6.66,'vector','Cubic gauge vertex',[r'2'+danti,r'{}+'+dc+r'+6'+dv])
panel(8.31,6.66,'nonlinear','Nonlinear curvature at the source',[r'-2'+danti,r'{}+2'+dc])
panel(.50,4.06,'connection','Hat connection at the source',[r'-6'+dv])
put(8.35,4.97,'Sum of all five diagram families',16)
put(8.35,4.31,r'$-\frac{ig^3 C_{\mathrm{adj}} C_{ABC}}{48(4\pi)^2}$',19,red)
put(8.35,3.70,'$'+dc+'$',17,red)
put(8.35,3.16,'Derivatives on the antifield and vector cancel.',13,grey)
ax.plot([.38,15.6],[2.53,2.53],c='#cbd8e5',lw=1)
put(.38,2.11,r'$\bar f_{++}^{(1)}=\partial_{+\dot a}V_+^{\dot a}$,  $\bar f_{++}^{(2),A}=\frac{g}{2}C^A{}_{BC}V^B_{+\dot a}V^{\dot a C}_+$.  $\Gamma^m$ is a hat Clifford generator.',13,grey)
put(.38,1.62,r'$C_{ABC}$ are the structure constants; $C_{\mathrm{adj}}$ is the adjoint Casimir. Color contractions at the vertices follow the action.',13,grey)
put(.38,1.17,'Red open circle: marked composite source. Wavy: vector. Solid: Majorana gaugino. Dotted brown: Faddeev–Popov ghost.',13,grey)
put(.38,.71,'The sum is the local off-shell coefficient. No derivative has been dropped using zero transfer or integration by parts.',13,grey)
fig.savefig('bmhv-bb-final-one-vector-labelled.png',dpi=145,facecolor='white')
