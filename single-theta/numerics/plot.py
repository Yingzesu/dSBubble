from pathlib import Path
ROOT = Path(__file__).resolve().parent
import json, collections, random
from fractions import Fraction as Fr
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=json.load(open(ROOT/'compare.json'))
SURF='#fcfcfb'; INK='#0b0b0b'; INK2='#52514e'; GRID='#e4e3df'
COL={'W+':'#2a78d6','W-':'#eb6834','W1':'#1baf7a'}
MK={'W+':'o','W-':'s','W1':'^'}
LAB={'W+':r'$0<\epsilon<1/2,\ \delta>0$','W-':r'$-1/2<\epsilon<0,\ \delta<-1$','W1':r'$1/2<\epsilon<1,\ \delta>0$'}
plt.rcParams.update({'font.size':10,'axes.edgecolor':INK2,'axes.labelcolor':INK,'xtick.color':INK2,'ytick.color':INK2,'text.color':INK})
fig,(a1,a2)=plt.subplots(1,2,figsize=(11.5,4.6),gridspec_kw={'width_ratios':[1,1.35]},facecolor=SURF)
for a in (a1,a2):
    a.set_facecolor(SURF); a.grid(True,color=GRID,lw=0.8); a.set_axisbelow(True)
    for s in ('top','right'): a.spines[s].set_visible(False)
# (a) regulator plane, label = worst digits over components and kinematic points
worst=collections.defaultdict(lambda:-99)
for r in R:
    k=(r['W'],r['eps'],r['dl']); worst[k]=max(worst[k],r['rel'])
for (W,e,d),w in worst.items():
    x=float(Fr(e)); y=float(Fr(d))
    a1.scatter(x,y,s=70,marker=MK[W],color=COL[W],edgecolor=SURF,linewidth=1.5,zorder=3)
    a1.annotate('%d'%int(-w),(x,y),xytext=(6,4),textcoords='offset points',fontsize=8,color=INK2)
a1.axhline(0,color=INK2,lw=0.8); a1.axvline(0,color=INK2,lw=0.8)
a1.set_xlabel(r'$\epsilon$'); a1.set_ylabel(r'$\delta$')
a1.set_title('(a) regulator points tested\nlabel: worst agreement in digits',fontsize=10,loc='left',color=INK)
# (b) digits of agreement per component
random.seed(1)
for W in COL:
    xs=[];ys=[]
    for r in R:
        if r['W']!=W: continue
        off={'W+':-0.22,'W-':0.0,'W1':0.22}[W]
        xs.append(r['f']+off+random.uniform(-0.07,0.07)); ys.append(-r['rel'])
    a2.scatter(xs,ys,s=14,marker=MK[W],color=COL[W],edgecolor='none',alpha=0.85,label=LAB[W],zorder=3)
a2.axhline(30,color=INK2,lw=1,ls='--'); a2.text(10.45,30.6,'target $10^{-30}$',ha='right',fontsize=8,color=INK2)
a2.set_xticks(range(1,11)); a2.set_xticklabels(['$f_{%d}$'%i for i in range(1,11)])
a2.set_ylim(25,56); a2.set_ylabel(r'$-\log_{10}\,|f^{\rm dir}/f^{\rm Frob}-1|$')
a2.set_title('(b) agreement per component (4 kinematic points each)',fontsize=10,loc='left',color=INK)
leg=a2.legend(loc='lower left',frameon=True,fontsize=8.5,title='regulator window',title_fontsize=8.5)
leg.get_frame().set_edgecolor(GRID); leg.get_frame().set_facecolor(SURF)
fig.tight_layout()
fig.savefig(ROOT/'numerical_check.png',dpi=170,facecolor=SURF)
print('saved')
