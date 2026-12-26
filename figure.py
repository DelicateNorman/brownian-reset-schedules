"""Illustrative geometric costs. The proof uses geometric.py."""
import numpy as np
import matplotlib.pyplot as plt
from multitest import score

navy='#172F49'
green='#00786B'
rust='#B54C24'
gray='#486075'
plt.rcParams.update({'font.family':'DejaVu Sans','text.color':navy,'axes.labelcolor':gray,
                     'xtick.color':gray,'ytick.color':gray,'font.size':11})
fig=plt.figure(figsize=(11,5.15),facecolor='white')
fig.text(.065,.905,'Can varying the reset multiplier improve the search?',fontsize=19,weight='bold')
fig.text(.065,.83,'Randomizing the starting scale removes oscillations in the normalized mean at large distances.',color=gray)
a=fig.add_axes([.075,.23,.37,.45])
a.set_xlim(-.5,7.75)
a.set_ylim(-.65,1.8)
logs=[np.arange(8)*.475251,np.array([0,.15,.95,1.35,1.5,2.3,2.7,2.85])]
for i,(name,v) in enumerate(zip(['Fixed multiplier','Three durations per repeated block'],logs)):
    u=1-i
    a.text(-.4,u+.51,name,fontsize=12,weight='bold')
    dark=green if i==0 else rust
    a.plot(range(8),v*.0+u+.08,'-',color='#D4DFE5',lw=2)
    for k,logt in enumerate(v):
        a.scatter(k,u+.08,color=dark,s=56,zorder=5)
        a.text(k,u-.22,f'{np.exp(logt):.1f}',ha='center',fontsize=9)
a.text(-.4,-.63,'Successive durations if no hit, in units of the first.',fontsize=9,color=gray)
a.axis('off')
b=fig.add_axes([.575,.22,.39,.455])
qs=np.linspace(1.225,2.55,160)
costs=[score(np.array([np.log(q)]),.11)[0] for q in qs]
b.grid(axis='y',color='#DBE4E8')
b.set_axisbelow(True)
b.plot(qs,costs,color=green,lw=2.4)
b.set_xlim(1.2,2.56)
b.set_ylim(1.60,2.05)
b.set_xticks([1.25,1.5,1.75,2,2.25,2.5])
b.set_yticks([1.65,1.75,1.85,1.95,2.05])
b.set_title('Mean time divided by distance squared',fontsize=12,weight='bold',loc='left',pad=13)
b.set_xlabel('Fixed multiplier between durations')
b.scatter([np.exp(.475251)],[1.788912483],s=42,color=navy,zorder=5)
b.text(1.68,1.751,'Near 1.6084 ×   ∙   cost 1.78891',fontsize=9)
b.axhline(1.6299,ls=(0,(3,2)),color=rust,lw=1.6)
b.text(1.24,1.647,'Lower bound for all schedules   1.6299',fontsize=9,color=rust)
for s in b.spines.values():s.set_visible(False)
b.tick_params(length=0,pad=6)
fig.text(.065,.035,'Illustrative timings and numerical curve. The exact comparison with arbitrary schedules remains open.',fontsize=9,color=gray)
fig.savefig('reset.png',dpi=175)
