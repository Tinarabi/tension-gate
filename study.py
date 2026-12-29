"""Simulate an equal-budget experiment and render its five selectable views."""
from collections import Counter
import csv
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from gate import fit, observe, nll, prob, AREA, ENERGY, UNIT, KBT, DESIGNS

DRAWS = 300


def ensemble(name,substate):
    rows = []
    failures = Counter()
    for seed in range(1,DRAWS+1):
        try:
            rows.append(fit(*observe(name,seed,substate)))
        except ValueError as exc:
            failures[str(exc)] += 1
    covered = sum(r['low']<=AREA<=r['high'] for r in rows)/DRAWS
    return dict(success=len(rows), failures=dict(failures), coverage=covered,
                coverage_se=np.sqrt(covered*(1-covered)/DRAWS),
                bias_nm2=np.mean([r['area']-AREA for r in rows]),
                width_nm2=np.mean([r['high']-r['low'] for r in rows]),
                median_deviance=np.median([r['deviance'] for r in rows]),
                above_deviance14=sum(r['deviance']>14.067 for r in rows)/DRAWS)


def draw(name,x,k,n,f):
    # Work in the mean-tension logit and area for resolution of the ridge.
    a = np.linspace(0,max(12,1.8*f['high']),451)[:,None]
    m = np.linspace(-12,12,601)[None,:]
    g = a*x.mean()*UNIT/KBT-m
    z = 2*(nll(x,k,n,a[...,None],g[...,None])-f['loss'])
    support = z<=5.99146
    if np.any(support[-1]) or support[:,[0,-1]].any():
        raise ValueError('Grid truncates joint support')
    ia,ig = np.nonzero(support)
    t = np.linspace(5,15,301)
    band = prob(t,a[ia],g[ia,ig,None])
    fig,(ax,bx)=plt.subplots(1,2,figsize=(10,4.7),gridspec_kw={'width_ratios':[1.45,1]})
    navy,green,orange='#21324c','#12685f','#b13d0b'
    fig.subplots_adjust(left=.085,right=.97,bottom=.18,top=.76,wspace=.31)
    fig.text(.083,.91,f'Simulated   /   {name}   /   540 observations',color=navy,fontsize=17)
    fig.text(.083,.82,f"Area {f['area']:.2f} nm²    •    profile 95% interval [{f['low']:.2f}, {f['high']:.2f}] nm²",fontsize=13)
    ax.axvspan(x.min(),x.max(),color='#f6eadf')
    ax.fill_between(t,band.min(axis=0),band.max(axis=0),color='#93d7ce',alpha=.65,label='Joint envelope')
    p = prob(t) if name!='substate' else 1/(1+1/(np.exp(2*t-20)+np.exp(.5*t-4.5)))
    ax.plot(t,p,'--',color=navy,label='Generator')
    ax.plot(t,prob(t,f['area'],f['energy']),color=green,lw=2,label='Fit')
    ax.scatter(x,k/n,s=34,color=orange,zorder=4,edgecolors='white',linewidth=.65)
    ax.set(xlabel='Tension (mN/m)',ylabel='Conducting probability',xlim=(5,15),ylim=(-.04,1.04))
    ax.legend(loc='lower right',framealpha=.95,fontsize=9)
    bx.contourf(a+0*m,g,z,levels=[-.001,2.30,5.99146],colors=[green,'#93d7ce'])
    bx.contour(a+0*m,g,z,levels=[5.99146],colors=green,linewidths=.8)
    bx.scatter(f['area'],f['energy'],marker='o',color=orange,label='Estimate',zorder=4)
    if name!='substate':
        bx.scatter(AREA,ENERGY,marker='x',color=navy,label='Truth',zorder=5)
    bx.set(xlabel='Effective area (nm²)',ylabel='Zero-tension energy (kBT)',
           xlim=(-.5,max(AREA,a[ia].max())*1.1),
           ylim=(min(0,g[ia,ig].min())-2,max(ENERGY,g[ia,ig].max())*1.1))
    bx.legend(loc='upper left',frameon=False,fontsize=9)
    for panel in (ax,bx):
        panel.spines[['right','top']].set_visible(False)
    fig.savefig(name+'.png',dpi=140)
    plt.close(fig)


def run():
    data = dict(source='simulated',temperature_K=300,area_nm2=AREA,energy_kBT=ENERGY,
                example_seed=0,ensemble_seeds=[1,DRAWS],designs={})
    table = []
    for label in [*DESIGNS,'substate']:
        substate = label=='substate'
        design = 'span' if substate else label
        x,k,n=observe(design,0,substate)
        f=fit(x,k,n)
        summary=ensemble(design,substate)
        print(label,summary,flush=True)
        data['designs'][label]=dict(tension=x.tolist(),open=k.tolist(),total=n.tolist(),fit=f,mc=summary)
        table.append(dict(name=label,**summary))
        draw(label,x,k,n,f)
    with open('summary.csv','w',newline='') as stream:
        writer=csv.DictWriter(stream,fieldnames=table[0],lineterminator='\n')
        writer.writeheader()
        writer.writerows(table)
    Path('results.json').write_text(json.dumps(data,indent=2,allow_nan=False)+'\n')
    html = Path('view.in').read_text(encoding='utf8')
    Path('index.html').write_text(html.replace('RESULTS',json.dumps(data['designs'])),encoding='utf8')


if __name__=='__main__':
    run()
