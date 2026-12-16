"""Build the anonymous article's five vector figures and reported rows.
No output depends on a network connection or stochastic plot sampling.
Usage: python -B exhibits.py ../adaptive_panel --out ./figures
"""
from pathlib import Path
from math import comb
from fractions import Fraction
import argparse, csv, json
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ink='#122c3b'; muted='#526776'; grid='#dce5e9'; sky='#ceebed'
teal='#006d73'; orange='#b54815'; blue='#3c5e9c'; soft='#eee5d5'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':9.4,'text.color':ink,
    'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,
    'axes.spines.bottom':False,'axes.labelcolor':ink,'axes.edgecolor':grid,
    'xtick.color':muted,'ytick.color':muted,'xtick.major.size':0,'ytick.major.size':0,
    'axes.titleweight':'semibold','axes.titlesize':10.,'axes.titlecolor':ink,
    'legend.frameon':False,'pdf.fonttype':42,'pdf.use14corefonts':False,
    'svg.hashsalt':'sensor-panel','savefig.facecolor':'white'})
def save(fig,out,name):
    fig.savefig(out/(name+'.pdf'),metadata={'CreationDate':None,'ModDate':None,
                  'Creator':'Finite-panel calculation','Title':name})
    plt.close(fig)

def csvrows(path):
    with path.open(encoding='utf8',newline='') as f: return list(csv.DictReader(f))

def schematic(out):
    fig=plt.figure(figsize=(7.18,2.23))
    ax=fig.add_axes([.01,.02,.98,.96]); ax.axis('off')
    ax.set(xlim=(-1.7,14.8),ylim=(-.86,3.55))
    ax.text(-1.65,3.18,'The same sampled positions, three sign sequences',weight='bold',fontsize=10.8)
    ax.text(-1.65,2.54,'Panel',color=muted,weight='bold',fontsize=8.7)
    for i in range(1,9):
        ax.text(i,2.54,str(i),ha='center',weight='bold',color=orange if i==3 else muted,fontsize=8.7)
    for x,label in [(9.5,'Rank'),(11.35,'Last P¹'),(13.7,'Max. count')]:
        ax.text(x,2.54,label,ha='center',color=muted,weight='bold',fontsize=8.7)
    ax.axvspan(2.56,3.44,ymin=.148,ymax=.738,color='#fff1e8',linewidth=0,zorder=0)
    draw=(1,4,6,8)
    for row,word in enumerate(('DDDDDDDP','PDDDDDDD','PDDDDDDP')):
        adverse=sum(word[j-1]=='D' for j in draw)
        r=1+int(adverse==3)
        ell=max(j for j in range(1,5) if word[draw[j-1]-1]=='P')
        v=draw[min(r,ell)-1]-min(r,ell)
        assert v==[2,0,0][row]
        y=1.96-row*.86
        ax.text(-1.65,y,chr(65+row),weight='bold',va='center')
        for i,sign in enumerate(word,1):
            col=teal if sign=='P' else ink
            if i in draw:
                ax.scatter([i],[y],s=288,color=col,linewidths=0,zorder=2)
            ax.text(i,y,sign,color='white' if i in draw else col,weight='bold',ha='center',va='center',fontsize=9)
        ax.text(9.5,y,str(r),ha='center',va='center')
        ax.text(11.35,y,str(ell),ha='center',va='center')
        ax.text(13.7,y,str(v),ha='center',va='center',color=teal if v else muted,weight='bold')
    ax.text(-1.65,-.63,'Filled = sampled      Shaded = 2nd omission      ¹ Within-draw rank of the last sampled P',
            fontsize=8.25,color=muted)
    save(fig,out,'01-order')

def frontier(root,out):
    g=csvrows(root/'results/certificates.csv')
    rows=[v for v in g if v['n']=='24' and v['metric']=='batch' and v['tolerance']=='positive']
    assert len(rows)==35 and sum(int(v['positive_batch_feasible']) for v in rows)==1
    y=np.arange(16)
    fixed=comb(16,4)
    plus=np.array([8*comb(j,2)*(15-j) for j in y])
    minus=np.array([comb(j,4) for j in y])
    free=fixed+plus-minus
    tied=fixed+plus-np.array([comb(j+1,4) for j in y])
    assert (max(free),max(tied),fixed)==(3422,3338,1820)
    assert max(free)==int(next(r['numerator'] for r in rows if r['map']=='1112'))
    fig=plt.figure(figsize=(7.18,2.93))
    a,b=fig.subplots(1,2,gridspec_kw={'width_ratios':[1,1.06]})
    fig.subplots_adjust(left=.091,right=.98,top=.825,bottom=.19,wspace=.285)
    a.set_title('A    The first relaxation',loc='left',pad=13)
    a.axhline(0,c=grid,lw=1)
    a.bar(y,plus,color=sky,width=.74,label='Added')
    a.bar(y,-minus,color='#f4cbb5',width=.74,label='Lost')
    a.plot(y,free-fixed,'-o',c=ink,ms=3.3,lw=1.55,label='Net')
    a.scatter([9],[1602],s=28,color=teal,zorder=4)
    a.annotate('+1,602',xy=(9,1602),xytext=(.65,1500),color=teal,fontsize=9,
               arrowprops={'arrowstyle':'-','color':teal})
    a.set(xlim=(-.7,15.7),ylim=(-1500,2100),xticks=[0,3,6,9,12,15],
          yticks=[-1000,0,1000,2000],ylabel='Change in failing draws',xlabel='Adverse suffix count  j')
    a.yaxis.set_label_coords(-.178,.54)
    h,l=a.get_legend_handles_labels()
    a.legend([h[i] for i in [1,2,0]],[l[i] for i in [1,2,0]],loc='lower left',ncol=1,fontsize=8.1,
             handlelength=1.15,borderaxespad=0.06,labelspacing=.15)
    b.set_title('B    35 positive rank tables',loc='left',pad=13)
    xy=np.array([(int(x['rank_sum']),100*int(x['numerator'])/10626) for x in rows])
    b.yaxis.grid(True,c=grid,lw=.7)
    b.set_axisbelow(True)
    b.axhline(20,c=orange,lw=1.15,ls='--')
    b.scatter(xy[:,0],xy[:,1],s=21,facecolor='none',edgecolor=muted,lw=1.1)
    for name,offset in [('1111',(6,-10)),('1112',(7,0))]:
        v=next(r for r in rows if r['map']==name)
        x,z=int(v['rank_sum']),100*int(v['numerator'])/10626
        b.scatter([x],[z],color=teal,marker='D',s=26,zorder=4)
        b.annotate(name,(x,z),xytext=offset,textcoords='offset points',color=teal,fontsize=8.6,weight='bold')
    b.text(16,23.5,'20% limit',ha='right',color=orange,fontsize=8.5)
    b.set(xlim=(3.4,16.6),xticks=[4,6,8,10,12,14,16],ylim=(0,105),yticks=[0,20,40,60,80,100],
          yticklabels=['0','20','40','60','80','100%'],xlabel='Sum of permitted ranks')
    save(fig,out,'02-price')

def tails(root,out):
    g=csvrows(root/'stratified/outputs/quota_bounds.csv')
    panels=[('air_quality_CO',8,'A   Italy, 24 weeks'),('london_5to3_NO2',6,'B   London 5 → 3, 19 weeks'),('rouen_ase12_QDP_to_SUD3_NO2',4,'C   Rouen ASE12, 13 weeks')]
    fig,axs=plt.subplots(1,3,figsize=(7.18,2.92),sharey=True)
    fig.subplots_adjust(left=.065,right=.986,bottom=.29,top=.812,wspace=.14)
    for p,(panel,h,title) in enumerate(panels):
        ax=axs[p]
        sub=[v for v in g if v['panel']==panel and v['design']=='pooled' and v['ranking']=='1111'
             and v['c']=='0.01' and v['endpoint']=='tail']
        x=np.array([int(v['h']) for v in sub])
        assert np.array_equal(x,np.arange(1,len(x)+1))
        ax.set_title(title,loc='left',fontsize=9.3,pad=11)
        ax.set_axisbelow(True);ax.grid(axis='y',color=grid,lw=.75)
        ax.axvline(h,c=orange,ls=':',lw=1.2)
        ax.text(h+.35,91,'h = '+str(h),color=orange,fontsize=8)
        for key,co,style,lw,t,name in [('universal',blue,'-',1.35,3,'Sharp, unrestricted signs'),
                                       ('oracle',ink,'--',1.25,2,'Sharp, true adverse total'),
                                       ('observed',teal,'',0,1,'Observed')]:
            f=100*np.array([int(r[key])/int(r['denom']) for r in sub])
            if key!='observed':
                ax.plot(x,f,color=co,lw=lw,ls=style,label=name,zorder=t,alpha=1 if t!=3 else .75)
            else:
                ax.scatter(x,f,s=19,color=co,edgecolor='white',lw=.55,label=name,zorder=5)
        ax.set(xlim=(.4,max(x)+.6),ylim=(-4,102),yticks=[0,20,40,60,80,100],yticklabels=['0','20','40','60','80','100%'],
               xticks=[1,h,len(x)])
    fig.text(.524,.15,'Count threshold among omitted units',ha='center',fontsize=9)
    handles,labels=axs[0].get_legend_handles_labels()
    fig.legend(handles,labels,ncol=3,loc='lower center',bbox_to_anchor=(.51,-.004),fontsize=8.55,columnspacing=1.9)
    save(fig,out,'03-tails')

def marks(root,out):
    records=csvrows(root/'stratified/outputs/quota_panel_summary.csv')
    lookup={r['panel']:r for r in records}
    summary=json.loads(Path(__file__).with_name('source_check.json').read_text())['replay']['opportunities']
    evidence={r['panel']:r for r in summary}
    names={'air_quality_CO':'Urban CO','mox_chamber_CO':'Chamber CO',
           'rouen_ase4_SUD3_to_QDP_NO2':'Rouen ASE4','rouen_ase12_QDP_to_SUD3_NO2':'Rouen ASE12',
           'london_3to5_NO2':'London 3 → 5','london_5to3_NO2':'London 5 → 3',
           'london_3to5_NO2_converted':'3 → 5, converted','london_5to3_NO2_converted':'5 → 3, converted'}
    fig=plt.figure(figsize=(7.18,3.34))
    ax=fig.add_axes([.004,.004,.992,.992]);ax.axis('off')
    ax.set(xlim=(-9.0,39.8),ylim=(-1.98,9.26))
    ax.text(-8.8,8.55,'Panel',fontsize=9.1,weight='bold')
    ax.text(.1,8.55,'Eligible units in time order',fontsize=9.1,weight='bold')
    for xx,tag in [(27.1,'Enabled'),(32.6,'Changed'),(38.,'More')]: ax.text(xx,8.55,tag,ha='center',fontsize=8.8,weight='bold')
    for i in range(1,25):
        if i in (1,4,8,12,16,20,24):
            ax.text(i-.5,7.68,str(i),color=muted,ha='center',fontsize=7.8)
    ax.axvspan(0,4,ymin=.135,ymax=.826,color='#f3f6fa',zorder=0)
    ax.plot([4,4],[-.41,7.48],color=muted,lw=.85,ls=':')
    for row,(key,label) in enumerate(names.items()):
        y=7-row
        data=lookup[key]
        o=evidence[key]
        ax.text(-8.8,y,label,fontsize=8.5,va='center')
        for i,sgn in enumerate(data['signs']):
            ax.scatter([i+.5],[y],color=teal if sgn=='P' else orange,marker='o' if sgn=='P' else 's',s=31 if sgn=='P' else 24,linewidths=0)
        for xx,tag in [(27.1,'enabled'),(32.6,'changes'),(38.,'more_breaches')]:
            val=o[tag]
            ax.text(xx,y,f'{val:,}',ha='center',va='center',fontsize=8.8,color=ink if val else muted)
    for x,t,c,m in [(-8.42,'Favorable',teal,'o'),(.0,'Adverse',orange,'s')]:
        ax.scatter([x],[-1.3],s=28,c=c,marker=m)
        ax.text(x+.9,-1.3,t,fontsize=8.2,va='center',color=muted)
    ax.text(8.,-1.3,'Dotted rule: first four units',fontsize=8.2,va='center',color=muted)
    save(fig,out,'04-support')

def tables(root,out):
    summaries=csvrows(root/'stratified/outputs/quota_performance.csv')
    design=csvrows(root/'stratified/outputs/quota_design.csv')
    def policy(name,rule):
        return next(r for r in summaries if r['panel']==name and r['design']=='pooled' and r['rule']==rule and r['c']=='0.01')
    names={'air_quality_CO':'Urban CO','mox_chamber_CO':'Chamber CO',
           'rouen_ase4_SUD3_to_QDP_NO2':'Rouen ASE4','rouen_ase12_QDP_to_SUD3_NO2':'Rouen ASE12',
           'london_3to5_NO2':r'London \(3\to5\)','london_5to3_NO2':r'London \(5\to3\)',
           'london_3to5_NO2_converted':r'\(3\to5\), converted','london_5to3_NO2_converted':r'\(5\to3\), converted'}
    tabs={}
    for n in (12,13,19,21,24):
        pooled,quota=[next(r for r in design if int(r['n'])==n and r['design']==f) for f in ('pooled','quota')]
        row=[n,pooled['original_h'],comb(n,4),comb((n+1)//2,2)*comb(n//2,2)]
        for key in ['rank1_at_h','first_relaxation_at_h']:
            for rec in [pooled,quota]:row.append(f'{100*float(Fraction(rec[key])):.2f}')
        tabs.setdefault('designRows',[]).append(row)
    for n,disp in names.items():
        r,g,c=[policy(n,p) for p in ['rank1','1112','cap_mean']]
        tabs.setdefault('outcomeRows',[]).append([disp,r['n'],r['adverse'],r['h'],r['draws'],r['any'],r['tail'],g['tail'],c['tail']])
    for rule,label in [('off','Off'),('full','Full'),('mm','Minimax'),('rank1','Capped minimax'),('cap_mean','Capped mean')]:
        r=policy('air_quality_CO',rule)
        tabs.setdefault('tradeRows',[]).append([label,r['breaches'],r['any']]+[f"{float(r[key]):.4f}" for key in ['mix','gain','downside','worst']])
    with (out/'tables.tex').open('w',encoding='utf8',newline='\n') as f:
        for name,table in tabs.items():
            print(r'\newcommand{'+chr(92)+name+'}{%',file=f)
            for row in table: print(' & '.join(map(str,row))+r' \\%',file=f)
            print('}',file=f)

def rangeplot(out):
    from matplotlib.ticker import NullLocator
    fig=plt.figure(figsize=(7.18,2.84))
    a,b=fig.subplots(1,2,gridspec_kw={'width_ratios':[.96,1.1]})
    fig.subplots_adjust(left=.096,right=.971,top=.825,bottom=.23,wspace=.32)
    a.set_title('A    Three counts at the limit',loc='left',pad=12)
    base=comb(16,4)
    vals=[base]+[base+max(8*comb(j,2)*(15-j)-comb(j+q,4) for j in range(16)) for q in (1,0)]
    assert vals==[1820,3338,3422]
    a.set_axisbelow(True);a.grid(axis='y',color=grid,lw=.75)
    a.bar(np.arange(3),vals,color=[muted,teal,blue],width=.57)
    for i,v in enumerate(vals):a.text(i,v+110,f'{v:,}',ha='center',weight='bold',color=ink,fontsize=9)
    a.set(ylim=(0,4200),xlim=(-.56,2.56),yticks=[0,1000,2000,3000,4000],
          ylabel='Failing draws',xticks=[0,1,2],
          xticklabels=['Zero','Fix, then\nlimit','Optimize,\nthen limit'])
    a.tick_params(axis='x',labelsize=8.6)
    a.yaxis.set_label_coords(-.196,.5)
    c=np.geomspace(1.e-4,9/16,401)
    beta=c/(np.sqrt(1+c)+1);gamma=beta+2.
    K=2*gamma*(beta+gamma)/beta
    b.set_title('B    Restricted residual range',loc='left',pad=12)
    b.set(xscale='log',yscale='log',xlim=(c.min(),c.max()),ylim=(1,1.e6),
          yticks=[1,1.e2,1.e4,1.e6],xticks=[1.e-4,1.e-3,1.e-2,1.e-1],
          xlabel='Relative tolerance  c',ylabel='Allowed ratio  R')
    b.xaxis.set_minor_locator(NullLocator());b.yaxis.set_minor_locator(NullLocator())
    b.fill_between(c,1,K,color='#e1f2f2')
    b.fill_between(c,K,1.e6,color='#e9edfa')
    b.plot(c,K,color=ink,lw=1.3)
    b.axhline(1,color=muted,lw=3.1)
    beta0=.01/(np.sqrt(1.01)+1);K0=2*(beta0+2)*(2*beta0+2)/beta0
    assert abs(K0-1616.00999993812)<1e-7
    b.plot([.01,.01],[1,K0],linestyle=':',lw=1.15,color=orange)
    b.scatter([.01],[K0],s=18,color=orange,zorder=5)
    b.text(.215,1.3e5,'3,422',ha='right',color=blue,fontsize=10.5,weight='bold')
    b.text(.00021,37,'3,338',ha='left',color=teal,fontsize=10.5,weight='bold')
    b.annotate('1,616.01',xy=(.01,K0),xytext=(.02,6.2e3),ha='left',
               color=orange,fontsize=8.5,arrowprops={'arrowstyle':'-','color':orange})
    b.set_xlabel('Relative tolerance  c',labelpad=3)
    save(fig,out,'02b-range')

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('root',type=Path)
    p.add_argument('--out',type=Path,default=Path('figures'))
    a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    schematic(a.out); rangeplot(a.out); frontier(a.root,a.out); tails(a.root,a.out); marks(a.root,a.out); tables(a.root,a.out)
