import pandas as pd, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'Noto Sans CJK KR','axes.edgecolor':'#c3c2b7','axes.labelcolor':'#0b0b0b','xtick.color':'#52514e','ytick.color':'#52514e','axes.spines.top':False,'axes.spines.right':False})
S=['#2a78d6','#eb6834','#1baf7a','#eda100']
def agg(tag):
    d=pd.read_csv(f'r2_sens_{tag}.csv'); d=d[d.groupby('map').found.transform('sum')==20]
    g=d.groupby(['alpha','beta']).agg(steps=('steps','mean'),risk=('risk_sum','mean'),near=('near_cnt','mean'),exp=('expanded','mean'))
    r=g.loc[(0,0)]
    g['len']=(g.steps/r.steps-1)*100; g['rr']=(1-g.risk/r.risk)*100; g['nr']=(1-g.near/r.near)*100; g['ex']=g.exp/r.exp
    return g
# Fig 1: trade-off curves, tune / eval panels
fig,axs=plt.subplots(1,2,figsize=(11,4.6),sharey=True,sharex=True)
for ax,tag,tt in zip(axs,['tune','eval'],['튜닝용 map 100개','평가용 map 100개 (별도 생성)']):
    g=agg(tag)
    for i,b in enumerate([0,1,2,4]):
        x=g.xs(b,level='beta')
        ax.plot(x['len'],x['rr'],'-o',color=S[i],lw=2,ms=6,mec='white',mew=1.5,label=f'β = {b}',zorder=3)
    x=g.xs(2,level='beta')
    for a,(l,rr) in zip(x.index,zip(x['len'],x['rr'])):
        ax.annotate(f'α={a:g}',(l,rr),xytext=(6,-12),textcoords='offset points',fontsize=9,color='#52514e')
    ax.set_title(tt,fontsize=11,color='#0b0b0b'); ax.grid(True,color='#ecebe7',lw=.8); ax.set_axisbelow(True)
    ax.set_xlabel('경로 길이 증가 (%, α=β=0 대비)')
axs[0].set_ylabel('위험도 합 감소 (%, α=β=0 대비)')
h,l=axs[0].get_legend_handles_labels(); fig.legend(h,l,loc='lower center',ncol=4,frameon=False,fontsize=10)
fig.tight_layout(rect=(0,0.07,1,1)); fig.savefig('fig/fig_r2_tradeoff.png',dpi=200,bbox_inches='tight',facecolor='white')
# Fig 2: beta effect at alpha=3 : two panels (near cells reduction, risk reduction)
g=agg('tune'); ge=agg('eval')
fig,axs=plt.subplots(1,2,figsize=(10,3.9))
B=[0,1,2,4]
for ax,col,lab in zip(axs,['nr','rr'],['장애물 근접 칸 감소 (%)','위험도 합 감소 (%)']):
    for gg,nm,c in [(g,'튜닝용',S[0]),(ge,'평가용',S[1])]:
        ax.plot(B,[gg.loc[(3,b),col] for b in B],'-o',color=c,lw=2,ms=6,mec='white',mew=1.5,label=nm)
    ax.set_xticks(B); ax.set_xlabel('β (α = 3 고정)'); ax.set_title(lab+' — α=β=0 대비',fontsize=11); ax.grid(True,color='#ecebe7',lw=.8); ax.set_axisbelow(True)
axs[0].set_ylim(50,100); axs[1].set_ylim(50,100)
h,l=axs[0].get_legend_handles_labels(); fig.legend(h,l,loc='lower center',ncol=2,frameon=False)
fig.tight_layout(rect=(0,0.08,1,1)); fig.savefig('fig/fig_r2_beta.png',dpi=200,bbox_inches='tight',facecolor='white')
# Fig 3: ablation by size
d=pd.read_csv('r1_ablation.csv'); d=d[d.groupby(['size','map']).found.transform('sum')==4]
m=d.groupby(['size','config'])[['steps','risk_sum','near_cnt','expanded']].mean()
sizes=[128,256,512,1024]; xl=[f'{s}×{s}' for s in sizes]
fig,axs=plt.subplots(1,3,figsize=(13,3.9))
for i,(c,nm) in enumerate([('Risk','Risk (α=3)'),('Full','Full (α=3, β=2)')]):
    inc=[(m.loc[(s,c),'steps']/m.loc[(s,'Inflate'),'steps']-1)*100 for s in sizes]
    red=[(1-m.loc[(s,c),'risk_sum']/m.loc[(s,'Inflate'),'risk_sum'])*100 for s in sizes]
    ex=[m.loc[(s,c),'expanded']/m.loc[(s,'Inflate'),'expanded'] for s in sizes]
    for ax,v in zip(axs,[red,inc,ex]):
        ax.plot(xl,v,'-o',color=S[i],lw=2,ms=6,mec='white',mew=1.5,label=nm)
for ax,t in zip(axs,['위험도 합 감소 (%)','경로 길이 증가 (%)','확장 node 수 (배)']):
    ax.set_title(t+'  — Inflate 대비',fontsize=11); ax.grid(True,color='#ecebe7',lw=.8); ax.set_axisbelow(True); ax.set_xlabel('map 크기')
axs[1].set_ylim(0,6); axs[0].set_ylim(50,90)
h,l=axs[0].get_legend_handles_labels(); fig.legend(h,l,loc='lower center',ncol=2,frameon=False)
fig.tight_layout(rect=(0,0.08,1,1)); fig.savefig('fig/fig_r1_size.png',dpi=200,bbox_inches='tight',facecolor='white')
