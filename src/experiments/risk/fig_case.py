import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
plt.rcParams['font.family']='Noto Sans CJK KR'
L=open('../../../maps/d34.txt').read().strip().split('\n')
sz,sr,sc,gr,gc=map(int,L[0].split())
T=np.array([[int(x) for x in L[1+i].split()] for i in range(sz)])
P={}
for line in L[1+sz:]:
    t=line.split(); P[t[0]]=dict(steps=int(t[2]),risk=float(t[3]),minc=int(t[4]),unsafe=int(t[5]),
        path=np.array([[int(a) for a in q.split(',')] for q in t[6:]]))
# distance for unsafe marking
from collections import deque
D=np.full(T.shape,10**6); dq=deque()
for i in range(sz):
    for j in range(sz):
        if T[i][j]==9: D[i][j]=0; dq.append((i,j))
while dq:
    r,c=dq.popleft()
    for dr,dc in ((1,0),(-1,0),(0,1),(0,-1)):
        nr,nc=r+dr,c+dc
        if 0<=nr<sz and 0<=nc<sz and D[nr][nc]>D[r][c]+1: D[nr][nc]=D[r][c]+1; dq.append((nr,nc))
cols=['#f5f2ea','#e3d8bf','#cbb58e','#a98b5d','#7b5d34','#262624']
img=np.where(T==9,5,T)
cmap=ListedColormap(cols)
fig,axs=plt.subplots(1,2,figsize=(11,5.9))
spec=[('Base','기존 A*','#e34948'),('Full','POA (경로 위험도 반영, α=3, β=2)','#2a78d6')]
for ax,(k,title,col) in zip(axs,spec):
    ax.imshow(img,cmap=cmap,vmin=-.5,vmax=5.5,interpolation='nearest')
    p=P[k]['path']
    ax.plot(p[:,1],p[:,0],color='white',lw=4.2,solid_capstyle='round')
    ax.plot(p[:,1],p[:,0],color=col,lw=2.4,solid_capstyle='round')
    if k=='Base':
        u=np.array([q for q in p if D[q[0]][q[1]]<=1])
        if len(u): ax.scatter(u[:,1],u[:,0],marker='x',s=26,color='#0b0b0b',lw=1.3,zorder=5)
    ax.scatter([sc],[sr],s=90,marker='o',color='#0b0b0b',zorder=6); ax.annotate('S',(sc,sr),xytext=(4,-10),textcoords='offset points',fontsize=12,weight='bold',color='#0b0b0b')
    ax.scatter([gc],[gr],s=110,marker='*',color='#0b0b0b',zorder=6); ax.annotate('G',(gc,gr),xytext=(4,-10),textcoords='offset points',fontsize=12,weight='bold',color='#0b0b0b')
    m=P[k]
    ax.set_title(f"{title}\n이동 {m['steps']}칸 · 위험도 합 {m['risk']:.1f} · 최소 이격 {m['minc']}칸 · 충돌 위험 칸 {m['unsafe']}",fontsize=11,color='#0b0b0b')
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_color('#c3c2b7')
names=['평지 (R=0.0)','들판 (R=0.2)','자갈 (R=0.5)','갈대 (R=0.8)','진흙 (R=1.0)','벽 (통과 불가)']
h=[Patch(facecolor=c,edgecolor='#999',label=n) for c,n in zip(cols,names)]
h.append(Line2D([],[],marker='x',color='#0b0b0b',ls='',label='벽에서 1칸 이내 (충돌 위험)'))
fig.legend(handles=h,loc='lower center',ncol=7,fontsize=9,frameon=False,handlelength=1.3,columnspacing=1.0)
fig.tight_layout(rect=(0,0.06,1,1))
fig.savefig('fig/fig_2_2_case.png',dpi=200,facecolor='#ffffff',bbox_inches='tight',pad_inches=0.15)
print({k:{a:b for a,b in v.items() if a!='path'} for k,v in P.items()})
