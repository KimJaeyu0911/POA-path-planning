import pandas as pd, numpy as np
pd.set_option('display.width',250); pd.set_option('display.max_columns',30)
d=pd.read_csv('r1_ablation.csv')
print("rows",len(d))
order=['Base','Inflate','Risk','Full']
# success rate over all maps attempted (N=100 per size)
sr=d.groupby(['size','config']).found.mean().unstack()[order]*100
print("success %\n",sr)
# valid maps: all 4 found
ok=d.groupby(['size','map']).found.transform('sum')==4
v=d[ok]
print("valid maps per size", v.groupby('size').map.nunique().to_dict())
v=v.assign(mean_risk=v.risk_sum/v.steps, rough=v.n_mud+v.n_reed)
agg=v.groupby(['size','config'])[['steps','risk_sum','mean_risk','n_mud','n_reed','min_clear','near_cnt','unsafe','full_cost','expanded','time_ms']].mean()
print(agg.round(3))
# relative to Inflate
base=v[v.config=='Inflate'].set_index(['size','map'])
for c in ['Risk','Full']:
    x=v[v.config==c].set_index(['size','map'])
    r=pd.DataFrame({'len_inc%':(x.steps/base.steps-1)*100,'risk_red%':(1-x.risk_sum/base.risk_sum)*100,'mud_red%':(1-x.n_mud/base.n_mud.replace(0,np.nan))*100,'exp_ratio':x.expanded/base.expanded})
    print(c,"vs Inflate (mean of per-map ratios)\n",r.groupby('size').mean().round(2))
    # ratio of means
    g=v.groupby(['size','config'])[['steps','risk_sum','expanded']].mean().unstack()
    print(c,"ratio of means: len +%.1f..", ((g['steps'][c]/g['steps']['Inflate']-1)*100).round(2).to_dict(), "risk -", ((1-g['risk_sum'][c]/g['risk_sum']['Inflate'])*100).round(1).to_dict(), "exp x", (g['expanded'][c]/g['expanded']['Inflate']).round(2).to_dict())
# dijkstra
f=d[d.found==1]
print("dij compared",len(f),"max diff",(f.cost-f.dij_cost).abs().max(), "mismatch", ((f.cost-f.dij_cost).abs()>1e-6).sum())
print("found mismatch rows (found==0 but dij?)", d[(d.found==0)&d.dij_cost.notna()].shape[0])
print("dij expanded / astar expanded:\n", (f.groupby(['size','config']).dij_expanded.mean()/f.groupby(['size','config']).expanded.mean()).unstack()[order].round(2))
# Base unsafe: share of maps with unsafe>0
print("Base unsafe>0 share", v[v.config=='Base'].groupby('size').apply(lambda t:(t.unsafe>0).mean()).to_dict())
