import pandas as pd, numpy as np
pd.set_option('display.width',250); pd.set_option('display.max_columns',30)
for tag in ['tune','eval']:
    d=pd.read_csv(f'r2_sens_{tag}.csv')
    ok=d.groupby('map').found.transform('sum')==20
    v=d[ok]; print(tag,"valid maps",v['map'].nunique(), "rows", len(d))
    ref=v[(v.alpha==0)&(v.beta==0)].set_index('map')
    g=v.groupby(['alpha','beta']).agg(steps=('steps','mean'),risk=('risk_sum','mean'),mud=('n_mud','mean'),minc=('min_clear','mean'),near=('near_cnt','mean'),exp=('expanded','mean'),ms=('time_ms','mean'))
    g['len_inc%']=(g.steps/g.loc[(0,0),'steps']-1)*100
    g['risk_red%']=(1-g.risk/g.loc[(0,0),'risk'])*100
    g['near_red%']=(1-g.near/g.loc[(0,0),'near'])*100
    g['exp_x']=g.exp/g.loc[(0,0),'exp']
    print(g.round(2))
d=pd.read_csv('r3_rset.csv'); ok=d.groupby('map').found.transform('sum')==5; v=d[ok]
print("R3 valid",v['map'].nunique())
g=v.groupby('config').agg(steps=('steps','mean'),risk=('risk_sum','mean'),mud=('n_mud','mean'),reed=('n_reed','mean'),gravel=('n_gravel','mean'),grass=('n_grass','mean'),flat=('n_flat','mean'),minc=('min_clear','mean'),exp=('expanded','mean'))
g['len_inc%']=(g.steps/g.loc['Inflate','steps']-1)*100; g['risk_red%']=(1-g.risk/g.loc['Inflate','risk'])*100
print(g.round(2))
# path overlap between sets? compare cost under base? skip
