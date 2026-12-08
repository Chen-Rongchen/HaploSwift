"""复用冻结的类别内基因型混合，估计条件于 Baseline/Loss 的 RNA 携带比例。"""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy.optimize import brentq

s, out = map(Path, sys.argv[1:])
source = s / '多尺度局部共享首版'
def read(name):
    return pd.read_csv(source / name, sep='\t', float_precision='round_trip')

cons = read('初测共识.tsv')
event = cons.loc[cons.seg_cons.eq('9b')].iloc[0]
assert event.cnv_state_post == 'del'
table = read('后验.tsv.gz')
target = table.seg.eq(event.seg_cons)
columns = ['relative_baseline', 'relative_loss', 'relative_gain']
p = table.loc[target, columns].to_numpy(copy=True)
# 原生 11 权重为 1，LOH 同属基线剂量。相除后保留各剂量类别的条件似然。
mass = np.array([1 + event.p_loh, event.p_del + event.p_bdel, event.p_amp + event.p_bamp])
mass /= mass.sum()
lik = p / mass
f0, f1 = lik[:, 0], lik[:, 1]
scale = np.maximum(f0, f1)
f0, f1 = f0 / scale, f1 / scale
def score(pi):
    return np.sum((f1 - f0) / ((1 - pi)*f0 + pi*f1))

if score(0) <= 0:
    pi = 0.
elif score(1) >= 0:
    pi = 1.
else:
    pi = brentq(score, 0, 1, xtol=1e-14)
old = mass[1] / mass[:2].sum()
# 三类读出保留既有 Gain 先验，只重新分配 Baseline 与 Loss 的总质量。
prior = np.array([(1 - mass[2])*(1-pi), (1-mass[2])*pi, mass[2]])
q = lik * prior
q /= q.sum(axis=1, keepdims=True)
assert len(q) == table.loc[target,'cell'].nunique() == 1821
assert np.isfinite(q).all() and np.allclose(q.sum(axis=1), 1)
table.loc[target,columns] = q
table.to_csv(out/'后验.tsv.gz',sep='\t',index=False)
audit = table.loc[target,['seg','cell']].copy()
audit['logBF_loss_vs_baseline'] = np.log(f1)-np.log(f0)
audit['Loss_原概率'] = p[:,1]
audit['Loss_新概率'] = q[:,1]
audit.to_csv(out/'逐核携带.tsv.gz',sep='\t',index=False)
gain_ll = np.log((1-pi)*f0 + pi*f1).sum() - np.log((1-old)*f0 + old*f1).sum()
pd.DataFrame([dict(seg=event.seg_cons,n=len(p),original_pi=old,fitted_pi=pi,
                   gain_prior=mass[2],score_at_fit=score(pi),delta_RNA_log_likelihood=gain_ll,
                   old_loss_calls=(p.argmax(axis=1)==1).sum(),new_loss_calls=(q.argmax(axis=1)==1).sum())]
             ).to_csv(out/'拟合.tsv',sep='\t',index=False)
