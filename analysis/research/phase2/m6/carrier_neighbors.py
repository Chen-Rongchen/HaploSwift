"""在冻结首轮共识上，以其余常染色体的 RNA 构造候选特异先验。"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist

src, out = map(Path, sys.argv[1:])
local = src / '多尺度局部共享首版'
def table(path):
    return pd.read_csv(path, sep='\t', float_precision='round_trip')

consensus = table(local / '初测共识.tsv')
post = table(local / '后验.tsv.gz')
membership = table(local / '成员.tsv.gz')
counts = table(out / '分染色体表达.tsv.gz').set_index('cell').sort_index()
states = ['relative_baseline', 'relative_loss', 'relative_gain']
audit = []
events = consensus[consensus['sample'].isin(membership['sample'])]
for event in events.itertuples():
    selected = membership.loc[membership['sample'] == event.sample, 'cell']
    nominated = counts.index.isin(selected)
    # 目标染色体在归一化之前剔除。平方根比例的欧氏距离等价于 Hellinger 距离排序。
    x = counts.drop(columns=str(event.CHROM)).to_numpy(dtype=float)
    x = np.sqrt(x / x.sum(axis=1, keepdims=True))
    n = len(x)
    k = int(np.ceil(np.sqrt(n)))
    local_votes = np.empty(n, dtype=int)
    for first in range(0, n, 128):
        last = min(n, first + 128)
        distances = cdist(x[first:last], x, metric='sqeuclidean')
        distances[np.arange(last-first), np.arange(first, last)] = np.inf
        # 并列按预先排序的核 ID 决定；仅保留当前查询块的距离。
        neighbors = np.argsort(distances, axis=1, kind='stable')[:, :k]
        local_votes[first:last] = nominated[neighbors].sum(axis=1)
    prior = pd.Series((local_votes + 1) / (k + 2), index=counts.index)
    gain = event.cnv_state_post in ('amp', 'bamp')
    assert gain or event.cnv_state_post in ('del', 'bdel')
    target = 2 if gain else 1
    # 核心将中性基因型的未归一化权重设为 1，其余状态权重取自共识。
    weight = event.p_amp + event.p_bamp if gain else event.p_del + event.p_bdel
    old_prior = weight / (1 + event.p_amp + event.p_bamp + event.p_del + event.p_bdel + event.p_loh)
    ix = post.seg == event.seg_cons
    cells = post.loc[ix, 'cell']
    p = post.loc[ix, states].to_numpy(copy=True)
    pi = prior.loc[cells].to_numpy()
    multiplier = (pi / (1 - pi)) / (old_prior / (1 - old_prior))
    q = p.copy()
    q[:, target] *= multiplier
    q /= q.sum(axis=1, keepdims=True)
    assert np.isfinite(q).all() and np.allclose(q.sum(axis=1), 1)
    post.loc[ix, states] = q
    audit.append(pd.DataFrame(dict(cell=cells, seg=event.seg_cons, nominated=cells.isin(selected), k=k,
                                   neighbors_nominated=pd.Series(local_votes,index=counts.index).loc[cells].to_numpy(),
                                   old_prior=old_prior, prior=pi, old_probability=p[:,target], probability=q[:,target])))
pd.concat(audit).to_csv(out/'逐核携带.tsv.gz',sep='\t',index=False)
post.to_csv(out/'后验.tsv.gz',sep='\t',index=False)
