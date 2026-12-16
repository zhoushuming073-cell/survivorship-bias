"""Verify a fresh v5 run against published CSVs, including text keys and row count."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent


def compare(a,b):
    x,y=pd.read_csv(a),pd.read_csv(b)
    if x.shape!=y.shape or list(x.columns)!=list(y.columns):
        raise ValueError(f'Schema changed: {a.name}')
    for c in x.columns:
        if x[c].dtype.kind in 'fiu':
            np.testing.assert_allclose(x[c],y[c],atol=5e-11,rtol=1e-8,equal_nan=True,err_msg=f'{a.name}:{c}')
        elif not x[c].equals(y[c]):
            raise ValueError(f'Labels changed: {a.name}:{c}')
    print('Matched',a.name,len(x),'rows')


def run(dest):
    for f in ('truth.csv','fresh.csv'):
        compare(HERE/'review'/f,dest/'ref'/f)
    for f in ('coverage','estimators','paired','weights','oracle_check','randomized'):
        compare(HERE/'out'/(f+'.csv'),dest/'out'/(f+'.csv'))
    if (dest/'out/kf_levels.csv').exists():
        for f in ('kf_levels.csv','kf_blocks.csv'):
            compare(HERE/'out'/f,dest/'out'/f)
        if (HERE/'out/kf_provenance.json').read_bytes()!=(dest/'out/kf_provenance.json').read_bytes():
            raise ValueError('Archive provenance mismatch')


if __name__=='__main__':
    run(Path(sys.argv[1]))
