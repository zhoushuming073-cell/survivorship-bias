"""Compare a fresh numeric run to the archived V6 baseline."""
import csv
from pathlib import Path
import sys
import numpy as np


def read(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f))


a=read(Path(__file__).parent/'out/endpoint.csv')
b=read(Path(sys.argv[1]))
if len(a)!=len(b) or len(a)!=12:
    raise ValueError('row count')
for r,s in zip(a,b):
    if list(r)!=list(s):
        raise ValueError('schema')
    for k in r:
        if k in {'regime','method'}:
            assert r[k]==s[k]
        else:
            np.testing.assert_allclose(float(r[k]),float(s[k]),rtol=1e-8,atol=1e-11,err_msg=k)
print('12 rows matched, including references and discrepancies')
