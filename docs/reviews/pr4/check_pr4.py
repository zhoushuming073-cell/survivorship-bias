"""Run from the root of 56b9575. No imports from the research implementation."""
import argparse
from collections import Counter
from hashlib import sha256
from itertools import combinations, groupby
from pathlib import Path
import platform

import numpy as np
import pandas as pd
import scipy
from scipy.optimize import brentq
from scipy.special import betaln, ndtr, xlogy
from scipy.stats import hypergeom

TABLES = Path('results-v3/tables')
KEY = ['panel', 'selection_mode', 'K', 'L', 'strategy']


def table(prefix, root=TABLES):
    path, = root.glob(prefix + '_*.csv*')
    return pd.read_csv(path)


def phase():
    # Direct integration over x. Raw tail moments of N(c,1), no inverse CDF.
    nodes, weights = np.polynomial.legendre.leggauss(32)
    saved = table('b1').set_index(['N', 'p', 'theta'])
    points = table('b1c')
    errors, patterns, conflicts, count = [], Counter(), 0, 0
    for key, rows in points.groupby(['N', 'p', 'theta']):
        n, p, theta = key
        rows = rows.sort_values('K')
        k = np.arange(2, n)
        assert np.array_equal(rows.K, k)
        edges = np.linspace(-11, theta + 11, int(np.ceil((theta + 22)*2)) + 1)
        half = np.diff(edges)[:, None]/2
        x = (edges[:-1, None] + half*(1 + nodes)).ravel()[:, None]
        w = (half*weights).ravel()
        c, mix = np.array([0., theta]), np.array([1-p, p])
        z = x-c
        q, phi = ndtr(-z), np.exp(-z*z/2)/np.sqrt(2*np.pi)
        surv, cdf = q@mix, ndtr(z)@mix
        mu = ((c*q + phi)@mix)/surv
        var = (((1+c*c)*q + (x+c)*phi)@mix)/surv - mu*mu
        psi = var - (1+p*(1-p)*theta**2)
        beta = np.exp(xlogy(n-k-1, cdf[:, None]) + xlogy(k, surv[:, None])
                      - betaln(n-k, k+1))
        delta = beta.T @ (w*psi*(phi@mix))
        errors.extend(abs(delta - rows.delta_v.to_numpy()))
        signs = np.where(abs(delta) <= 1e-10, '?', np.where(delta > 0, '+', '-'))
        pattern = ''.join(a for a, _ in groupby(signs))
        patterns[pattern] += 1
        conflicts += int(pattern != saved.loc[key, 'sign_pattern'])
        count += int((signs != np.where(rows.delta_v > 0, '+', '-')).sum())
    print('B1', len(errors), 'max_abs_err', max(errors), 'point conflicts', count,
          'pattern conflicts', conflicts, dict(patterns))
    assert len(errors) == 31320 and sum(patterns.values()) == len(saved) == 180
    assert np.isfinite(errors).all() and max(errors) < 1e-9 and count == conflicts == 0
    a = table('a1')
    for n in (5, 10):
        root = brentq(lambda p: n-2-n*sum(p**j for j in range(1, n-1)), 0, 1)
        print('A1', n, 'root', round(root, 10), 'table', a[a.N == n].p_star_N.iloc[0])


def mirror(h):
    # T=2, L=m=1, N=4, K=3, iid N(0,1). Integrate out the next return Y.
    from scipy.integrate import cumulative_trapezoid
    phi = lambda x: np.exp(-x*x/2)/np.sqrt(2*np.pi)
    x = np.linspace(-11, 11, round(22/h)+1)
    total = np.zeros(2)
    w = np.full(len(x), h)
    w[[0, -1]] = h/2
    for c, wc in zip(x,w):
        q = ndtr(-c/np.sqrt(2))
        a = cumulative_trapezoid(phi(x)*ndtr(x-c), x=x, initial=0.)
        target = np.array([a, q-a])
        total += 4*phi(c/np.sqrt(2))/np.sqrt(2)*wc*((3*target**2-q*q)@(w*phi(x)*phi(c-x)))
    print('mirror h', h, 'top, bottom, sum', *total, sum(total))
    assert total[0] < 0 < total[1] and abs(sum(total)) > 1e-4


def test_weights():
    # Verify the rank weights by enumeration at small pool sizes.
    for n in range(3, 10):
        for k in range(2, n):
            sets = np.array(list(combinations(range(n), k)))
            for m in range(1, k):
                exact = k/(m*n)*hypergeom.cdf(m-1, n-1, np.arange(n), k-1)
                brute = np.bincount(sets[:, :m].ravel(), minlength=n)/(m*len(sets))
                assert np.allclose(exact, brute, atol=1e-14, rtol=0)
    print('rank weights vs enumeration for N=3..9: match')


def empirical():
    d = table('d1').query('block_len == 12')
    r = ((d.paired_resel_pct95_hi - d.paired_resel_pct95_lo) /
         (d.paired_fixed_pct95_hi - d.paired_fixed_pct95_lo))
    assert len(d) == 80 and np.allclose(r, d.true_resel_vs_fixed_width_ratio)
    print('D1 median', r.median(), 'by strategy', r.groupby(d.strategy).median().to_dict())
    s = table('d1b')
    print('D1b M=10', s[s.M_sub == '10'].est_inner_pool_noise_var_share_pct.agg(['min','max']).to_dict())
    for panel in ('KF49_VW', 'KF49_EW'):
        path = Path('data/processed') / (panel.lower() + '_monthly.csv')
        print(panel, sha256(path.read_bytes()).hexdigest())
        frame = pd.read_csv(path, index_col=0).dropna()
        assert frame.shape == (688, 49)
        bp = np.rint(frame.to_numpy()*10000).astype(int)
        assert np.allclose(bp / 10000, frame, rtol=0, atol=1e-12)
        signal = bp[:-3] + bp[1:-2] + bp[2:-1]
        y = bp[3:]/10000
        n = y.shape[1]
        print('months with tied 3m signals', sum(len(set(row)) < n for row in signal), '/', len(y))
        # Uniform subset, select m names. If tied, average rank weights over the tie.
        for strategy, direction in [('LO-MOM', -1), ('LO-REV', 1)]:
            returns = []
            for row, ret in zip(signal*direction, y):
                _, inv, counts = np.unique(row, return_inverse=True, return_counts=True)
                returns.append(np.repeat(np.bincount(inv, weights=ret)/counts, counts))
            by_rank = np.mean(returns, axis=0)
            for k in sorted(d.K.unique()):
                m = k//2
                w = k/(m*n)*hypergeom.cdf(m-1, n-1, np.arange(n), k-1)
                assert abs(sum(w)-1) < 1e-12
                exact = 1200*((w-1/n)@by_rank)
                ctrl = d[(d.panel == panel) & (d.K == k) & (d.strategy == strategy)]
                assert ctrl.G_ctrl_ann_pct.nunique() == 1
                reported = ctrl.G_ctrl_ann_pct.iloc[0]
                print(f'{panel} {strategy} K={k} tie-avg={exact:.7f} saved={reported:.7f} gap={exact-reported:+.7f}')


def tc(root):
    t = table('d3b', root).set_index(KEY, verify_integrity=True)
    assert len(t) == 192
    v, old, impact = t.delta_30_minus_0_v3, t.delta_30_minus_0_pr3, t.net_boundary_tc_impact_30bp
    print('D3', root.name, 'absolute moves >.04: PR3, PR3+boundary, V3-boundary, V3')
    for x in (old, old+impact, v-impact, v):
        print(int((abs(x) > .04).sum()), 'max', abs(x).max())
    print('VW rolling K25 L3 LO-MOM', v.loc[('KF49_VW','rolling_formation_pseudo_oos',25,3,'LO-MOM')])
    residual = t.G_ep_30bp_v3_minus_pr3 - impact
    print('largest nonboundary EP residual', residual.abs().idxmax(), residual.loc[residual.abs().idxmax()])
    for key, row in t[t.D_0bp_v3*t.D_30bp_v3 < 0].iterrows():
        print('sign flip', key, row.D_0bp_v3, row.D_30bp_v3)
    return t


def compare(root):
    # Compare saved row order too. Raw gzip timestamps are irrelevant.
    for file in sorted(TABLES.glob('*.csv*')):
        assert (root/file.name).is_file(), file.name
        a, b = pd.read_csv(file), pd.read_csv(root/file.name)
        assert a.shape == b.shape and a.columns.equals(b.columns)
        diffs = {}
        for col in a:
            if pd.api.types.is_numeric_dtype(a[col]) and pd.api.types.is_numeric_dtype(b[col]):
                x, y = (z[col].to_numpy(dtype=float) for z in (a,b))
                bad = ~np.isclose(x, y, atol=1e-9, rtol=1e-9, equal_nan=True)
                if bad.any():
                    diffs[col] = int(bad.sum())
            elif not a[col].equals(b[col]):
                diffs[col] = 'text'
        print(file.name, len(a), diffs or 'match')
    if list(root.glob('d1_*.csv')):
        main = table('d1', root).query('block_len == 12')
        print('D1 main median', main.true_resel_vs_fixed_width_ratio.median())
    if list(root.glob('d2_*.csv')):
        saved = table('d2')
        result = table('d2', root)
        for i in result.index:
            print('D2', result.dgp[i], result.strategy[i], 'reference means',
                  saved.true_D_ann_pct[i], result.true_D_ann_pct[i])
        for col in ['cov_nw','cov_fixed_boot','cov_resel_boot']:
            print('D2', col, 'saved vs rerun', list(zip(saved[col], result[col])))
    if list(root.glob('d3b_*.csv')):
        other = tc(root)
        base = table('d3b').set_index(KEY)
        for key in base.index:
            v, z = base.abs_delta_30_0_v3[key], other.abs_delta_30_0_v3[key]
            if (v > .04) != (z > .04):
                print('threshold changed', key, v, z)


if __name__ == '__main__':
    cli = argparse.ArgumentParser()
    cli.add_argument('--rerun-dir', type=Path, action='append', default=[])
    cli.add_argument('--cross', type=Path, help='D3 replay using input from first rerun')
    cli.add_argument('--filtered', type=Path, help='D2 run on M2 and M3 only')
    args = cli.parse_args()
    print('reader', platform.python_version(), np.__version__, pd.__version__, scipy.__version__)
    print('raw', sha256(Path('data/raw/49_Industry_Portfolios_CSV.zip').read_bytes()).hexdigest())
    phase()
    for h in (0.04, 0.02, 0.01, 0.005):
        mirror(h)
    test_weights()
    empirical()
    tc(TABLES)
    for target in args.rerun_dir:
        print('comparing', target.name)
        compare(target)

    if args.cross:
        tc(args.cross)
        for prefix in ['d3', 'd3b']:
            a, b = [table(prefix, root).select_dtypes('number') for root in
                    [args.rerun_dir[0], args.cross]]
            assert a.shape == b.shape and a.columns.equals(b.columns)
            print('crossover vs first run', prefix, (a-b).abs().max().max())
    if args.filtered:
        keys = ['dgp', 'strategy']
        sub = table('d2', args.filtered).set_index(keys, verify_integrity=True)
        base = table('d2').set_index(keys, verify_integrity=True).loc[sub.index]
        for key in sub.index:
            x = base.select_dtypes('number').loc[key]
            y = sub.select_dtypes('number').loc[key]
            print('M2+M3 vs saved', key, 'max abs diff', (x-y).abs().max(),
                  'reference mean', sub.loc[key, 'true_D_ann_pct'])
