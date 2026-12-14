"""Optional crossover experiment. Execute in PR4 root. Never commit cached data."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from src.run_empirical_kf49_v3 import _load_kf49_panels, run_d3_unified_coordinate_rolling_tc

mode, cache, output = sys.argv[1:]
assert mode in ('save', 'replay')
panels, hashes = _load_kf49_panels(Path('data'))
print(mode, pd.__version__, np.__version__, hashes)
if mode == 'save':
    np.savez(cache, **{name: frame.to_numpy() for name, frame in panels.items()})
else:
    with np.load(cache, allow_pickle=False) as saved:
        for name, frame in panels.items():
            x = saved[name]
            gap = np.abs(x-frame.to_numpy())
            print(name, 'changed', np.count_nonzero(gap), 'max_abs', gap.max(), flush=True)
            assert gap.max() < 1e-14
            panels[name] = pd.DataFrame(x, index=frame.index, columns=frame.columns)
    out = Path(output)
    out.mkdir(parents=True, exist_ok=False)
    run_d3_unified_coordinate_rolling_tc(
        panels, out, Path('results-v2/tables/d4_kf49_paired_selection_modes.csv'))
