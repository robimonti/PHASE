"""Self-test of the orbit/grid check used by the PSI suitability map."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'snap2stamps/bin'))
from phase_psi_quality import export_grid_errors, export_grid_matches

rng = np.random.default_rng(0); n = 2000
x, y = rng.uniform(0, 5000, n), rng.uniform(0, 1500, n)
RANGE_PER_METRE = -.33                      # range shift caused by one metre of height
height = rng.uniform(80, 600, n); height[:900] = 79; height[1990:] = 79
used = height.copy(); used[:900] = 0        # sea: geocoded at zero, band filled from the coast
used[1990:] = 40                            # shoreline samples between the two heights


def projected(shift=0., noise=.05):
    """SNAP's projection of the samples at the exported height, then at zero."""
    at_height = np.c_[x+(height-used)*RANGE_PER_METRE+shift, y]
    at_zero = np.c_[x-used*RANGE_PER_METRE+shift, y]
    return np.r_[at_height, at_zero]+rng.normal(0, noise, (2*n, 2))


good = export_grid_errors(projected(), x, y)
assert export_grid_matches(good), 'sea and shoreline samples must not stop the screening'
assert not export_grid_matches(np.hypot(*(projected()[:n]-np.c_[x, y]).T)), 'the elevation band alone reproduces the old failure'
for shift in (1.5, 3, -5, 26):
    assert not export_grid_matches(export_grid_errors(projected(shift), x, y)), f'a grid shifted by {shift} px must be rejected'
broken = projected(); broken[[5, n+5]] = np.nan
assert not export_grid_matches(export_grid_errors(broken, x, y)), 'missing projections must be rejected'
local = projected(); local[1000:1080] += 10; local[n+1000:n+1080] += 10
assert not export_grid_matches(export_grid_errors(local, x, y)), 'a displaced block must be rejected'
try:
    export_grid_errors(projected()[:n], x, y)
except ValueError:
    pass
else:
    raise AssertionError('an incomplete projection must be rejected')
print('PSI quality orbit/grid self-test passed.')
