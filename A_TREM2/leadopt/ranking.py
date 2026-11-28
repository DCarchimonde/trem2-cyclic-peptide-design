import numpy as np


def nondominated(frame, directions):
    """Ties stay on the same front. A row with a missing objective is ineligible."""
    cols = list(directions)
    x = (frame[cols].to_numpy(dtype=float) * [directions[c] for c in cols]).round(6)
    valid = np.isfinite(x).all(axis=1)
    pool = x[valid]
    front = np.zeros(len(x), dtype=bool)
    for i in np.flatnonzero(valid):
        weak = (pool >= x[i]).all(axis=1)
        front[i] = not np.any(weak & (pool > x[i]).any(axis=1))
    return front
