"""curves.py: first RT curves in Python, a port of calibrate.rs (fit, fit_ransac_seeded, fit_bent), so that each part can be switched off.
A curve is (x knots, y knots). Checked against the saved curves and the logs by look_curves.py before use."""
import numpy as np

M = (1 << 64) - 1


def seed_mix(s):
    if s == 0:
        return 0
    z = (s + 0x9E3779B97F4A7C15) & M
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & M
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & M
    return z ^ (z >> 31)


def draws(seed, m, count):
    state, out = 0x2545F4914F6CDD1D ^ seed_mix(seed), np.empty(count, int)
    for i in range(count):
        state = (state * 6364136223846793005 + 1442695040888963407) & M
        out[i] = (state >> 33) % m
    return out


def fit(x, y):
    o = np.argsort(x, kind="stable")
    x, y, n = x[o], y[o], len(x)
    if n < 2:
        return np.array([]), np.array([])
    b = max(min(50, n // 10), 2)
    xk, yk, top = [], [], -np.inf
    for i in range(b):
        lo = i * n // b
        hi = max((i + 1) * n // b, lo + 1)
        u, v = np.median(x[lo:hi]), np.median(y[lo:hi])
        if xk and abs(u - xk[-1]) < 1e-12:
            continue
        top = max(top, v)
        xk.append(u)
        yk.append(top)
    return np.array(xk), np.array(yk)


def at(cal, x):
    return np.interp(x, *cal) if len(cal[0]) else x


def ransac(x, y, thresh, seed, iters=4000):
    """(curve, indices of the inliers)"""
    order = np.lexsort((np.arange(len(x)), y, x))
    u, v, n = x[order], y[order], len(x)
    if n < 10:
        return fit(x, y), order
    d = draws(seed, n, 2 * iters)
    i, j = d[::2], d[1::2]
    ok = abs(u[i] - u[j]) >= 1e-9
    i, j = i[ok], j[ok]
    m = (v[j] - v[i]) / (u[j] - u[i])
    b = v[i] - m * u[i]
    count = np.concatenate([(abs(v - (m[k:k + 200, None] * u + b[k:k + 200, None])) < thresh).sum(1) for k in range(0, len(m), 200)])
    k = int(count.argmax())  # the first of the largest, as in the code
    inl = np.flatnonzero(abs(v - (m[k] * u + b[k])) < thresh)
    for _ in range(4):
        new = np.flatnonzero(abs(v - at(fit(u[inl], v[inl]), u)) < thresh)
        stop = len(new) <= len(inl)
        inl = new
        if stop:
            break
    return fit(u[inl], v[inl]), order[inl]


def today(x, y, seed):
    cal, inl = ransac(x, y, 2.5, seed)
    for t in (1.0, 0.5, 0.3):
        if len(inl) < 50:
            break
        c, s = ransac(x[inl], y[inl], t, seed)
        if len(s) < 50:
            break
        cal, inl = c, inl[s]
    return cal, inl


def sloped(cal, low, high):
    x, y = cal
    n = len(x)
    part = max(n // 4, 3)
    if n < part:
        return cal

    def slope(i0):
        return np.median([(y[j] - y[i]) / (x[j] - x[i]) for i in range(i0, i0 + part) for j in range(i + 1, i0 + part)])
    a, b = slope(0), slope(n - part)
    xs, ys = list(x), list(y)
    if a > 0 and y[0] > low:
        xs.insert(0, x[0] - (y[0] - low) / a)
        ys.insert(0, low)
    if b > 0 and y[-1] < high:
        xs.append(x[-1] + (high - y[-1]) / b)
        ys.append(high)
    return np.array(xs), np.array(ys)


def bent(x, y, seed, rng, pool="all", ends=True, start=2.5, steps=(1.0, 0.5, 0.3)):
    end = (lambda c: sloped(c, *rng)) if ends else (lambda c: c)
    cal, inl = ransac(x, y, start, seed)
    cal = end(cal)
    for t in steps:
        for _ in range(5):
            near = abs(y - at(cal, x)) < t
            near = np.flatnonzero(near) if pool == "all" else np.sort(inl)[near[np.sort(inl)]]
            if len(near) < 50:
                return cal, inl
            stable = np.array_equal(near, inl)
            inl = near
            if stable:
                break
            cal = end(fit(x[inl], y[inl]))
    return cal, inl
