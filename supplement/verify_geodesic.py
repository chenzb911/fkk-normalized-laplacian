"""Exhaust all geodesic witness boxes using exact rational arithmetic."""
from fractions import Fraction as F
from math import ceil

H = F(2, 13)
U = F(5, 4)
ZERO = F(0)
ONE = F(1)


def positive(x):
    return max(ZERO, x)


def extra_mass(count, endpoint, deficit_sum):
    """Positive squared mass on count coordinates near an endpoint."""
    if count == 0:
        return ZERO
    return count * positive(endpoint - deficit_sum / count)**2


def feasible(distance, r, s, a, A, t, T):
    """Necessary conditions on the closed box [a,A] × [t,T]."""
    b, B = 1 - A, 1 - a
    e, w = H * T, H * (1 - t)
    l, j = min(ONE, r * e), min(ONE, s * w)

    if distance == 2:
        # The shared vertex has deficit in [lo,hi] from the maximum.
        lo, hi = 1 - j, l
        if lo > hi:
            return False
        middle = positive(max(a - hi, lo - A))**2
        top = extra_mass(r - 1, a, r * e - lo)
        bottom = extra_mass(s - 1, b, s * w - 1 + hi)
        return a*a + b*b + middle + top + bottom <= U

    if a*a + b*b + r*positive(a - e)**2 + s*positive(b - w)**2 > U:
        return False

    def middle_bound(aa, AA, bb, rate, k, near, far):
        # At least D neighbors are needed for the edge toward the other end.
        # Actual callers have rate>0 even for boxes adjoining 0 or 1.
        D = max(2, ceil((1 - far) / ((k + 1) * rate)))
        X = positive(aa - near - rate)
        if D*X*X + positive(aa - near)**2 + bb*bb > U:
            return None
        return (D + 2)*X*X - 2*positive(AA - bb + far)*X

    top = middle_bound(a, A, b, e, r, l, j)
    bottom = middle_bound(b, B, a, w, s, j, l)
    if top is None or bottom is None:
        return False
    four = a*a + b*b + positive(a - l)**2 + positive(b - j)**2
    return (four + max(top, extra_mass(r - 1, a, r * e))
            + max(bottom, extra_mass(s - 1, b, s * w)) <= U)


def survives(distance, r, s, a, A, t, T, levels):
    if not feasible(distance, r, s, a, A, t, T):
        return False
    if levels == 0:
        return True
    amid, tmid = (a+A)/2, (t+T)/2
    return any(survives(distance, r, s, a0, a1, t0, t1, levels-1)
               for a0, a1 in ((a, amid), (amid, A))
               for t0, t1 in ((t, tmid), (tmid, T)))


def check(levels=7):
    for distance in (2,3):
        remaining = [(r,s) for r in range(1,11) for s in range(1,406)
                     if survives(distance,r,s,F(1,2),ONE,ZERO,ONE,levels)]
        print(f"distance {distance}, surviving degree pairs {remaining}", flush=True)
        if remaining:
            raise SystemExit(1)


if __name__ == "__main__":
    check()
