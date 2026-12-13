"""Exact arithmetic for the sufficient inequalities in Proof.md."""

from fractions import Fraction as Rational

if not __debug__:
    raise SystemExit("Refusing optimized Python: assertions must be enabled")


def verify(visibility, projective, weight, cutoff, source):
    half = Rational(1, 2)
    floor = Rational(816, 1000)
    assert half < visibility < projective < source <= 1
    assert 0 < floor and floor**2 < Rational(2, 3)
    assert projective**2 <= source**2 * Rational(2, 3)
    assert weight > 0 and cutoff > 1
    excess = (visibility - half) * cutoff
    large = (cutoff - 1) * (1 - visibility)**2 / 4 - (1 + weight) * visibility
    assert weight * projective < half
    near = weight * (projective - visibility) - excess
    slope = weight * cutoff * projective
    target = half + excess + weight * cutoff * visibility
    if slope * floor**2 >= half:
        method = "endpoint"
        far = half / floor + slope * floor - target
    else:
        method = "AM-GM squared"
        far = 2 * slope - target**2
    assert min(large, near, far) > 0
    print(f"v={visibility}: large={large}; near={near}; far ({method})={far}")


if __name__ == "__main__":
    assert Rational(9, 10) + Rational(1, 15) + Rational(42, 41 * 120) < 1
    verify(*map(Rational, (".5002", ".519", ".12", "10.1", "7/11")))
    verify(*map(Rational, (".501", ".560", ".18", "10.5", ".687")))
    print("PASS: both support-function certificates; second uses published w=0.687")
