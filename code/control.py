"""Common parameter convention for the calculators and circuit builders."""
from fractions import Fraction


def rational(value):
    """Use a float's shortest round-trip decimal. Never snap to a nearby ratio."""
    return Fraction(str(value)) if isinstance(value, float) else Fraction(value)


def control_order(alpha):
    """Return the exact control exponent and floor(1/alpha)."""
    alpha = rational(alpha)
    if not 0 < alpha <= 1:
        raise ValueError("require alpha in (0,1]")
    return alpha, alpha.denominator // alpha.numerator
