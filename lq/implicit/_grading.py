"""Per-cell grading rules, identical to the ones in lq.topologies."""

import numpy as np


def _parabola(a, b, n):
    x = np.linspace(0, 1, num=n)
    return -4 * b * (x - 0.5) ** 2 + b + a


def _checked(values, what):
    if not np.all(values > 0):
        raise ValueError(f"The grading rule gives a non-positive {what}: {values}")
    return values


def _unknown(rule):
    return ValueError(f"Rule '{rule}' does not exist. The acceptable rules are linear, sin, parabola")


def sheet_thicknesses(a, b, n, rule="linear"):
    """Thickness of each of the ``n`` cells along the grading direction."""
    if rule == "linear":
        t = np.linspace(a, b, n)
    elif rule == "sin":
        t = 0.5 * np.sin(np.linspace(0, n, num=n)) * (b - a) + 0.5 * (a + b)
    elif rule == "parabola":
        t = _parabola(a, b, n)
    else:
        raise _unknown(rule)
    return _checked(t, "thickness")


def beam_sizes(a, b, n, rule="linear", what="strut radius"):
    """Strut radius or node diameter of each of the ``n`` cells."""
    if rule == "linear":
        r = np.linspace(a, b, n)
    elif rule == "sin":
        r = np.sin(np.linspace(a, b, n) * 12) + a + b
    elif rule == "parabola":
        r = _parabola(a, b, n)
    else:
        raise _unknown(rule)
    return _checked(r, what)
