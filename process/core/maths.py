"""Implementations of mathematic functions."""

import numpy as np

AGM_TOLERANCE = 1e-10


def _r_series_component(a, b, n):
    return 4**n * (a**4 - ((a**2 + b**2) / 2) ** 2)


def _agm4(ak, bk):

    r = _r_series_component(ak, bk, 0)
    n = 0

    while np.abs(ak - bk) > AGM_TOLERANCE:
        n += 1
        ak1 = (ak + bk) / 2
        gk1 = (ak - bk) / 2
        bk1 = np.power((ak1**4) - (gk1**4), 1 / 4)

        ak = ak1
        bk = bk1
        r += _r_series_component(ak, bk, n)

    return (ak + bk) / 2, 1 - r


def _agm(a, b):
    result, r = _agm4(np.sqrt(a), np.sqrt(b))
    return result**2, r


def _ellipk_scalar(m):
    if m == 0.0:  # noqa: RUF069
        return np.pi / 2.0
    if m == 1.0:  # noqa: RUF069
        return np.inf
    if m > 1.0:
        return np.nan

    agm, _ = _agm(1.0, np.sqrt(1.0 - m))
    return np.pi / (2.0 * agm)


def _ellipe_scalar(m):
    if m == 0.0:  # noqa: RUF069
        return np.pi / 2.0
    if m == 1.0:  # noqa: RUF069
        return 1.0
    if m > 1.0:
        return np.nan
    if m < 0:
        return _ellipe_scalar(m / (m - 1)) * np.sqrt(1 - m)

    agm_result, r = _agm(1.0, np.sqrt(1.0 - m))
    return (np.pi / (2.0 * agm_result)) * r


@np.vectorize
def ellipe(m):
    """TODO"""
    return _ellipe_scalar(m)


@np.vectorize
def ellipk(m):
    """TODO"""
    return _ellipk_scalar(m)
