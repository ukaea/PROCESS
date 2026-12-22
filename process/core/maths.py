"""Implementations of mathematic functions."""

import jax
import jax.numpy as jnp
from jax import lax

DEFAULT_AGM_TOLERANCE = 1e-10


@jax.jit
def _r_series_component(a, b, n):
    return 4**n * (a**4 - ((a**2 + b**2) / 2) ** 2)


@jax.jit
def _agm4_while_loop_body(a: dict[str, float | int]) -> dict[str, float | int]:
    n = a["n"] + 1
    ak1 = (a["ak"] + a["bk"]) / 2
    gk1 = (a["ak"] - a["bk"]) / 2
    bk1 = ((ak1**4) - (gk1**4)) ** 0.25

    return {"ak": ak1, "bk": bk1, "r": a["r"] + _r_series_component(ak1, bk1, n), "n": n}


@jax.jit(static_argnames=["tolerance"])
def _agm4(ak, bk, *, tolerance=DEFAULT_AGM_TOLERANCE):
    a_init = {"ak": ak, "bk": bk, "r": _r_series_component(ak, bk, 0), "n": 0}

    a = lax.while_loop(
        lambda a: jnp.abs(a["ak"] - a["bk"]) > tolerance, _agm4_while_loop_body, a_init
    )

    return (a["ak"] + a["bk"]) / 2, 1 - a["r"]


@jax.jit
def _agm(a, b):
    result, r = _agm4(jnp.sqrt(a), jnp.sqrt(b))
    return result**2, r


@jax.jit
def _ellipk_scalar_default(m):
    agm, _ = _agm(1.0, jnp.sqrt(1.0 - m))
    return jnp.pi / (2.0 * agm)


@jax.jit
def _ellipk_scalar(m):
    return lax.cond(
        m == 0.0,  # noqa: RUF069
        lambda _: jnp.pi / 2.0,
        lambda v: lax.cond(
            v == 1.0,  # noqa: RUF069
            lambda _: jnp.inf,
            lambda w: lax.cond(w > 1.0, lambda _: jnp.nan, _ellipk_scalar_default, w),
            v,
        ),
        m,
    )


@jax.jit
def _ellipe_scalar_default(m):
    correction = jnp.sqrt(1.0 - jnp.minimum(m, 0.0))
    transformed = jnp.where(m < 0.0, m / (m - 1.0), m)

    agm_result, r = _agm(1.0, jnp.sqrt(1.0 - transformed))
    return (jnp.pi / (2.0 * agm_result)) * r * correction


@jax.jit
def _ellipe_scalar(m):
    return lax.cond(
        m == 0.0,  # noqa: RUF069
        lambda _: jnp.pi / 2.0,
        lambda v: lax.cond(
            v == 1.0,  # noqa: RUF069
            lambda _: 1.0,
            lambda w: lax.cond(w > 1.0, lambda _: jnp.nan, _ellipe_scalar_default, w),
            v,
        ),
        m,
    )


@jnp.vectorize
def ellipe(m):
    """TODO"""
    return _ellipe_scalar(m)


@jnp.vectorize
def ellipk(m):
    """TODO"""
    return _ellipk_scalar(m)
