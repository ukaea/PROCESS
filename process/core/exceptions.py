"""Base exceptions from which other PROCESS exceptions are derived"""

from typing import Any

from jax.debug import callback


class ProcessError(Exception):
    """A base Exception to derive other PROCESS exceptions from"""

    def __init__(self, *args, **kwargs):
        super().__init__(*args)
        self._diagnostics = kwargs

    def __str__(self):
        """Exception message for ProcessError"""
        exception_message = super().__str__()
        diagnostics_message = "\n".join([
            f"\t{d}: {v!r}" for d, v in self._diagnostics.items()
        ])

        if diagnostics_message:
            return f"{exception_message}\n{diagnostics_message}"

        return exception_message


class ProcessValidationError(ProcessError):
    """Exception raised when validating PROCESS input.
    E.g. initial values, constraint/variable combinations, switch combinations
    """


class ProcessValueError(ProcessError, ValueError):
    """A ValueError in a PROCESS model."""


def raise_error_from_jax(msg: str):
    """Raises an exception from a JAX function via a callback.

    Usage
    -----
    ```python
    lax.cond(
        error_predicate,
        raise_error_from_jax,
        lambda *_: None,
        "My error message",
        {"my_diagnostic": 0.0},
    )
    ```
    """

    def _raise_error_from_jax(
        diagnostics: dict[str, Any] | None = None,
        *,
        error: type[ProcessError] = ProcessValueError,
    ):
        diagnostics = {} if diagnostics is None else diagnostics

        def _raise(msg, **kwargs):
            raise error(msg, **kwargs)

        callback(_raise, msg, **diagnostics)

    return _raise_error_from_jax
