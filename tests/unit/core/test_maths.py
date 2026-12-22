import numpy as np
import pytest
from scipy import special

from process.core.maths import ellipe, ellipk


@pytest.mark.parametrize(
    ("scipy_func", "process_func"), [(special.ellipe, ellipe), (special.ellipk, ellipk)]
)
@pytest.mark.parametrize(
    "inputs",
    [np.linspace(0, 1.0, 1000), np.linspace(0.0, 100.0), np.linspace(-100.0, 0.0, 1000)],
)
def test_ellipe_scipy(scipy_func, process_func, inputs):
    np.testing.assert_array_almost_equal(process_func(inputs), scipy_func(inputs))
