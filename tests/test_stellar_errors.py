import numpy as np
import pytest

from hvs.rrl_distance import distance_error, metallicity_distance
from hvs.rv_nights import combine_night, constant_systemic_rv


def test_distance_modulus_and_correlated_calibration():
    distance = metallicity_distance(15.1, -2., 0.1, slope=.3, intercept=.4,
                                    extinction_ratio=3.)
    assert distance == pytest.approx(10.)
    # A perfectly correlated slope/intercept error cancels at [Fe/H] = -2.
    error = distance_error(distance, g_error=.01, feh=-2., feh_error=0.,
                           slope=.3, slope_error=.01, intercept_error=.02,
                           slope_intercept_covariance=.0002)
    assert error == pytest.approx(np.log(10) / 5 * distance * .01)


def test_independent_nights_and_shared_zero_point():
    mean, error = combine_night([21, 19, 21, 19], [2]*4, exposure_floor=0., night_floor=2.)
    assert mean == 20.
    assert error == pytest.approx(np.sqrt(5.))
    assert np.isnan(constant_systemic_rv([20], [2.])[-1])
    mean, systemic_error, probability = constant_systemic_rv([5., 15.], [1., 1.])
    assert mean == 10.
    assert systemic_error == pytest.approx(5.)
    assert probability < .01
