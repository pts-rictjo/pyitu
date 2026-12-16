import numpy as np
import pytest
from pyitu import ExceedanceCurve, PropagationResult


def test_deterministic_result_roundtrip():
    result = PropagationResult(model='itu-r-p.676-13-annex-1', mode='deterministic', edition='13',
        attenuation_db=np.array([0.1, 0.2]), components_db={'gas': [0.1, 0.2]}, provenance={'source': 'ERA5'})
    data = result.to_dict()
    assert data['attenuation_db'] == [0.1, 0.2]
    assert data['components_db']['gas'] == [0.1, 0.2]


def test_statistical_exceedance_contract():
    curve = ExceedanceCurve([0.01, 0.1, 1, 10], [20, 15, 8, 2])
    result = PropagationResult(model='itu-r-p.618-14', mode='statistical', exceedance_curves={'total': curve})
    assert result.to_dict()['exceedance_curves']['total']['probability_percent'] == [0.01, 0.1, 1.0, 10.0]


@pytest.mark.parametrize('prob,att', [([0.1, 0.1], [2, 1]), ([0.1, 1], [1, 2]), ([0, 1], [2, 1])])
def test_invalid_exceedance_curve_rejected(prob, att):
    with pytest.raises(ValueError):
        ExceedanceCurve(prob, att)


def test_statistical_result_requires_curve():
    with pytest.raises(ValueError):
        PropagationResult(model='p618', mode='statistical')
