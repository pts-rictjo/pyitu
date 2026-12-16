import pytest
from pyitu.capabilities import get_capability, validate_model_request, require_implemented


def test_p452_scope_rejects_e_band():
    cap = get_capability("itu-r-p.452-18")
    assert cap.implementation_status == "not_implemented"
    assert validate_model_request(cap.model_id, frequency_ghz=10.0)["frequency_valid"]
    with pytest.raises(ValueError, match="0.1-50 GHz"):
        validate_model_request(cap.model_id, frequency_ghz=83.5)


def test_p452_time_and_distance_bounds():
    validate_model_request("itu-r-p.452-18", frequency_ghz=6.0,
                           time_percent=0.1, path_distance_km=2000)
    with pytest.raises(ValueError, match="time_percent"):
        validate_model_request("itu-r-p.452-18", frequency_ghz=6.0, time_percent=0.01)
    with pytest.raises(ValueError, match="path_distance"):
        validate_model_request("itu-r-p.452-18", frequency_ghz=6.0, path_distance_km=2001)


def test_p619_scope_and_fail_closed_implementation_status():
    result = validate_model_request("itu-r-p.619-6", frequency_ghz=[71.0, 86.0])
    assert result["mechanism_specific_validation_required"] is True
    with pytest.raises(ValueError, match="0.1-100 GHz"):
        validate_model_request("itu-r-p.619-6", frequency_ghz=101.0)
    with pytest.raises(NotImplementedError, match="not yet implemented"):
        require_implemented("itu-r-p.619-6")


def test_p619_attachment_c_is_partial_and_full_model_remains_fail_closed():
    cap = get_capability("itu-r-p.619-6")
    assert cap.implementation_status == "partial"
    request = validate_model_request(cap.model_id, frequency_ghz=83.5,
                                     mechanism="gaseous")
    assert request["mechanism_specific_validation_required"] is True
    with pytest.raises(NotImplementedError, match="not yet implemented"):
        require_implemented(cap.model_id)
