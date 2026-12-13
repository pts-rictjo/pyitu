from pyitu.registry import get_model, list_models, model_info, models_for_function


def test_registry_has_versioned_propagation_and_antenna_models():
    p676 = get_model("itu-r-p.676-13-annex-1")
    assert p676.recommendation == "ITU-R P.676-13"
    assert "gasattenuation" in p676.functions
    assert p676.source_url.startswith("https://www.itu.int/")
    assert get_model("itu-r-f.699-8-legacy").status == "legacy"
    assert get_model("tabulated-antenna-pattern-v1").recommendation is None


def test_registry_lookup_and_filtering_are_deterministic():
    assert len(list_models()) >= 8
    assert all(m.status == "legacy" for m in list_models(status="legacy"))
    assert get_model("itu-r-p.835-7-annex-1").status == "implemented"
    assert get_model("itu-r-p.835-7-annex-2").status == "implemented-with-caveats"
    assert models_for_function("f699_9")[0].id == "itu-r-f.699-9"
    info = model_info("itu-r-p.676-13-annex-1")
    assert isinstance(info["functions"], list)
