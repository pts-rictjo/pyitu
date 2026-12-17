import numpy as np
import pytest

from pyitu import (
    PropagationResult, TerrainDiffractionResult,
    p526_single_rounded_obstacle_diffraction_loss,
    p526_double_isolated_edges_diffraction_loss,
    p526_multiple_cylinder_diffraction_loss,
    as_terrain_diffraction_result,
)


def _j(v):
    if v <= -0.78:
        return 0.0
    return max(6.9 + 20*np.log10(np.sqrt((v-0.1)**2+1)+v-0.1), 0.0)


def test_rounded_obstacle_equations_independent_scalar_reference():
    h, d1, d2, f, radius = 18.0, 2.4, 3.1, 12.0, 85.0
    lam = 0.299792458/f
    d1m, d2m = d1*1000, d2*1000
    v = h*np.sqrt(2*(d1m+d2m)/(lam*d1m*d2m))
    m = radius*((d1m+d2m)/(d1m*d2m))/((np.pi*radius/lam)**(1/3))
    n = h*(np.pi*radius/lam)**(2/3)/radius
    if m*n <= 4:
        t = 7.2*np.sqrt(m)-(2-12.5*n)*m+3.6*m**1.5-0.8*m**2
    else:
        t = -6-20*np.log10(m*n)+7.2*np.sqrt(m)-(2-17*n)*m+3.6*m**1.5-0.8*m**2
    expected = max(_j(v)+t, 0)
    out = p526_single_rounded_obstacle_diffraction_loss(h,d1,d2,f,radius)
    assert isinstance(out, TerrainDiffractionResult)
    assert float(out.attenuation_db) == pytest.approx(expected, rel=1e-12)
    assert out.provenance["equations"] == [31,32,33,34,35,36]


def test_double_isolated_edges_equations_independent_scalar_reference():
    h1, h2, a, b, c, f = 45., 48., 0.8, 1.1, 0.9, 18.
    h1p = h1 - h2*a/(a+b)
    h2p = h2 - h1*c/(b+c)
    lam = 0.299792458/f
    v1 = .0316*h1p*np.sqrt(2*(a+b)/(lam*a*b))
    v2 = .0316*h2p*np.sqrt(2*(b+c)/(lam*b*c))
    l1,l2 = _j(v1),_j(v2)
    assert l1 > 15 and l2 > 15
    lc = 10*np.log10(((a+b)*(b+c))/(b*(a+b+c)))
    out = p526_double_isolated_edges_diffraction_loss(h1,h2,a,b,c,f)
    assert float(out.attenuation_db) == pytest.approx(l1+l2+lc, rel=1e-12)


def test_double_edge_rejects_outside_equation_39_validity_domain():
    with pytest.raises(ValueError, match="exceed about 15 dB"):
        p526_double_isolated_edges_diffraction_loss(1,1,1,1,1,1)


def test_multiple_cylinder_equations_and_contract_json():
    h = np.array([22., 28.])
    radius = np.array([60., 90.])
    s1 = np.array([900., 1100.])
    s2 = np.array([1200., 800.])
    f = 15.
    sub = np.array([1.2, 0.8, 1.1])
    out = p526_multiple_cylinder_diffraction_loss(h,radius,s1,s2,f,sub)
    lam = 0.299792458/f
    v = h*np.sqrt(2*(s1+s2)/(lam*s1*s2))
    m = radius*((s1+s2)/(s1*s2))/((np.pi*radius/lam)**(1/3))
    n = h*(np.pi*radius/lam)**(2/3)/radius
    t = np.where(m*n <= 4,
        7.2*np.sqrt(m)-(2-12.5*n)*m+3.6*m**1.5-.8*m**2,
        -6-20*np.log10(m*n)+7.2*np.sqrt(m)-(2-17*n)*m+3.6*m**1.5-.8*m**2)
    cyl = np.maximum(np.array([_j(vv) for vv in v])+t,0)
    pa = s1[0]*np.prod(s2)*(s1[0]+np.sum(s2))
    pb = s1[0]*s2[-1]*np.prod(s1+s2)
    cn = np.sqrt(pa/pb)
    expected = max(cyl.sum()+sub.sum()-20*np.log10(cn),0)
    assert isinstance(out, TerrainDiffractionResult)
    assert out.to_dict()["terrain_diffraction"]["contract_version"] == "1.0"
    assert out.to_dict()["terrain_diffraction"]["mechanism"] == "multiple_isolated_cylinders"
    assert float(out.attenuation_db) == pytest.approx(expected, rel=1e-12)
    assert out.components_db["subpath_diffraction"] == pytest.approx(sub.sum())


def test_generic_propagation_result_adapts_to_satellitic_contract():
    generic = PropagationResult(model="test", mode="deterministic", attenuation_db=2.5)
    adapted = as_terrain_diffraction_result(
        generic, mechanism="terrain_profile", frequency_ghz=83.5,
        geometry={"path_length_km": 5.0}, data_quality={"nodata_fraction": 0.0},
        applicability={"recommendation": "P.526-16"})
    assert isinstance(adapted, PropagationResult)
    assert isinstance(adapted, TerrainDiffractionResult)
    payload = adapted.to_dict()
    assert payload["attenuation_db"] == pytest.approx(2.5)
    assert payload["terrain_diffraction"]["geometry"]["path_length_km"] == 5.0
    assert payload["terrain_diffraction"]["frequency_ghz"] == pytest.approx(83.5)


def test_p526_subpath_attachment2_against_independent_scalar_calculation():
    from pyitu import p526_subpath_diffraction_loss
    d = np.array([0.0, 0.4, 0.8, 1.2, 1.6])
    h = np.array([10.0, 15.0, 65.0, 14.0, 12.0])
    f, ae = 12.0, 8500.0
    # Independent equation-by-equation scalar evaluation for interior points.
    di = d[1:-1]*1000
    div = d[-1]*1000-di
    ray = (h[0]*div+h[-1]*di)/(d[-1]*1000)
    terrain = h[1:-1] + di*div/(2*ae*1000)
    fresnel = np.sqrt((0.299792458/f)*di*div/(d[-1]*1000))
    cf = np.min((ray-terrain)/fresnel)
    v = -cf*np.sqrt(2)
    expected = _j(v)
    out = p526_subpath_diffraction_loss(d,h,f,effective_earth_radius_km=ae)
    assert float(out.attenuation_db) == pytest.approx(expected, rel=1e-12)
    assert out.provenance["equations"] == [124,125,126,127,128,129]


def test_p526_published_knife_edge_table_anchor():
    # P.526-16 Fig. 9 tabulates J(1) at approximately 14 dB.
    assert _j(1.0) == pytest.approx(13.926, abs=0.1)


def test_p619_figure10_obstruction_geometry_and_equation12a_anchor():
    from pyitu import p619_terrain_diffraction_loss
    # P.619-6 Fig. 10: 50 m station, -0.1 deg ray; at 24 km ray is 39.7 m.
    # Its illustrated obstacle top is 100 m, giving h=60.3 m. Fig. 10's
    # plotted diffraction parameter is approximately 4.9 at ~24 GHz.
    out = p619_terrain_diffraction_loss([0.0,24.0],[50.0,100.0],[0.05,0.0397],24.0)
    v = 0.08168*60.3*np.sqrt(24.0/24.0)
    assert float(out.diagnostics["dominant_diffraction_parameter_v"]) == pytest.approx(v, rel=1e-12)
    assert v == pytest.approx(4.9253, abs=0.01)
    assert isinstance(out, TerrainDiffractionResult)
    assert out.to_dict()["terrain_diffraction"]["mechanism"] == "single_dominant_terrain_edge"


def test_double_predominant_edge_equations_independent_scalar_reference():
    from pyitu import p526_double_isolated_edges_predominant_diffraction_loss
    h1,h2,a,b,c,f = 80.0,20.0,1.0,1.0,1.0,10.0
    lam=0.299792458/f
    r1=np.sqrt(lam*1000*(b+c)*1000/((a+b+c)*1000))
    r2=np.sqrt(lam*(a+b)*1000*c*1000/((a+b+c)*1000))
    if h1/r1 >= h2/r2:
        am,cm,hm,hs=a,c,h1,h2
    else:
        am,cm,hm,hs=c,a,h2,h1
    vm=hm*np.sqrt(2*((am+b+cm)*1000)/(lam*(am*1000)*((b+cm)*1000)))
    hs_sub=hs-hm*cm/(b+cm)
    vs=hs_sub*np.sqrt(2*((b+cm)*1000)/(lam*(b*1000)*(cm*1000)))
    pm=np.sqrt((2/lam)*(((am+b+cm)*1000)/(((b+cm)*1000)*(am*1000))))*hm
    q=np.sqrt((2/lam)*(((am+b+cm)*1000)/(((am+b)*1000)*(cm*1000))))*hs
    alpha=np.arctan(np.sqrt(((b*1000)*(am+b+cm)*1000)/((am*1000)*(cm*1000))))
    tc=(12-20*np.log10(2/(1-alpha/np.pi)))*(q/pm)**(2*pm)
    expected=max(_j(vm)+_j(vs)-tc,0)
    out=p526_double_isolated_edges_predominant_diffraction_loss(h1,h2,a,b,c,f)
    assert float(out.attenuation_db)==pytest.approx(expected,rel=1e-12)
    assert out.provenance["equations"] == [31,41,42,43]


def test_contract_json_schema_is_valid_json_and_versioned():
    import json
    from pathlib import Path
    schema = json.loads((Path(__file__).parents[1] / "docs" / "terrain-diffraction-result.schema.json").read_text())
    assert schema["$schema"].endswith("2020-12/schema")
    assert schema["properties"]["terrain_diffraction"]["properties"]["contract_version"]["const"] == "1.0"


def test_p526_profile_to_cylinder_attachment1_scalar_fit_and_cascade_parity():
    from pyitu import p526_profile_cylinder_diffraction_loss, p526_multiple_cylinder_diffraction_loss
    d=np.array([0.,1.,2.,3.,4.])
    h=np.array([0.,10.,100.,10.,0.])
    f,ae=10.,8500.
    out=p526_profile_cylinder_diffraction_loss(d,h,f,effective_earth_radius_km=ae)
    assert out.diagnostics["stretched_string_indices"] == [0,2,4]
    rec=out.diagnostics["fitted_obstacles"][0]
    # Independent Attachment-1 scalar equations for the single-sample ridge.
    dwx=2000.;dyz=2000.;dwz=4000.;ae_m=ae*1000
    alpha_w=(100.-0.)/dwx-dwx/(2*ae_m)
    alpha_z=(100.-0.)/dyz-dyz/(2*ae_m)
    alpha_e=dwz/ae_m
    theta=alpha_w+alpha_z+alpha_e
    dwv=dwx
    hv=100.
    dvz=dwz-dwv
    hh=hv+dwv*dvz/(2*ae_m)
    pidx,qidx=1,3
    dpx=1000.;dyq=1000.;dpq=2000.
    t=(100.-10.)/dpx+(100.-10.)/dyq-dpq/ae_m
    s1=s2=2000.
    lam=.299792458/f
    nu=hh*np.sqrt(2*(s1+s2)/(lam*s1*s2))
    radius=(dpq/t)*(1-np.exp(-4*nu))**3
    assert rec["alpha_w_rad"] == pytest.approx(alpha_w)
    assert rec["alpha_z_rad"] == pytest.approx(alpha_z)
    assert rec["theta_rad"] == pytest.approx(theta)
    assert rec["height_m"] == pytest.approx(hh)
    assert rec["radius_m"] == pytest.approx(radius)
    manual=p526_multiple_cylinder_diffraction_loss(
        out.geometry["fitted_cylinder_height_m"],out.geometry["fitted_cylinder_radius_m"],
        out.geometry["distance_left_m"],out.geometry["distance_right_m"],f,
        out.diagnostics["subpath_losses_db"])
    assert float(out.attenuation_db)==pytest.approx(float(manual.attenuation_db))


def test_p526_profile_cylinder_requires_ground_height_for_terminal_radius_fit():
    from pyitu import p526_profile_cylinder_diffraction_loss
    # The ridge is adjacent to the transmitter, so Attachment-1 p is terminal.
    with pytest.raises(ValueError,match="terminal_ground_heights"):
        p526_profile_cylinder_diffraction_loss([0.,.1,.2,.3],[10.,100.,10.,0.],10.)
    out=p526_profile_cylinder_diffraction_loss([0.,.1,.2,.3],[10.,100.,10.,0.],10.,
        terminal_ground_heights_m_amsl=[0.,0.])
    assert np.isfinite(out.attenuation_db)


def test_p526_two_sample_subpath_returns_zero_without_non_json_infinities():
    from pyitu import p526_subpath_diffraction_loss
    out=p526_subpath_diffraction_loss([0.,1.],[10.,10.],10.)
    assert float(out.attenuation_db)==0.0
    assert out.diagnostics["minimum_normalized_clearance"] is None
    assert out.diagnostics["diffraction_parameter_v"] is None


def test_p526_profile_cylinder_extracts_multiple_obstacles_in_path_order():
    from pyitu import p526_profile_cylinder_diffraction_loss
    d=np.arange(9,dtype=float)
    h=np.array([0.,10.,100.,10.,0.,10.,80.,10.,0.])
    out=p526_profile_cylinder_diffraction_loss(d,h,10.)
    assert out.diagnostics["stretched_string_indices"] == [0,2,6,8]
    assert out.diagnostics["obstacle_groups"] == [[2],[6]]
    assert len(out.diagnostics["fitted_obstacles"]) == 2
    assert len(out.diagnostics["subpath_losses_db"]) == 3
    assert np.all(np.diff([r["vertex_m"] for r in out.diagnostics["fitted_obstacles"]]) > 0)
    assert np.all(np.asarray(out.geometry["fitted_cylinder_radius_m"]) > 0)


def test_finite_width_screen_clear_geometry_does_not_report_negative_loss():
    from pyitu import p526_finite_width_screen_diffraction_loss
    out=p526_finite_width_screen_diffraction_loss(
        [-100.,-100.,-100.],[1.,1.,1.],[1.,1.,1.],10.)
    assert float(out.attenuation_db) == 0.0
    assert float(out.diagnostics["minimum_diffraction_loss_db"]) == 0.0
    assert float(out.diagnostics["average_diffraction_loss_db"]) == 0.0


def test_cylinder_spreading_correction_is_diagnostic_not_negative_loss_component():
    from pyitu import p526_multiple_cylinder_diffraction_loss
    out=p526_multiple_cylinder_diffraction_loss(
        [20.,25.,30.],[50.,60.,70.],[325.81786074,5.55159389,10.64804922],
        [2230.55864067,9052.21648456,2644.27116259],10.,[0.,0.,0.,0.])
    assert out.diagnostics["correction_db"] < 0.0
    assert "successive_cylinder_correction" not in out.components_db
    assert np.isfinite(out.attenuation_db)
