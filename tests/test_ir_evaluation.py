import json
import numpy as np
import pytest

from storca.ir_contracts import sha256_file
from storca.ir_evaluation import OBSERVABLE, evaluate_manifest, write_evaluation


def test_line_measure_does_not_invent_width_or_absolute_amplitude_comparison():
    from storca.ir_evaluation import compare_line_measure
    r=compare_line_measure([1500.],[7.],np.arange(400.,4001.),np.ones(3601),{'band':[1000,2000]})['band']
    assert r['predicted']['integrated_intensity_km_mol']==7
    assert r['predicted']['moment_equivalent_fwhm_cm-1']==0
    assert r['predicted']['centroid_cm-1']==1500
    assert r['reference']['integrated_coefficient_cm-2']==1000
    assert r['absolute_strength_error'] is None and r['trace_rmse'] is None


def test_line_measure_exact_bounds_empty_region_and_no_extrapolation():
    from storca.ir_evaluation import compare_line_measure
    r=compare_line_measure([1000.],[1.],[400.,1000.,2000.],[2.,2.,2.],
                           {'empty':[500.5,800.5],'outside':[200,500]})
    assert r['empty']['reference']['integrated_coefficient_cm-2']==600
    assert r['empty']['predicted']['centroid_cm-1'] is None
    assert r['outside']['status']=='insufficient_reference_coverage'
    with pytest.raises(ValueError,match='Invalid line measure'):
        compare_line_measure([1000.],[-1.],[400.,1000.,2000.],[2.,2.,2.],{'band':[400,2000]})


def fixture(tmp_path, *, missing_pressure=False, fraction=1):
    x = np.arange(400.,4001.)
    strength = np.exp(-((x-1700)/50)**2)
    # c=.1 mol/L gives alpha=10*strength. An intentional factor-of-two
    # prediction error must survive scoring, unlike peak-normalized metrics.
    for name,values in [('prediction',2*strength),('reference',10*strength)]:
        (tmp_path/f'{name}.csv').write_text('wave,value\n'+''.join(f'{a},{b}\n' for a,b in zip(x,values)))
    condition = dict(observable=OBSERVABLE,phase='liquid',composition={'CO':1},
                     temperature_K=299.15,pressure_bar=None if missing_pressure else 1,
                     resolution_cm_1=2,apodization='gaussian')
    def desc(name,quantity):
        path=tmp_path/f'{name}.csv'
        return dict(path=path.name,sha256=sha256_file(path),wavenumber_column='wave',
                    value_column='value',quantity=quantity)
    prediction=desc('prediction','napierian_strength_density')
    prediction.update(normalization='unit_area_profiles_per_molecule',concentration={'concentration_mol_L':.1})
    manifest=dict(schema_version=1,prediction=dict(spectrum=prediction,condition=condition,
                  represented_population_fraction=fraction), reference=dict(spectrum=desc('reference',OBSERVABLE),condition=condition))
    path=tmp_path/'manifest.json';path.write_text(json.dumps(manifest))
    return path,manifest


def test_physical_conversion_preserves_amplitude_error(tmp_path):
    path,_=fixture(tmp_path)
    report=evaluate_manifest(path)
    assert report['status']=='condition_matched_trace_comparison'
    assert np.isclose(report['regions']['full']['integrated_strength_relative_error'],1)
    assert report['regions']['full']['rmse_cm-1']>0
    assert not report['experimental_predictor_validated']


@pytest.mark.parametrize('unknown,fraction',[(True,1),(False,.8),(False,None)])
def test_unknown_conditions_and_partial_population_are_diagnostics(tmp_path,unknown,fraction):
    path,_=fixture(tmp_path,missing_pressure=unknown,fraction=fraction)
    report=evaluate_manifest(path)
    assert report['status']=='diagnostic_only'
    if unknown:assert 'pressure_bar' in report['conditions']['unknown_or_unspecified']


def test_changed_source_relative_units_and_missing_normalization_rejected(tmp_path):
    path,manifest=fixture(tmp_path)
    source=tmp_path/'prediction.csv';source.write_text(source.read_text()+'4002,1\n')
    with pytest.raises(ValueError,match='hash changed'):evaluate_manifest(path)
    manifest['prediction']['spectrum']['sha256']=sha256_file(source)
    manifest['prediction']['spectrum']['quantity']='relative_intensity'
    path.write_text(json.dumps(manifest))
    with pytest.raises(ValueError,match='Unsupported quantity'):evaluate_manifest(path)
    manifest['prediction']['spectrum']['quantity']='napierian_strength_density'
    del manifest['prediction']['spectrum']['normalization'];path.write_text(json.dumps(manifest))
    with pytest.raises(ValueError,match='normalization'):evaluate_manifest(path)


def test_partial_spectral_overlap_never_extrapolates(tmp_path):
    path,manifest=fixture(tmp_path)
    source=tmp_path/'prediction.csv'
    source.write_text('wave,value\n1000,1\n1500,1\n2000,1\n')
    manifest['prediction']['spectrum']['sha256']=sha256_file(source)
    path.write_text(json.dumps(manifest));report=evaluate_manifest(path)
    assert report['regions']['full']['actual_range_cm-1']==[1000,2000]
    assert not report['regions']['full']['complete_requested_coverage']
    assert report['regions']['oh_envelope']['status']=='insufficient_common_coverage'


def test_writes_physical_report_and_preserves_conflicting_output(tmp_path):
    manifest, _ = fixture(tmp_path)
    output = tmp_path / "report.json"
    write_evaluation(manifest, output)

    report = json.loads(output.read_text())
    assert report["regions"]["full"]["integrated_strength_relative_error"] == pytest.approx(1)

    output.write_text("preserved evidence")
    with pytest.raises(RuntimeError, match="Refusing to overwrite"):
        write_evaluation(manifest, output)
    assert output.read_text() == "preserved evidence"
