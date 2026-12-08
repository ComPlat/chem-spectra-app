import pytest
import requests
from werkzeug.datastructures import FileStorage
from chem_spectra.controller.helper.file_container import FileContainer
from chem_spectra.model.concern.property import decorate_sim_property, __simulate_nmr
from chem_spectra.model.inferencer import InferencerModel, PredictorNotConfigured

target_dir = './tests/fixtures/'
source_dir = 'source/'

class TestConverterObject:
    def __init__(self, layout='1H'):
        self.ncl = layout
        self.simu_peaks = False

@pytest.fixture
def parameters():
    normal_1H_jbcv = TestConverterObject()
    normal_13C_jbcv = TestConverterObject(layout='13C')


    return {"normal_1H_jbcv": normal_1H_jbcv, "normal_13C_jbcv": normal_13C_jbcv}

def test_simulate_nmr_1H_without_molfile(parameters):
    normal_1H_jbcv = parameters["normal_1H_jbcv"]
    jbcv = __simulate_nmr(normal_1H_jbcv, None)
    assert jbcv["invalid_molfile"] is True
    assert jbcv["origin_jbcv"] is not None
    assert jbcv["origin_jbcv"]  == normal_1H_jbcv

def test_simulate_nmr_13C_without_molfile(parameters):
    normal_13C_jbcv = parameters["normal_13C_jbcv"]
    jbcv = __simulate_nmr(normal_13C_jbcv, None)
    assert jbcv["invalid_molfile"] is True
    assert jbcv["origin_jbcv"] is not None
    assert jbcv["origin_jbcv"]  == normal_13C_jbcv

def test_simulate_nmr_with_invalid_molfile(parameters):
    with open(target_dir + source_dir + '/molfile/invalid_molfile.mol', 'rb') as f:
        molfile = FileContainer(FileStorage(f))

    normal_1H_jbcv = parameters["normal_1H_jbcv"]
    jbcv = __simulate_nmr(normal_1H_jbcv, molfile)
    assert jbcv["invalid_molfile"] is True
    assert jbcv["origin_jbcv"] is not None
    assert jbcv["origin_jbcv"]  == normal_1H_jbcv

class _Answer:
    def __init__(self, payload):
        self._payload = payload

    def json(self):
        if isinstance(self._payload, Exception):
            raise self._payload
        return self._payload


def _molfile():
    with open(target_dir + source_dir + '/molfile/svs813f1_B.mol', 'rb') as f:
        return FileContainer(FileStorage(f))


@pytest.mark.parametrize('layout', ['1H', '13C'])
def test_simulate_nmr_sets_the_predicted_shifts_sorted(layout, monkeypatch):
    """The prediction service is stubbed: these used to call it for real
    outside an application context, which raised, and passed only because
    a broad except swallowed the error."""
    answer = {'result': [{'shifts': [{'prediction': 7.2}, {'prediction': 1.1}]}]}
    monkeypatch.setattr(InferencerModel, '_predict_nmr', lambda self: _Answer(answer))

    jbcv = __simulate_nmr(TestConverterObject(layout=layout), _molfile())

    assert isinstance(jbcv, TestConverterObject)
    assert jbcv.simu_peaks == [1.1, 7.2]


@pytest.mark.parametrize('failure', [
    requests.ConnectionError('down'),
    PredictorNotConfigured('no URL_NSHIFTDB'),
])
def test_simulate_nmr_without_a_service_leaves_no_peaks(failure, monkeypatch):
    def fail(self):
        raise failure
    monkeypatch.setattr(InferencerModel, '_predict_nmr', fail)

    jbcv = __simulate_nmr(TestConverterObject(), _molfile())

    assert jbcv.simu_peaks == []


@pytest.mark.parametrize('payload', [ValueError('not JSON'), {}, {'result': []}])
def test_simulate_nmr_with_an_odd_answer_leaves_no_peaks(payload, monkeypatch):
    monkeypatch.setattr(InferencerModel, '_predict_nmr', lambda self: _Answer(payload))

    jbcv = __simulate_nmr(TestConverterObject(), _molfile())

    assert jbcv.simu_peaks == []


def test_simulate_nmr_lets_a_bug_surface(monkeypatch):
    def bug(self):
        raise RuntimeError('Working outside of application context.')
    monkeypatch.setattr(InferencerModel, '_predict_nmr', bug)

    with pytest.raises(RuntimeError):
        __simulate_nmr(TestConverterObject(), _molfile())

def test_decorate_sim_property_no_nmrsimulate_no_molfile(parameters):
    normal_1H_jbcv = parameters["normal_1H_jbcv"]

    jbcv = decorate_sim_property(normal_1H_jbcv, None)
    assert jbcv == normal_1H_jbcv

def test_decorate_sim_property_1H_no_nmrsimulate(parameters):
    with open(target_dir + source_dir + '/molfile/svs813f1_B.mol', 'rb') as f:
        molfile = FileContainer(FileStorage(f))

    normal_1H_jbcv = parameters["normal_1H_jbcv"]

    jbcv = decorate_sim_property(normal_1H_jbcv, molfile)
    assert jbcv == normal_1H_jbcv


def test_decorate_sim_property_13C_no_nmrsimulate(parameters):
    with open(target_dir + source_dir + '/molfile/svs813f1_B.mol', 'rb') as f:
        molfile = FileContainer(FileStorage(f))

    normal_13C_jbcv = parameters["normal_13C_jbcv"]

    jbcv = decorate_sim_property(normal_13C_jbcv, molfile)
    assert jbcv == normal_13C_jbcv

def test_decorate_sim_property_no_molfile(parameters):
    normal_1H_jbcv = parameters["normal_1H_jbcv"]

    jbcv = decorate_sim_property(normal_1H_jbcv, None, True)
    assert jbcv == normal_1H_jbcv

def test_decorate_sim_property_1H_invalid_molfile(parameters):
    with open(target_dir + source_dir + '/molfile/invalid_molfile.mol', 'rb') as f:
        molfile = FileContainer(FileStorage(f))

    normal_1H_jbcv = parameters["normal_1H_jbcv"]

    jbcv = decorate_sim_property(normal_1H_jbcv, molfile, True)
    assert jbcv is not None
    assert jbcv["invalid_molfile"] is True
    assert jbcv["origin_jbcv"] is not None
    assert jbcv["origin_jbcv"]  == normal_1H_jbcv

def test_decorate_sim_property_1H(parameters, monkeypatch):
    answer = {'result': [{'shifts': [{'prediction': 2.0}]}]}
    monkeypatch.setattr(InferencerModel, '_predict_nmr', lambda self: _Answer(answer))
    normal_1H_jbcv = parameters["normal_1H_jbcv"]

    jbcv = decorate_sim_property(normal_1H_jbcv, _molfile(), True)

    assert jbcv is normal_1H_jbcv
    assert jbcv.simu_peaks == [2.0]

def test_decorate_sim_property_13C_invalid_molfile(parameters):
    with open(target_dir + source_dir + '/molfile/invalid_molfile.mol', 'rb') as f:
        molfile = FileContainer(FileStorage(f))

    normal_13C_jbcv = parameters["normal_13C_jbcv"]

    jbcv = decorate_sim_property(normal_13C_jbcv, molfile, True)
    assert jbcv is not None
    assert jbcv["invalid_molfile"] is True
    assert jbcv["origin_jbcv"] is not None
    assert jbcv["origin_jbcv"]  == normal_13C_jbcv

def test_decorate_sim_property_13C(parameters, monkeypatch):
    answer = {'result': [{'shifts': [{'prediction': 2.0}]}]}
    monkeypatch.setattr(InferencerModel, '_predict_nmr', lambda self: _Answer(answer))
    normal_13C_jbcv = parameters["normal_13C_jbcv"]

    jbcv = decorate_sim_property(normal_13C_jbcv, _molfile(), True)

    assert jbcv is normal_13C_jbcv
    assert jbcv.simu_peaks == [2.0]
