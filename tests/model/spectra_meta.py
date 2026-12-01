"""What the peak-table tests compare: a fixture's peaks and integrals as
the app composes them, and the stored expectation under fixtures/result/."""

from werkzeug.datastructures import FileStorage

from chem_spectra.controller.helper.file_container import FileContainer
from chem_spectra.model.transformer import TransformerModel as TraModel

target_dir = './tests/fixtures/'
source_dir = 'source/'
result_dir = 'result/'

separator = '$$ === CHEMSPECTRA INTEGRALS AND MULTIPLETS ==='


def generated_peaks_meta(orig_filename, params=False):
    with open(target_dir + source_dir + orig_filename, 'rb') as f:
        file = FileContainer(FileStorage(f))
        molfile = FileContainer(FileStorage(None))
        _, ccp, _ = TraModel(file, molfile, params).jcamp2cvp()

    parts = ''.join(ccp.meta).split(separator)
    assert len(parts) == 2

    meta_content = parts[1]
    return meta_content


def generated_core(orig_filename, params=False):
    with open(target_dir + source_dir + orig_filename, 'rb') as f:
        file = FileContainer(FileStorage(f))
        molfile = FileContainer(FileStorage(None))
        nicv, _, _ = TraModel(file, molfile, params).jcamp2cvp()
    return nicv


def target_peaks_meta(filename):
    meta_target = open(target_dir + result_dir + filename, 'rb')
    return meta_target.read().decode('utf-8', errors='ignore')


def generated_composer(orig_filename, params=False):
    with open(target_dir + source_dir + orig_filename, 'rb') as f:
        file = FileContainer(FileStorage(f))
        molfile = FileContainer(FileStorage(None))
        _, composer, _ = TraModel(file, molfile, params).jcamp2cvp()
    return composer


# - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
#
# generate peaks + origin files
#
# - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
