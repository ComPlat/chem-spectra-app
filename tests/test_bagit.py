import tempfile
import zipfile

from chem_spectra.model.bagit import BagItModel

target_dir = './tests/fixtures/'
source_dir = 'source/bagit/cv'

def test_bagit_converter():
    target = target_dir + source_dir + '/File053_BagIt.zip'
    with tempfile.TemporaryDirectory() as td:
        with zipfile.ZipFile(target, 'r') as z:
            z.extractall(td)
          
        bgcv = BagItModel(td)
    assert len(bgcv.data) == 3
    assert len(bgcv.images) == 3