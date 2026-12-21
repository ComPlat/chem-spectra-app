import pytest
from chem_spectra.lib.composer.base import BaseComposer
from chem_spectra.lib.converter.jcamp.base import JcampBaseConverter

source_nmr = './tests/fixtures/source/1H.dx'

@pytest.fixture
def jcamp_file_1h():
    return source_nmr  

def test_init_ni_composer_success(jcamp_file_1h):
    base_converter = JcampBaseConverter(jcamp_file_1h)
    composer = BaseComposer(core=base_converter)

    assert composer is not None
    assert composer.core == base_converter

def test_base_composer_generate_original_metadata_headers(jcamp_file_1h):
    base_converter = JcampBaseConverter(jcamp_file_1h)
    composer = BaseComposer(core=base_converter)
    headers = composer._header_original_metadata()
    assert headers == [
      '\n',
      '$$ === CHEMSPECTRA ORIGINAL METADATA ===\n',
    ]

def test_base_composer_generate_original_metadata(jcamp_file_1h):
    base_converter = JcampBaseConverter(jcamp_file_1h)
    metadata = {"__comments": ["first comment, second comment"], ".AVERAGES": "16", ".SHIFT REFERENCE": ["INTERNAL", "CDCl3", 1, 15.91938], "#.AVERAGES": "16",}
    base_converter.dic = metadata
    composer = BaseComposer(core=base_converter)
    auto_metadata = composer.generate_original_metadata()
    assert auto_metadata == [
      '\n',
      '$$ === CHEMSPECTRA ORIGINAL METADATA ===\n',
      '###.AVERAGES= 16\n',
      '###.SHIFT REFERENCE= INTERNAL, CDCl3, 1, 15.91938\n',
      '###.AVERAGES= 16\n',
      '\n\n'
    ]

def test_base_composer_generate_original_metadata_keeps_xypoints_when_not_ntuples(jcamp_file_1h):
    # XYPOINTS is the authoritative data table for XYPOINTS-classified
    # spectra (e.g. HPLC) and must still appear in the original-metadata
    # dump when the source isn't NTUPLES.
    base_converter = JcampBaseConverter(jcamp_file_1h)
    metadata = {
        "DATACLASS": ["XYPOINTS"],
        ".AVERAGES": "16",
        "XYPOINTS": ["(XY..XY)\n999, 999;\n888, 888;"],
    }
    base_converter.dic = metadata
    composer = BaseComposer(core=base_converter)
    auto_metadata = composer.generate_original_metadata()
    assert auto_metadata == [
      '\n',
      '$$ === CHEMSPECTRA ORIGINAL METADATA ===\n',
      '###.AVERAGES= 16\n',
      '###XYPOINTS= (XY..XY)\n999, 999;\n888, 888;\n',
      '\n\n'
    ]

def test_base_composer_generate_original_metadata_ignores_xypoints_for_ntuples(jcamp_file_1h):
    # A stray top-level XYPOINTS LDR alongside NTUPLES-classified data (e.g.
    # MASS SPECTRUM / LC-MS) duplicates the real NTUPLES data table and must
    # not leak into the CHEMSPECTRA ORIGINAL METADATA dump, same as
    # XYDATA/XYDATA_OLD already don't.
    #
    # DATATABLE is here for the same reason and is the one the block-aware
    # read newly exposes: the flat read never surfaced it, so without it the
    # whole encoded spectrum landed in the dump.
    base_converter = JcampBaseConverter(jcamp_file_1h)
    metadata = {
        "DATACLASS": ["NTUPLES"],
        ".AVERAGES": "16",
        "XYPOINTS": ["(XY..XY)\n999, 999;\n888, 888;"],
        "XYDATA_OLD": ["(XY..XY)\n999, 999;\n888, 888;"],
        "DATATABLE": ["(X++(Y..Y))\n777, 777;\n666, 666;"],
    }
    base_converter.dic = metadata
    composer = BaseComposer(core=base_converter)
    auto_metadata = composer.generate_original_metadata()
    assert auto_metadata == [
      '\n',
      '$$ === CHEMSPECTRA ORIGINAL METADATA ===\n',
      '###.AVERAGES= 16\n',
      '\n\n'
    ]

# -- the solvent reference a request sends wins, 0 included -------------------

from chem_spectra.lib.converter.share import Params, parse_params  # noqa: E402

OLD_REFERENCE = {
    '$CSSOLVENTNAME': ['Chloroform-d (s)'],
    '$CSSOLVENTVALUE': ['7.26'],
    '$CSSOLVENTX': ['7.31'],
}


def _sample_description(jcamp_file, **sent):
    base_converter = JcampBaseConverter(jcamp_file)
    base_converter.dic = {**base_converter.dic, **OLD_REFERENCE}
    base_converter.params = Params({
        **base_converter.params,
        'ref_name': None, 'ref_value': None, 'select_x': None, **sent,
    })
    composer = BaseComposer(core=base_converter)
    return ''.join(composer._create_sample_description())


@pytest.mark.parametrize('zero', [0, 0.0, '0', '0.00'])
def test_a_reference_of_zero_is_written_not_the_files_old_one(jcamp_file_1h, zero):
    """`or` took a numeric 0 for "not sent" and wrote the file's old
    reference back, so a TMS reference at 0.00 ppm could not be saved."""
    text = _sample_description(
        jcamp_file_1h, ref_name='TMS', ref_value=zero, select_x=zero)

    assert '##$CSSOLVENTNAME=TMS\n' in text
    assert '##$CSSOLVENTVALUE=7.26' not in text
    assert '##$CSSOLVENTX=7.31' not in text


def test_a_reference_not_sent_keeps_the_files_one(jcamp_file_1h):
    text = _sample_description(jcamp_file_1h, ref_value='', select_x=None)

    assert '##$CSSOLVENTNAME=Chloroform-d (s)\n' in text
    assert '##$CSSOLVENTVALUE=7.26\n' in text
    assert '##$CSSOLVENTX=7.31\n' in text


def test_a_peak_picked_at_zero_ppm_is_referenced():
    """`select_x and float(select_x) != 0.0` skipped the shift for a peak at
    0.00 ppm: no client sends 0 to mean "nothing picked"."""
    params = parse_params({
        'select_x': '0', 'ref_name': 'Chloroform-d (s)', 'ref_value': '7.26'})

    assert params['delta'] == pytest.approx(7.26)


@pytest.mark.parametrize('select_x', [None, ''])
def test_no_picked_peak_shifts_nothing(select_x):
    params = parse_params({
        'select_x': select_x, 'ref_name': 'Chloroform-d (s)', 'ref_value': '7.26'})

    assert params['delta'] == 0.0


# -- an empty record is left out -----------------------------------------------

def test_an_empty_shift_reference_is_not_written():
    """NMRium's JCAMP loader reads `##.SHIFT REFERENCE=` with a regex and
    fails on an empty value (`null.groups`): files carrying the empty record,
    written before #219, no longer open there (chemotion#525). The composer
    writes a header record only when it has a value."""
    from chem_spectra.lib.composer.curve import CurveComposer
    from chem_spectra.lib.converter.jcamp.curve import JcampCurveConverter

    converter = JcampCurveConverter(JcampBaseConverter('./tests/fixtures/source/1H.dx', {}))
    converter.dic = {**converter.dic, '.SHIFTREFERENCE': ['']}
    header = ''.join(CurveComposer(converter)._header_nmr())

    assert '##.SHIFT REFERENCE=' not in header
