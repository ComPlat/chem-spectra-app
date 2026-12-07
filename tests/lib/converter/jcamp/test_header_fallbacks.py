"""The header reads in JcampCurveConverter fall back on what they expect, and
on nothing else.

Each of these reads used a bare `except:`, which turned any failure into a
default -- a missing record, but equally a bug. They now catch the errors a
missing or malformed record raises, so those still fall back, and anything
else surfaces.

The files are the repo's own fixtures with one header edited, written to
tmp_path.
"""
import pytest

from chem_spectra.lib.converter.jcamp.base import JcampBaseConverter
from chem_spectra.lib.converter.jcamp.curve import JcampCurveConverter

SOURCE = './tests/fixtures/source/'


def _edited(tmp_path, name, old, new, count=-1):
    with open(SOURCE + name, encoding='utf-8', errors='ignore') as f:
        text = f.read()
    assert old in text
    path = tmp_path / name.split('/')[-1]
    path.write_text(text.replace(old, new, count), encoding='utf-8')
    return str(path)


def _convert(path):
    return JcampCurveConverter(JcampBaseConverter(path))


def test_an_unreadable_block_count_counts_as_one(tmp_path):
    converter = _convert(_edited(tmp_path, '1H.dx', '##BLOCKS=   2', '##BLOCKS= two'))

    assert converter.block_count == 1


def test_an_unreadable_observe_frequency_falls_back_to_sfo1(tmp_path):
    path = _edited(tmp_path, '1H.dx',
                   '##.OBSERVE FREQUENCY= 400.13240078',
                   '##.OBSERVE FREQUENCY= unknown')

    converter = _convert(path)

    assert converter.obs_freq == pytest.approx(400.13240078)
    assert converter.ys is not None


def test_an_unreadable_xfactor_falls_back_to_the_default(tmp_path):
    read = _convert(_edited(tmp_path, 'IR.dx', '##XFACTOR=1', '##XFACTOR=2'))
    unreadable = _convert(_edited(tmp_path, 'IR.dx', '##XFACTOR=1', '##XFACTOR=one'))

    # The fixture's own XFACTOR is 1, the same as the default; 2 shows the
    # record is read, so the 1.0 below is the fallback and not a read.
    assert read.factor['x'] == 2.0
    assert unreadable.factor['x'] == 1.0


# Converters that build their header dict in code (Bruker FID) can hold
# values that are not strings, or None. Those fall back as a malformed
# record does.

def test_a_block_count_that_is_not_a_string_counts_as_one():
    base = JcampBaseConverter(SOURCE + '1H.dx')
    base.dic['BLOCKS'] = [None]

    assert JcampCurveConverter(base).block_count == 1


def test_a_factor_record_that_is_not_a_string_falls_back_to_the_default():
    base = JcampBaseConverter(SOURCE + 'IR.dx')
    del base.dic['XFACTOR']
    base.dic['FACTOR'] = [(2.0, 3.0)]

    assert JcampCurveConverter(base).factor['x'] == 1.0


def test_a_bruker_fid_with_no_observe_frequency_still_converts(monkeypatch):
    """nmrglue's guess_udic can leave out `obs`; the FID converter then stores
    [None] as the observe frequency, which must read as no frequency."""
    import nmrglue as ng
    from werkzeug.datastructures import FileStorage

    from chem_spectra.controller.helper.file_container import FileContainer
    from chem_spectra.model.transformer import TransformerModel

    guess = ng.bruker.guess_udic

    def without_obs(dic, data, *args, **kwargs):
        udic = guess(dic, data, *args, **kwargs)
        udic[0].pop('obs', None)
        return udic

    monkeypatch.setattr(ng.bruker, 'guess_udic', without_obs)
    with open(SOURCE + 'bruker/1H.zip', 'rb') as handle:
        container = FileContainer(FileStorage(handle))
        _bases, composers, _invalid_molfile = TransformerModel(
            container, molfile=None, params={'ext': 'zip'},
        ).zip2cvp()

    # A processed Bruker upload answers a list of curves.
    if not isinstance(composers, list):
        composers = [composers]
    assert composers
    for composer in composers:
        assert composer.core.obs_freq is None
        assert len(composer.core.xs) > 0


def test_a_malformed_peak_row_drops_that_table_and_still_converts(tmp_path):
    """A stored table with a row that is not a number is dropped, as before,
    rather than raising; the peaks are then picked from the trace."""
    stored = [5.5, 6.6]  # the file's own edit table
    whole = _convert(SOURCE + 'edit/edit_1H.dx')
    assert whole.edit_peaks['x'] == stored

    path = _edited(tmp_path, 'edit/edit_1H.dx',
                   '##PEAK ASSIGNMENTS=(XYA)\n',
                   '##PEAK ASSIGNMENTS=(XYA)\n(not, a, row)\n')
    cut = _convert(path)

    assert cut.edit_peaks['x'] != stored
    assert cut.auto_peaks
    assert cut.ys is not None


class _BrokenBlocks(dict):
    def __getitem__(self, key):
        if key == 'BLOCKS':
            raise RuntimeError('a bug, not a missing record')
        return super().__getitem__(key)


def test_an_unexpected_error_in_a_header_read_is_not_swallowed():
    """The block count falls back when BLOCKS is absent (KeyError) or
    unreadable (ValueError). A different error there is a bug, and it now
    surfaces instead of becoming a block count of one."""
    base = JcampBaseConverter(SOURCE + 'IR.dx')
    base.dic = _BrokenBlocks(base.dic)

    with pytest.raises(RuntimeError, match='a bug'):
        JcampCurveConverter(base)


def test_each_factor_falls_back_on_its_own(tmp_path):
    """A missing YFACTOR leaves a readable XFACTOR read. The two were read
    as a pair, so one missing record reset both."""
    path = _edited(tmp_path, 'IR.dx', '##XFACTOR=1', '##XFACTOR=2')
    text = open(path, encoding='utf-8').read()
    yfactor = next(line for line in text.splitlines() if line.startswith('##YFACTOR='))
    with open(path, 'w', encoding='utf-8') as f:
        f.write(text.replace(yfactor + '\n', ''))

    converter = _convert(path)

    assert converter.factor['x'] == 2.0
