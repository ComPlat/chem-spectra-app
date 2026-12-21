"""The y-axis units we write back, and what it takes to change them.

ChemSpectra used to decide two things about a spectrum's y-axis without
consulting each other or the person who sent the file:

- whether to invert the data -- from its *shape* (`median < 0.5 * max`);
- what units to write -- from the *declared* string containing "absorb".

So an infrared file declaring `A.U.` had its numbers mirrored and its label
left alone, and an HPLC UV/VIS file declaring `ABSORBANCE` came back saying
`TRANSMITTANCE` -- the inverse quantity -- with the untouched original still
visible as `###YUNITS`. The file contradicted itself.

Both decisions now belong to the client, as an explicit instruction, and
nothing is inferred: `transmittance` converts, `T = 100 * 10**(-A)`, and says
so. Without it, `##YUNITS` is exactly what arrived.

`invert_y` is the second such instruction, and it is a **drawing** one. It
used to mirror the stored array with `max(y) - y` -- a display concern
implemented as a data mutation, which destroys the baseline, skews the
area-under-curve integration, travels into the exported JCAMP, and had to be
labelled `X - inverted`, a unit JCAMP-DX does not define. It now moves the
viewport instead: the y axis is drawn the other way up, the numbers are
untouched, and the request is recorded as `##$CSINVERTY` for renderers
downstream.

The need is regional rather than exotic -- DSC's exo-up against exo-down,
cyclic voltammetry's IUPAC against Texas sign convention, and indirect
photometric HPLC, where the analyte is a dip. Instrument software offers the
same toggle. What none of them do is rewrite the stored trace.
"""

import io
import json
import re
from pathlib import Path

import numpy as np
import pytest

from chem_spectra.lib.composer.curve import CurveComposer
from chem_spectra.lib.converter.jcamp.base import JcampBaseConverter
from chem_spectra.lib.converter.jcamp.reader import read_jcamp
from chem_spectra.lib.converter.jcamp.curve import (
    JcampCurveConverter, UnconvertibleSpectrum,
)
from chem_spectra.lib.converter.jcamp.units import is_transmittance_unit
from chem_spectra.lib.converter.jcamp.techniques import SPECTRUM_TECHNIQUES

ABSORBANCE_SHAPED = './tests/fixtures/source/JPK-948.jdx'   # declares ABSORBANCE
TRANSMITTANCE_SHAPED = './tests/fixtures/source/IR.dx'      # declares TRANSMITTANCE


def _probe(source, datatype, tmp_path, yunits=None, params=None):
    body = open(source).read()
    body = body.replace(
        re.search(r'##DATA TYPE=.*', body).group(0), '##DATA TYPE=' + datatype, 1)
    if yunits is not None:
        body = body.replace(
            re.search(r'##YUNITS=.*', body).group(0), '##YUNITS=' + yunits, 1)
    target = tmp_path / 'probe.jdx'
    target.write_text(body)
    return JcampCurveConverter(JcampBaseConverter(str(target), params))


def _absorbance_probe(tmp_path, datatype='INFRARED SPECTRUM', params=None):
    """A spectrum whose y really is absorbance: a low baseline with bands up to
    A = 2. No fixture has this -- JPK-948 declares ABSORBANCE but carries
    detector counts in the thousands, which the conversion rightly refuses.
    """
    xs = [400.0 + i for i in range(101)]
    ys = [0.02] * 101
    for centre, height in ((20, 2.0), (55, 1.2), (80, 0.6)):
        for offset, scale in ((-1, 0.4), (0, 1.0), (1, 0.4)):
            ys[centre + offset] = height * scale
    body = [
        '##TITLE=synthetic absorbance\n',
        '##JCAMP-DX=5.00\n',
        '##DATA TYPE=' + datatype + '\n',
        '##DATA CLASS=XYPOINTS\n',
        f'##FIRSTX={xs[0]}\n',
        f'##LASTX={xs[-1]}\n',
        f'##MINX={min(xs)}\n',
        f'##MAXX={max(xs)}\n',
        f'##MINY={min(ys)}\n',
        f'##MAXY={max(ys)}\n',
        f'##NPOINTS={len(xs)}\n',
        f'##FIRSTY={ys[0]}\n',
        '##XUNITS=1/CM\n',
        '##YUNITS=ABSORBANCE\n',
        '##XYPOINTS=(XY..XY)\n',
    ]
    body += [f'{x:.6f}, {y:.6f}\n' for x, y in zip(xs, ys, strict=True)]
    body.append('##END=\n')
    target = tmp_path / 'absorbance.jdx'
    target.write_text(''.join(body))
    return JcampCurveConverter(JcampBaseConverter(str(target), params))


# - - - with no instructions, nothing is touched - - -

@pytest.mark.parametrize('key', sorted(SPECTRUM_TECHNIQUES))
def test_declared_units_are_returned_unchanged(key, tmp_path):
    """Every technique in the registry, so one added later is covered too."""
    if key == 'MS':
        pytest.skip('MS has its own converter and composer')
    converter = _probe(ABSORBANCE_SHAPED, key, tmp_path, yunits='ABSORBANCE')
    assert converter.label['y'] == 'ABSORBANCE'


@pytest.mark.parametrize('declared', ['ABSORBANCE', 'A.U.', 'ARBITRARY', '%T'])
def test_infrared_is_not_special_cased_any_more(declared, tmp_path):
    """`ABSORBANCE` and `A.U.` were the two that went wrong, in opposite ways."""
    converter = _probe(TRANSMITTANCE_SHAPED, 'INFRARED SPECTRUM', tmp_path,
                       yunits=declared)
    assert converter.label['y'] == declared
    assert list(converter.ys) == list(converter.data)


def test_hplc_uv_vis_keeps_its_absorbance(tmp_path):
    """The case that prompted this: HPLC UV/VIS is always absorbance."""
    converter = _probe(ABSORBANCE_SHAPED, 'HPLC UV/VIS SPECTRUM', tmp_path,
                       yunits='ABSORBANCE')
    assert converter.label['y'] == 'ABSORBANCE'


def test_composed_units_agree_with_the_preserved_original(tmp_path):
    """The defect's real consequence, and what nothing asserted before."""
    converter = _probe(ABSORBANCE_SHAPED, 'HPLC UV/VIS SPECTRUM', tmp_path,
                       yunits='ABSORBANCE')
    meta = ''.join(CurveComposer(converter).meta)
    ours = re.search(r'^##YUNITS=(.*)$', meta, re.M).group(1).strip()
    original = re.search(r'^###YUNITS=(.*)$', meta, re.M).group(1).strip()
    assert ours == original == 'ABSORBANCE'


# - - - invert: the viewport, never the array - - -

def _rendered_ylim(converter, saved_figures):
    """The axis limits as drawn, read from the figure `tf_img` saved."""
    CurveComposer(converter).tf_img().close()
    return saved_figures[-1].axes[0].get_ylim()


def test_invert_leaves_the_numbers_alone(tmp_path):
    """The whole point. Same array, same units."""
    plain = _absorbance_probe(tmp_path)
    inverted = _absorbance_probe(tmp_path, params={'invert_y': True})
    assert list(inverted.ys) == list(plain.ys)
    assert inverted.label['y'] == plain.label['y']


def test_invert_does_not_invent_a_unit(tmp_path):
    """`ABSORBANCE - inverted` was a label JCAMP-DX cannot parse."""
    inverted = _absorbance_probe(tmp_path, params={'invert_y': True})
    assert 'inverted' not in inverted.label['y']


def test_the_mutation_is_gone_from_the_source():
    """Not merely unreachable from the API."""
    source = open('chem_spectra/lib/converter/jcamp/curve.py').read()
    assert 'np.max(ys) - ys' not in source
    assert '- inverted' not in source


def test_invert_draws_the_axis_the_other_way_up(tmp_path, saved_figures):
    """Measured from the render rather than asserted off the flag."""
    low, high = _rendered_ylim(_absorbance_probe(tmp_path), saved_figures)
    assert low < high, 'the plain render should ascend'

    top, bottom = _rendered_ylim(
        _absorbance_probe(tmp_path, params={'invert_y': True}), saved_figures)
    assert top > bottom, 'the inverted render should descend'
    assert (top, bottom) == pytest.approx((high, low)), (
        'only the direction should change, not the bounds')


def test_invert_is_recorded_for_renderers_downstream(tmp_path):
    """`##$CSINVERTY` is a viewing preference now, not a claim about the
    data -- which is what makes it safe to write."""
    composed = CurveComposer(
        _absorbance_probe(tmp_path, params={'invert_y': True}))
    assert '##$CSINVERTY=true' in ''.join(composed.meta)


def test_invert_and_transmittance_are_no_longer_exclusive(tmp_path):
    """They were, while inversion meant `max(%T) - %T` -- fractional
    absorptance, not linear in concentration and unlabellable. Nothing
    computes that any more: one converts the numbers, the other turns the
    picture over, so asking for both is coherent."""
    converter = _absorbance_probe(
        tmp_path, params={'transmittance': True, 'invert_y': True})
    assert converter.label['y'] == '% TRANSMITTANCE'
    assert min(converter.ys) == pytest.approx(1.0, abs=1e-4)


# - - - transmittance - - -

def test_transmittance_converts_and_relabels(tmp_path):
    """Percent, not the 0-1 ratio.

    %T is how instruments commonly present it; a 0-1 array is routinely
    misread as absorbance, which itself runs 0-2.5. `% TRANSMITTANCE` is not a
    JCAMP-DX unit -- 4.24 defines TRANSMITTANCE only as the ratio I_T/I_0 --
    so this is a readability choice, not spec conformance.
    """
    converter = _absorbance_probe(tmp_path, params={'transmittance': True})
    assert converter.label['y'] == '% TRANSMITTANCE'
    # T% = 100 * 10**(-A): the A = 2.0 band becomes 1.0, the 0.02 baseline ~95.5
    assert min(converter.ys) == pytest.approx(1.0, abs=1e-4)
    assert max(converter.ys) == pytest.approx(100 * 10 ** -0.02, abs=1e-4)


def test_transmittance_refuses_a_file_that_declares_transmittance(tmp_path):
    """What the file says outranks what its shape suggests.

    `IR.dx` declares `##YUNITS=TRANSMITTANCE`, so this is refused on a fact
    rather than on the median heuristic below -- which matters because that
    heuristic misfires on a heavily absorbing sample.
    """
    with pytest.raises(UnconvertibleSpectrum, match='already declares'):
        _probe(TRANSMITTANCE_SHAPED, 'INFRARED SPECTRUM', tmp_path,
               params={'transmittance': True})


@pytest.mark.parametrize('yunits', [
    'TRANSMITTANCE', '% TRANSMITTANCE', '%T', 'T', 'T%', 'TRANSMISSION',
    'Transmission (%)', 'transmittance [%]', 'Percent Transmittance',
])
def test_every_common_spelling_of_transmittance_is_refused(yunits, tmp_path):
    """Instrument exports rarely say exactly 'TRANSMITTANCE'.

    The data is absorbance-shaped on purpose -- median far below the maximum,
    as for a heavily absorbing %T trace -- so the median heuristic would let
    every one of these through, and only the unit can stop the conversion.
    """
    ys = [0.1] * 100
    ys[40:60] = [2.0] * 20
    with pytest.raises(UnconvertibleSpectrum, match='already declares'):
        JcampCurveConverter(JcampBaseConverter(
            _synthetic(tmp_path, ys, yunits=yunits), {'transmittance': True}))


@pytest.mark.parametrize('yunits', [
    'ABSORBANCE', 'Absorbance (a.u.)', 'OPTICAL DENSITY', 'ARBITRARY UNITS',
])
def test_units_that_are_not_transmittance_still_convert(yunits, tmp_path):
    """An exact set, so no unrelated unit blocks a conversion by accident.

    Absorbance under three spellings -- optical density is absorbance under
    its older name, OD = A -- and `ARBITRARY UNITS`, which names no quantity
    at all and so leaves the decision to the technique.
    """
    ys = [0.1] * 100
    ys[40:60] = [2.0] * 20
    converter = JcampCurveConverter(JcampBaseConverter(
        _synthetic(tmp_path, ys, yunits=yunits), {'transmittance': True}))
    assert converter.label['y'] == '% TRANSMITTANCE'


@pytest.mark.parametrize('yunits', [
    'TEMPERATURE', 'DEGREES CELSIUS', 'VOLTS', 'COUNTS',
])
def test_a_declared_unit_that_is_not_absorbance_is_refused(yunits, tmp_path):
    """This list used to include `TEMPERATURE`, as a unit that must not
    block a conversion. That was the wrong half of the question.

    The technique is the fallback for a file that says nothing, not an
    override for one that says something. A UV/VIS measurement absorbs, so
    `beer_lambert` let any declared unit through -- and a UV/VIS file whose y
    axis says TEMPERATURE was converted with `100 * 10**(-t)` and stamped
    `##$CSTRANSMITTANCE=true`, which refuses every later conversion. The
    units that genuinely name nothing are listed instead, and they are few.
    """
    ys = [0.1] * 100
    ys[40:60] = [2.0] * 20
    with pytest.raises(UnconvertibleSpectrum, match='which is not absorbance'):
        JcampCurveConverter(JcampBaseConverter(
            _synthetic(tmp_path, ys, yunits=yunits), {'transmittance': True}))


def test_a_single_units_record_is_read_for_the_declared_unit(tmp_path):
    """JCAMP 6 declares x, y and z in one `##UNITS=` record per block.

    Review caught this: the guard read `UNITS[1]`, copied from `__set_label`,
    where index 1 is the spectrum block of an NMR LINK file. Four fixtures
    (the MNOVA and MS v6 files) declare exactly one record and no `##YUNITS=`
    at all, so a hardcoded 1 found nothing and a file declaring transmittance
    only there was converted a second time. The target block's index is the
    right one, and for a single-block file that is 0.
    """
    xs = [400.0 + i for i in range(60)]
    ys = [95.0] * 60
    ys[20] = 2.0
    body = [
        '##TITLE=single units record\n', '##JCAMP-DX=6.00\n',
        '##DATA TYPE=INFRARED SPECTRUM\n', '##DATA CLASS=XYPOINTS\n',
        '##UNITS=1/CM, % TRANSMITTANCE, ARBITRARY\n',
        f'##FIRSTX={xs[0]}\n', f'##LASTX={xs[-1]}\n',
        f'##MINX={min(xs)}\n', f'##MAXX={max(xs)}\n',
        f'##MINY={min(ys)}\n', f'##MAXY={max(ys)}\n',
        f'##NPOINTS={len(xs)}\n', f'##FIRSTY={ys[0]}\n',
        '##XYPOINTS=(XY..XY)\n',
    ]
    body += [f'{x:.6f}, {y:.6f}\n' for x, y in zip(xs, ys, strict=True)]
    body.append('##END=\n')
    target = tmp_path / 'single_units.jdx'
    target.write_text(''.join(body))

    with pytest.raises(UnconvertibleSpectrum, match='already declares'):
        JcampCurveConverter(
            JcampBaseConverter(str(target), {'transmittance': True}))


def _single_units_record(tmp_path, yunits, units_y):
    """A one-block file declaring its y unit twice: ##YUNITS= and a JCAMP 6
    ##UNITS= triple, which overrides it."""
    ys = [0.1] * 100
    ys[40:60] = [2.0] * 20
    path = _synthetic(tmp_path, ys, yunits=yunits)
    body = open(path).read().replace(
        '##XYPOINTS=', f'##UNITS=1/CM, {units_y}, ARBITRARY UNITS\n##XYPOINTS=', 1)
    open(path, 'w').write(body)
    return path


def test_the_guard_and_the_label_read_the_same_record(tmp_path):
    """Review caught this: the guard read UNITS[target_idx] then UNITS[0],
    __set_label read UNITS[1]. In a one-record file the guard refused on the
    ##UNITS= transmittance while the composed label came from ##YUNITS=."""
    path = _single_units_record(tmp_path, 'ABSORBANCE', '% TRANSMITTANCE')
    label = JcampCurveConverter(JcampBaseConverter(path, None)).label
    assert 'TRANSMITTANCE' in label['y'].upper()
    with pytest.raises(UnconvertibleSpectrum, match='already declares'):
        JcampCurveConverter(
            JcampBaseConverter(path, {'transmittance': True}))


def test_the_units_record_overrides_yunits_for_both(tmp_path):
    """The other direction: ##UNITS= says absorbance, ##YUNITS= says %T.
    Both readers take the triple, so the label and the guard agree that this
    is absorbance and the conversion goes ahead."""
    path = _single_units_record(tmp_path, '% TRANSMITTANCE', 'ABSORBANCE')
    assert JcampCurveConverter(
        JcampBaseConverter(path, None)).label['y'] == 'ABSORBANCE'
    converted = JcampCurveConverter(
        JcampBaseConverter(path, {'transmittance': True}))
    assert converted.label['y'] == '% TRANSMITTANCE'


def test_the_shape_guard_still_catches_a_file_that_declares_nothing(tmp_path):
    """The heuristic remains, as a second line for files that declare a unit
    naming neither quantity. Transmittance-shaped: baseline near the maximum.
    """
    ys = [0.95] * 100
    ys[20] = 0.01
    with pytest.raises(UnconvertibleSpectrum, match='already appears'):
        JcampCurveConverter(JcampBaseConverter(
            _synthetic(tmp_path, ys, yunits='ARBITRARY'),
            {'transmittance': True}))


def test_transmittance_refuses_data_that_is_not_absorbance_scaled(tmp_path):
    """JPK-948 declares ABSORBANCE but carries detector counts of 13-6168.
    10**(-6168) underflows, so converting would return a flat line labelled
    TRANSMITTANCE -- worse than anything this change fixes."""
    with pytest.raises(UnconvertibleSpectrum, match='not absorbance'):
        _probe(ABSORBANCE_SHAPED, 'INFRARED SPECTRUM', tmp_path,
               yunits='ABSORBANCE',
               params={'transmittance': True, 'jcamp_idx': 0})


# - - - provenance - - -

def test_the_flags_are_emitted_only_when_asked_for(tmp_path):
    plain = CurveComposer(_absorbance_probe(tmp_path))
    assert '##$CSTRANSMITTANCE' not in ''.join(plain.meta)
    assert '##$CSINVERTY' not in ''.join(plain.meta)

    converted = CurveComposer(
        _absorbance_probe(tmp_path, params={'transmittance': True}))
    assert '##$CSTRANSMITTANCE=true' in ''.join(converted.meta)


@pytest.mark.parametrize('datatype', ['INFRARED SPECTRUM', 'UV/VIS SPECTRUM'])
def test_nothing_infers_from_the_data_shape(datatype, tmp_path):
    """The 0.5 heuristic must not come back as a decision.

    The probe's median (0.02) sits far below half its maximum (2.0), which
    is exactly what used to trigger `ys = max(ys) - ys`. Nothing is sent
    with it, so nothing may happen: the array arrives as written and no
    instruction is recorded. Asserted on behaviour rather than on the text
    of __read_ys, which an unrelated edit could quietly make vacuous.
    """
    converter = _absorbance_probe(tmp_path, datatype=datatype)
    assert float(np.max(converter.ys)) == pytest.approx(2.0)
    assert float(np.min(converter.ys)) == pytest.approx(0.02)
    assert converter.draw_y_inverted is False
    assert converter.converted_to_transmittance is False
    meta = ''.join(CurveComposer(converter).meta)
    assert '##$CSINVERTY' not in meta
    assert '##$CSTRANSMITTANCE' not in meta


# - - - at the endpoint, which is where it matters - - -

def _post(client, source, **form):
    import io
    with open(source, 'rb') as handle:
        data = dict(file=(io.BytesIO(handle.read()), source.split('/')[-1]), **form)
    return client.post('/zip_jcamp_n_img', content_type='multipart/form-data',
                       data=data)


def test_endpoint_without_flags_succeeds(client):
    assert _post(client, TRANSMITTANCE_SHAPED).status_code == 200


def test_endpoint_invert_succeeds(client):
    """Through the controller, because a converter-level test would pass
    while the controller still returned 500; that has happened twice here."""
    assert _post(client, TRANSMITTANCE_SHAPED, invert_y='true').status_code == 200


def test_endpoint_accepts_both_instructions_together(client):
    """`IR.dx` declares transmittance, so `transmittance` is still refused on
    that fact. The reason names the declared unit rather than a conflict
    between the two instructions, because there is no longer a conflict."""
    response = _post(client, TRANSMITTANCE_SHAPED,
                     transmittance='true', invert_y='true')
    assert response.status_code == 422
    assert 'already declares' in json.loads(response.data)['error']


@pytest.mark.parametrize('source, reason', [
    (TRANSMITTANCE_SHAPED, 'already declares'),
    (ABSORBANCE_SHAPED, 'not absorbance'),
])
def test_endpoint_refuses_an_impossible_conversion(client, source, reason):
    """422 with the reason, not a 500 and not a ruined spectrum.

    A converter-level test would pass while the controller still returned 500 --
    that has happened twice in this repo.
    """
    response = _post(client, source, transmittance='true')
    assert response.status_code == 422
    assert reason in response.get_json()['error']


# - - - the conversion must never emit non-finite values (#298 review) - - -

def _synthetic(tmp_path, ys, yunits='ABSORBANCE'):
    xs = [400.0 + i for i in range(len(ys))]
    body = [
        '##TITLE=synthetic\n', '##JCAMP-DX=5.00\n',
        '##DATA TYPE=INFRARED SPECTRUM\n', '##DATA CLASS=XYPOINTS\n',
        f'##FIRSTX={xs[0]}\n', f'##LASTX={xs[-1]}\n',
        f'##MINX={min(xs)}\n', f'##MAXX={max(xs)}\n',
        f'##MINY={min(ys)}\n', f'##MAXY={max(ys)}\n',
        f'##NPOINTS={len(xs)}\n', f'##FIRSTY={ys[0]}\n',
        '##XUNITS=1/CM\n', f'##YUNITS={yunits}\n',
        '##XYPOINTS=(XY..XY)\n',
    ]
    body += [f'{x:.6f}, {y:.6f}\n' for x, y in zip(xs, ys, strict=True)]
    body.append('##END=\n')
    target = tmp_path / 'synthetic.jdx'
    target.write_text(''.join(body))
    return str(target)


def test_large_negative_values_are_refused_not_turned_into_infinity(tmp_path):
    """`10**(400)` overflows to inf, and inf passed both original guards.

    A trace at -400 clears the median check (its median is not near its max)
    and the ceiling check (its max is negative), so the request used to
    succeed with non-finite data and bounds.
    """
    ys = [-400.0] * 100
    ys[:5] = [-1.0] * 5
    path = _synthetic(tmp_path, ys)
    with pytest.raises(UnconvertibleSpectrum, match='overflow'):
        JcampCurveConverter(
            JcampBaseConverter(path, {'transmittance': True}))


def test_slightly_negative_absorbance_still_converts(tmp_path):
    """Baseline drift below zero is normal and must not be refused."""
    ys = [-0.05] * 100
    ys[20] = 1.5
    converter = JcampCurveConverter(
        JcampBaseConverter(_synthetic(tmp_path, ys), {'transmittance': True}))
    assert converter.label['y'] == '% TRANSMITTANCE'
    assert all(abs(float(v)) < 1e6 for v in converter.ys)


# - - - the records have to survive a round trip - - -
#
# Every pass through this app recomposes, and a recompose carries no
# instructions, so a record written on one request was dropped on the next.
# That made both flags write-only: the editor, which reads them from the file,
# never saw one. Found by loading a composed file in the editor and watching
# the y-axis toggle stay off.

def _recompose(client, body):
    response = client.post(
        '/jcamp',
        data={'file': (io.BytesIO(body), 'p.jdx')},
        content_type='multipart/form-data',
    )
    assert response.status_code == 200
    return response.data


def _records(body, name):
    return re.findall((rf'^##\${name}=.*$').encode(), body, re.M)


def _recompose_with(client, body, **form):
    data = {'file': (io.BytesIO(body), 'p.jdx')}
    data.update(form)
    response = client.post('/jcamp', data=data,
                           content_type='multipart/form-data')
    assert response.status_code == 200
    return response.data


def test_the_inversion_record_survives_recomposition(client):
    with open(TRANSMITTANCE_SHAPED, 'rb') as handle:
        source = handle.read()
    once = _recompose_with(client, source, invert_y='true')
    assert _records(once, 'CSINVERTY'), 'the first pass must write it'
    twice = _recompose(client, once)
    assert _records(twice, 'CSINVERTY'), 'a recompose must keep it'
    assert _records(_recompose(client, twice), 'CSINVERTY')


def test_a_file_that_never_asked_does_not_gain_the_record(client):
    """The other half: reading the file must not invent a flag."""
    with open(TRANSMITTANCE_SHAPED, 'rb') as handle:
        plain = _recompose(client, handle.read())
    assert not _records(plain, 'CSINVERTY')


@pytest.mark.parametrize('record, form', [
    ('CSINVERTY', {'invert_y': 'true'}),
    ('CSTRANSMITTANCE', {'transmittance': 'true'}),
])
def test_the_records_are_not_echoed_into_the_metadata(
        client, tmp_path, record, form):
    """They are written as real records when they apply. Echoed as well,
    `###$CSINVERTY= true` survived the record being cleared, and the file's
    metadata contradicted itself."""
    _absorbance_probe(tmp_path)
    once = _recompose_with(
        client, (tmp_path / 'absorbance.jdx').read_bytes(), **form)
    twice = _recompose(client, once)
    assert _records(twice, record)
    assert ('###$' + record).encode() not in twice


def test_clearing_the_inversion_leaves_no_trace_of_it(client):
    with open(TRANSMITTANCE_SHAPED, 'rb') as handle:
        once = _recompose_with(client, handle.read(), invert_y='true')
    cleared = _recompose_with(client, _recompose(client, once),
                              invert_y='false')
    assert b'CSINVERTY' not in cleared


def test_an_old_echo_neither_sets_the_record_nor_survives(client):
    """`###$CSINVERTY= true` is metadata, not a record: nmrglue keys it as
    `#$CSINVERTY`. Files composed before the echo was suppressed carry it, so
    it must not set the flag, and is dropped on the next pass."""
    with open(TRANSMITTANCE_SHAPED, 'rb') as handle:
        source = handle.read()
    first, rest = source.split(b'\n', 1)
    legacy = first + b'\n###$CSINVERTY= true\n' + rest
    recomposed = _recompose(client, legacy)
    assert b'CSINVERTY' not in recomposed


def test_the_transmittance_record_survives_recomposition(client, tmp_path):
    """Through the endpoint, which is the path that actually recomposes.

    `_absorbance_probe` is called only to write the file; the conversion under
    test is the one the request asks for.
    """
    _absorbance_probe(tmp_path)
    source = (tmp_path / 'absorbance.jdx').read_bytes()
    once = _recompose_with(client, source, transmittance='true')
    assert _records(once, 'CSTRANSMITTANCE')
    assert b'##YUNITS=% TRANSMITTANCE' in once
    twice = _recompose(client, once)
    assert _records(twice, 'CSTRANSMITTANCE'), 'a recompose must keep it'
    assert b'##YUNITS=% TRANSMITTANCE' in twice


def test_an_explicit_false_clears_the_inversion_record(client):
    """The record is a preference the request may override in either
    direction. `invert_y` used to collapse "not sent" and "false" into one
    value, so once a file was inverted nothing could un-invert it."""
    with open(TRANSMITTANCE_SHAPED, 'rb') as handle:
        once = _recompose_with(client, handle.read(), invert_y='true')
    assert _records(once, 'CSINVERTY')
    cleared = _recompose_with(client, once, invert_y='false')
    assert not _records(cleared, 'CSINVERTY')
    assert not _records(_recompose(client, cleared), 'CSINVERTY')


@pytest.mark.parametrize('value', ['undefined', 'null', 'on'])
def test_an_unrecognised_value_keeps_the_inversion_record(client, value):
    """Only a recognised false clears it. `undefined` is what JS FormData
    makes of a missing value, and must not undo the user's choice."""
    with open(TRANSMITTANCE_SHAPED, 'rb') as handle:
        once = _recompose_with(client, handle.read(), invert_y='true')
    kept = _recompose_with(client, once, invert_y=value)
    assert _records(kept, 'CSINVERTY')


def _converted_once(client, tmp_path):
    _absorbance_probe(tmp_path)
    source = (tmp_path / 'absorbance.jdx').read_bytes()
    return _recompose_with(client, source, transmittance='true')


def _absorbance_units():
    return json.dumps({'axes': [{'xUnit': '', 'yUnit': 'ABSORBANCE'}]})


def test_a_recompose_cannot_relabel_converted_data(client, tmp_path):
    """The record outlives the request that converted, and so must the label:
    otherwise %T data goes out declared as absorbance while still carrying
    ##$CSTRANSMITTANCE=true."""
    once = _converted_once(client, tmp_path)
    twice = _recompose_with(client, once, axes_units=_absorbance_units())
    assert _records(twice, 'CSTRANSMITTANCE')
    assert b'##YUNITS=% TRANSMITTANCE' in twice
    assert b'##YUNITS=ABSORBANCE' not in twice


def test_converted_data_is_refused_a_second_conversion(client, tmp_path):
    """The record says the data is already transmittance, so that is the
    reason given -- not whatever the shape heuristic happens to conclude."""
    once = _converted_once(client, tmp_path)
    response = client.post(
        '/zip_jcamp_n_img', content_type='multipart/form-data',
        data={'file': (io.BytesIO(once), 'p.jdx'), 'transmittance': 'true'})
    assert response.status_code == 422
    assert 'already converted' in response.get_json()['error']


def test_a_relabelled_conversion_is_still_refused(client, tmp_path):
    """The record, not the unit text, is what proves the data is %T.

    A converted file whose y unit was later rewritten (here to `COUNTS`,
    which names no transmittance) slips past the declared-unit check. Without
    the record check a strongly absorbing trace would be converted a second
    time, and anything else refused with a misleading shape reason.
    """
    once = _converted_once(client, tmp_path)
    relabelled = re.sub(rb'^##YUNITS=.*$', b'##YUNITS=COUNTS', once,
                        flags=re.M)
    assert _records(relabelled, 'CSTRANSMITTANCE')
    # every declared y unit must be one the declared-unit check lets through
    declared = re.findall(rb'^##YUNITS=(.*)$', relabelled, re.M)
    assert declared
    assert not any(is_transmittance_unit(u.decode()) for u in declared)
    assert not re.search(rb'^##UNITS=', relabelled, re.M)
    response = client.post(
        '/zip_jcamp_n_img', content_type='multipart/form-data',
        data={'file': (io.BytesIO(relabelled), 'p.jdx'),
              'transmittance': 'true'})
    assert response.status_code == 422
    assert 'already converted' in response.get_json()['error']


# - - - the overlay image draws the same way up as the single one - - -
#
# Under #298 the mirrored data reached tf_combine by itself. Now inversion is
# a viewport flip, and the overlay has its own figure, so it has to apply the
# flip too -- otherwise an inverted file is drawn inverted alone and upright
# beside others.

def _with_inversion_record(source):
    first, rest = source.split(b'\n', 1)
    return first + b'\n##$CSINVERTY=true\n' + rest


def _overlay_ylim(bodies, saved_figures):
    """The combined image's y limits, read from the figure it was drawn on."""
    from werkzeug.datastructures import FileStorage
    from chem_spectra.controller.helper.file_container import FileContainer
    from chem_spectra.model.transformer import TransformerModel

    files = [
        FileContainer(FileStorage(io.BytesIO(body), filename=f's{idx}.dx'))
        for idx, body in enumerate(bodies)
    ]
    TransformerModel(None, params={'ext': 'dx'},
                     multiple_files=files).tf_combine().close()
    return saved_figures[-1].axes[0].get_ylim()


def test_the_overlay_flips_when_every_curve_is_inverted(saved_figures):
    with open(TRANSMITTANCE_SHAPED, 'rb') as handle:
        plain = handle.read()
    inverted = _with_inversion_record(plain)
    low, high = _overlay_ylim([plain, plain], saved_figures)
    assert low < high, 'the plain overlay should ascend'
    top, bottom = _overlay_ylim([inverted, inverted], saved_figures)
    assert (top, bottom) == pytest.approx((high, low)), (
        'only the direction should change, not the bounds')


def test_a_mixed_overlay_stays_upright(saved_figures):
    """One y axis per figure: flipping it would misdraw the upright curves."""
    with open(TRANSMITTANCE_SHAPED, 'rb') as handle:
        plain = handle.read()
    low, high = _overlay_ylim([plain, _with_inversion_record(plain)], saved_figures)
    assert low < high


def _bagit_overlay_ylim(tmp_path, invert, saved_figures):
    """`invert` names which of the archive's members carry the record.

    The archive's combined image is saved after every member's own, so it
    is the last figure saved."""
    import zipfile
    from chem_spectra.model.bagit import BagItModel

    with zipfile.ZipFile(
            './tests/fixtures/source/bagit/cv/File053_BagIt.zip') as archive:
        archive.extractall(tmp_path)
    for name in invert:
        member = tmp_path / 'data' / name
        member.write_bytes(_with_inversion_record(member.read_bytes()))

    BagItModel(str(tmp_path))
    return saved_figures[-1].axes[0].get_ylim()


BAGIT_MEMBERS = ('table_01.jdx', 'table_02.jdx', 'table_03.jdx')


def test_the_bagit_overlay_flips_when_every_member_is_inverted(
        tmp_path, saved_figures):
    """The archive overlay is a separate figure from tf_combine's."""
    low, high = _bagit_overlay_ylim(tmp_path / 'plain', (), saved_figures)
    assert low < high, 'the plain overlay should ascend'
    top, bottom = _bagit_overlay_ylim(tmp_path / 'inverted', BAGIT_MEMBERS, saved_figures)
    assert (top, bottom) == pytest.approx((high, low))


def test_a_mixed_bagit_overlay_stays_upright(tmp_path, saved_figures):
    low, high = _bagit_overlay_ylim(tmp_path, BAGIT_MEMBERS[:1], saved_figures)
    assert low < high


# - - - unit records belong to the block that declares them - - -
#
# nmrglue collects every block's records into one list per label, so an
# index into it is a block number only when every block declares the record.
# Here only the interferogram declares ##UNITS=, and its `CM, VOLTS, ...`
# landed at index 0 -- the spectrum's index -- relabelling the spectrum and
# hiding a %T y axis from the transmittance guard.

LINK_WITH_INTERFEROGRAM = './tests/fixtures/source/ir_link_interferogram.jdx'


def test_another_blocks_units_do_not_relabel_the_spectrum():
    converter = JcampCurveConverter(
        JcampBaseConverter(LINK_WITH_INTERFEROGRAM, None))
    assert converter.label == {'x': '1/CM', 'y': 'ABSORBANCE'}


def test_the_composed_file_keeps_the_spectrums_units():
    composed = ''.join(CurveComposer(JcampCurveConverter(
        JcampBaseConverter(LINK_WITH_INTERFEROGRAM, None))).meta)
    assert '##XUNITS=1/CM' in composed
    assert '##YUNITS=ABSORBANCE' in composed
    assert 'VOLTS' not in composed.split('$$ === CHEMSPECTRA SPECTRUM ORIG')[0]


def test_the_guard_reads_the_spectrums_own_unit(tmp_path):
    """The data is absorbance-shaped, so only the unit can stop this."""
    body = open(LINK_WITH_INTERFEROGRAM).read().replace(
        '##YUNITS=ABSORBANCE', '##YUNITS=%T', 1)
    target = tmp_path / 'link.jdx'
    target.write_text(body)
    with pytest.raises(UnconvertibleSpectrum, match='already declares'):
        JcampCurveConverter(
            JcampBaseConverter(str(target), {'transmittance': True}))


def test_a_trailing_comma_in_the_units_record_is_accepted(tmp_path):
    """Mnova writes `HZ, ARBITRARY UNITS, ARBITRARY UNITS,`. Rejected, the
    label was taken from the peak-table block's XUNITS/YUNITS instead."""
    converter = JcampCurveConverter(JcampBaseConverter(
        './tests/fixtures/source/mnova/STM212_H.jcamp', None))
    assert converter.label == {'x': 'PPM', 'y': 'ARBITRARY UNITS'}


# - - - peak tables are converted with the trace - - -
#
# The normal ELN flow saves a file once and asks for the conversion later, so
# the file already carries peak tables picked on the absorbance trace. Kept
# as read, PEAK TABLE AUTO stayed in absorbance (y = 0.02 against a 1-95 %T
# trace) and the preview drew its markers along the bottom.

def _composed_absorbance(client, tmp_path, **form):
    _absorbance_probe(tmp_path)
    return _recompose_with(
        client, (tmp_path / 'absorbance.jdx').read_bytes(), **form)


def _read_back(tmp_path, body):
    target = tmp_path / 'read_back.jdx'
    target.write_bytes(body)
    return JcampCurveConverter(JcampBaseConverter(str(target), None))


def test_auto_peaks_are_picked_again_on_the_converted_trace(client, tmp_path):
    saved = _composed_absorbance(client, tmp_path)
    converted = _read_back(
        tmp_path, _recompose_with(client, saved, transmittance='true'))
    low, high = float(min(converted.ys)), float(max(converted.ys))
    assert high > 90, 'the trace should be %T'
    # the absorbance bands at 420, 455 and 480 are the %T dips
    assert sorted(converted.auto_peaks['x']) == [420.0, 455.0, 480.0]
    assert all(low <= y <= high for y in converted.auto_peaks['y'])
    assert min(converted.auto_peaks['y']) == pytest.approx(1.0)


def test_edited_peaks_keep_their_position_and_change_units(client, tmp_path):
    saved = _composed_absorbance(client, tmp_path, peaks_str='420,2.0#455,1.2')
    converted = _read_back(
        tmp_path, _recompose_with(client, saved, transmittance='true'))
    assert converted.edit_peaks['x'] == [420.0, 455.0]
    assert converted.edit_peaks['y'] == pytest.approx(
        [100 * 10 ** -2.0, 100 * 10 ** -1.2])


def test_peaks_sent_with_the_conversion_are_converted_too(tmp_path):
    """The editor sending them was showing the absorbance trace."""
    converter = _absorbance_probe(
        tmp_path, params={'transmittance': True, 'peaks_str': '480,0.6'})
    assert converter.edit_peaks['x'] == [480.0]
    assert converter.edit_peaks['y'] == pytest.approx([100 * 10 ** -0.6])


def test_peaks_are_untouched_without_a_conversion(tmp_path):
    converter = _absorbance_probe(tmp_path, params={'peaks_str': '480,0.6'})
    assert converter.edit_peaks['y'] == [0.6]


def test_integrals_in_the_file_refuse_the_conversion(tmp_path):
    _absorbance_probe(tmp_path)
    source = tmp_path / 'absorbance.jdx'
    source.write_text(source.read_text().replace(
        '##XYPOINTS=',
        '##$OBSERVEDINTEGRALS= (X Y Z)\n(425.0, 415.0, 1.0)\n##XYPOINTS=', 1))
    with pytest.raises(UnconvertibleSpectrum, match='integrals'):
        JcampCurveConverter(
            JcampBaseConverter(str(source), {'transmittance': True}))


def test_integrals_in_the_request_refuse_the_conversion(tmp_path):
    stack = json.dumps({'stack': [{'xL': 415.0, 'xU': 425.0, 'area': 1.0}],
                        'refArea': 1, 'refFactor': 1, 'shift': 0})
    with pytest.raises(UnconvertibleSpectrum, match='integrals'):
        _absorbance_probe(
            tmp_path, params={'transmittance': True, 'integration': stack})


def test_an_empty_integral_table_does_not_refuse(tmp_path):
    """Only rows count: the record's first line is its `(X Y Z)` header."""
    _absorbance_probe(tmp_path)
    source = tmp_path / 'absorbance.jdx'
    source.write_text(source.read_text().replace(
        '##XYPOINTS=', '##$OBSERVEDINTEGRALS= (X Y Z)\n##XYPOINTS=', 1))
    converter = JcampCurveConverter(
        JcampBaseConverter(str(source), {'transmittance': True}))
    assert converter.converted_to_transmittance


MULTI_BLOCK = 'tests/fixtures/source/ir_link_interferogram.jdx'


def _composed_jcamp(response):
    """The .jdx out of the endpoint's zip."""
    import zipfile
    with zipfile.ZipFile(io.BytesIO(response.data)) as archive:
        name = next(n for n in archive.namelist() if n.endswith('.jdx'))
        return archive.read(name).decode('utf-8', errors='ignore')


def test_the_endpoint_labels_a_multi_block_file_from_its_own_block(client):
    """The unit records come from the block that holds the spectrum.

    At the endpoint the uploaded file is a NamedTemporaryFile that is closed,
    and so deleted, before the technique converter is built. A reader that
    re-opens the path by name therefore found nothing here and fell back to
    nmrglue's flattened lists, where the interferogram's `CM`/`VOLTS` sit
    beside the spectrum's own records. The same file was then labelled one way
    through a fixture path and another way through the endpoint.
    """
    response = _post(client, MULTI_BLOCK)
    assert response.status_code == 200
    composed = _composed_jcamp(response)
    assert '##XUNITS=1/CM' in composed
    assert '##YUNITS=ABSORBANCE' in composed


def test_a_byte_order_mark_does_not_shift_the_blocks(client, tmp_path):
    """`str.strip` keeps U+FEFF, so a BOM'd first line does not start with
    `##`. The outer `##TITLE=` was then missed, every block moved up one, and
    the spectrum was labelled from the interferogram that follows it."""
    source = tmp_path / 'bom.jdx'
    source.write_text(open(MULTI_BLOCK, encoding='utf-8').read(),
                      encoding='utf-8-sig')
    composed = _composed_jcamp(_post(client, str(source)))
    assert '##XUNITS=1/CM' in composed
    assert '##YUNITS=ABSORBANCE' in composed


def test_a_block_that_declares_no_datatype_does_not_shift_the_rest(client,
                                                                   tmp_path):
    """The outer block of a LINK file need not declare `##DATA TYPE=`.

    Counting every block, and subtracting the LINK blocks, assumed it did.
    With the outer `##DATA TYPE=LINK` line gone the spectrum sat one place
    later than the arithmetic expected, and was labelled from the
    interferogram that follows it.
    """
    source = tmp_path / 'no_outer_datatype.jdx'
    source.write_text('\n'.join(
        line for line in open(MULTI_BLOCK, encoding='utf-8').read().splitlines()
        if line.strip() != '##DATA TYPE=LINK'), encoding='utf-8')
    composed = _composed_jcamp(_post(client, str(source)))
    assert '##XUNITS=1/CM' in composed
    assert '##YUNITS=ABSORBANCE' in composed


# - - - what the guard refuses, and in which order - - -

def _with_record(tmp_path, record, rows):
    """A copy of the absorbance probe carrying one inline record.

    For `$OBSERVEDINTEGRALS` / `$OBSERVEDMULTIPLETS` only: those really are
    LDRs of the spectrum block, as `1H.edit.jdx` shows. A peak table is not
    -- it is its own block -- so it has its own helper below.
    """
    _absorbance_probe(tmp_path)
    source = tmp_path / 'absorbance.jdx'
    source.write_text(source.read_text().replace(
        '##XYPOINTS=', f'##{record}={rows}\n##XYPOINTS=', 1))
    return source


def _with_peak_table(tmp_path, rows):
    """A copy of the absorbance probe followed by a peak-table block.

    Written as a real file writes one: `##TITLE=` opens the block, and the
    table is its data. Injected into the spectrum block instead, it competes
    with `##XYPOINTS=` to *be* that block's data, and the trace read back is
    the peak table.
    """
    _absorbance_probe(tmp_path)
    source = tmp_path / 'absorbance.jdx'
    source.write_text(source.read_text().replace('##END=\n', '') + '\n'.join([
        '##TITLE=synthetic peak table',
        '##JCAMP-DX=5.00',
        '##DATA TYPE=INFRARED PEAK TABLE',
        '##DATA CLASS=PEAKTABLE',
        '##XUNITS=1/CM',
        '##YUNITS=ABSORBANCE',
        '##PEAK TABLE=(XY..XY)',
        rows,
        '##END=',
        '##END=',
        '']))
    return source


def test_a_transmittance_file_is_refused_on_its_unit_not_its_integrals(
        tmp_path):
    """Telling someone to remove integrals from a file that will be refused
    as already transmittance whatever they do is not a reason, it is a
    detour."""
    source = _with_record(tmp_path, '$OBSERVEDINTEGRALS',
                          ' (X Y Z)\n(425.0, 415.0, 1.0)')
    source.write_text(
        source.read_text().replace('##YUNITS=ABSORBANCE',
                                   '##YUNITS=TRANSMITTANCE'))
    with pytest.raises(UnconvertibleSpectrum, match='already declares'):
        JcampCurveConverter(
            JcampBaseConverter(str(source), {'transmittance': True}))


def test_a_request_that_clears_the_integrals_may_convert(tmp_path):
    """The composer writes nothing for an edited, empty table, so the file's
    stale record is not something the output will carry."""
    source = _with_record(tmp_path, '$OBSERVEDINTEGRALS',
                          ' (X Y Z)\n(425.0, 415.0, 1.0)')
    cleared = json.dumps({'edited': True, 'stack': [],
                          'refArea': 1, 'refFactor': 1, 'shift': 0})
    converter = JcampCurveConverter(JcampBaseConverter(
        str(source), {'transmittance': True, 'integration': cleared}))
    assert converter.converted_to_transmittance


def test_a_header_less_single_row_is_seen(tmp_path):
    """`$OBSERVEDMULTIPLETS` has no column header, so its only row is the
    record's whole value and skipping the first line read it as empty.

    Asserted on the row check itself. The guard that used to carry this can
    no longer reach it: multiplets are written by NMR alone, and a
    transmittance conversion is not meaningful for NMR, so the two
    conditions cannot both hold.
    """
    source = _with_record(
        tmp_path, '$OBSERVEDMULTIPLETS',
        '\n(1, 6.31, 8.13, 7.11, 1.08, 1, m, A)')
    converter = JcampCurveConverter(JcampBaseConverter(str(source), {}))
    has_rows = converter._record_has_rows
    assert has_rows('$OBSERVEDMULTIPLETS') is True
    assert has_rows('$OBSERVEDINTEGRALS') is False


def test_multiplets_do_not_block_a_technique_that_never_writes_them(tmp_path):
    """The guard asks what the output would carry. `technique.multiplicity`
    is False for infrared, so its composer writes no multiplet table however
    many rows the uploaded file carries."""
    source = _with_record(
        tmp_path, '$OBSERVEDMULTIPLETS',
        '\n(1, 6.31, 8.13, 7.11, 1.08, 1, m, A)')
    converter = JcampCurveConverter(
        JcampBaseConverter(str(source), {'transmittance': True}))
    assert converter.converted_to_transmittance


# - - - the stored peak table gets the trace's guards - - -

def test_a_stored_peak_table_that_is_not_absorbance_is_refused(tmp_path):
    """100 * 10**-75 is 1e-73 and 100 * 10**400 is inf. Either was written
    into ##PEAKTABLE as a coordinate."""
    source = _with_peak_table(tmp_path, '420.0, 75.0')
    with pytest.raises(UnconvertibleSpectrum, match='stored peak table'):
        JcampCurveConverter(
            JcampBaseConverter(str(source), {'transmittance': True}))


def test_the_endpoint_refuses_it_with_422_not_500(client, tmp_path):
    source = _with_peak_table(tmp_path, '420.0, 75.0')
    response = _post(client, str(source), transmittance='true')
    assert response.status_code == 422
    assert 'stored peak table' in json.loads(response.data)['error']


def test_peaks_str_replaces_the_stored_table_before_it_is_converted(tmp_path):
    """The stored table is discarded by this request, so refusing the
    conversion because of it would refuse over numbers on their way out."""
    source = _with_peak_table(tmp_path, '420.0, 75.0')
    converter = JcampCurveConverter(JcampBaseConverter(
        str(source), {'transmittance': True, 'peaks_str': '480,0.6'}))
    assert converter.edit_peaks['x'] == [480.0]
    assert converter.edit_peaks['y'] == pytest.approx([100 * 10 ** -0.6])


# - - - which way the bands point is a property of the quantity - - -

def _auto_peak_xs(converter):
    return sorted(round(x, 0) for x in (converter.auto_peaks or {}).get('x', []))


def test_a_converted_uvvis_spectrum_keeps_its_bands(tmp_path):
    """An absorbance band is a maximum; the same band in %T is a dip.

    Reading `technique.peaks_inverted` alone, the picker went on looking for
    maxima after the conversion and returned the %T baseline *between* the
    bands instead of the bands.
    """
    converter = _absorbance_probe(
        tmp_path, datatype='UV/VIS SPECTRUM', params={'transmittance': True})
    assert _auto_peak_xs(converter) == [420.0, 455.0, 480.0]


def test_an_infrared_spectrum_in_absorbance_keeps_its_bands(tmp_path):
    """Infrared is nearly always %T, which is why the flag was set per
    technique -- but that is a habit of the format, not a property of
    infrared. An IR file declaring ABSORBANCE had no request that found its
    bands: the picker looked for dips and returned nothing."""
    converter = _absorbance_probe(tmp_path, datatype='INFRARED SPECTRUM')
    assert _auto_peak_xs(converter) == [420.0, 455.0, 480.0]


def test_a_transmittance_file_still_dips(tmp_path):
    """The unaffected case, pinned: IR in %T is what peaks_inverted was
    written for, and it must not move."""
    converter = _probe(TRANSMITTANCE_SHAPED, 'INFRARED SPECTRUM', tmp_path)
    assert converter.peaks_point_down is True


def test_nmr_follows_the_technique(tmp_path):
    """ARBITRARY says nothing about direction, so the descriptor decides."""
    converter = _probe(ABSORBANCE_SHAPED, 'NMR', tmp_path, yunits='ARBITRARY')
    assert converter.peaks_point_down is False


def test_the_marker_points_the_way_the_picker_looked(tmp_path):
    """A marker on the opposite side of the trace from its own peak."""
    composer = CurveComposer(
        _absorbance_probe(tmp_path, datatype='INFRARED SPECTRUM'))
    assert composer._fakto() == 1


# - - - an inverted viewport moves the screen-space offsets with it - - -

def _ir_composer(tmp_path, **params):
    return CurveComposer(_probe(TRANSMITTANCE_SHAPED, 'INFRARED SPECTRUM',
                                    tmp_path, params=params))


def test_the_marker_turns_with_the_viewport(tmp_path):
    """The marker is a Path in points, which flipping the y limits does not touch. Left
    alone it pointed into the body of the peak it marks."""
    upright = _ir_composer(tmp_path)
    flipped = _ir_composer(tmp_path, invert_y=True)
    assert upright._fakto() == -1
    assert flipped._fakto() == 1


def test_the_label_nudge_turns_with_the_viewport(tmp_path):
    """The annotation sits beyond the peak in data space, which the flipped
    ylim carries along, then is nudged outwards in screen space, which it
    does not. Unflipped, the nudge pulled the label back over the peak."""
    upright = _ir_composer(tmp_path)
    flipped = _ir_composer(tmp_path, invert_y=True)
    assert upright._label_offset(12) == (0, 12)
    assert flipped._label_offset(12) == (0, -12)


def test_the_units_triple_keeps_the_spaces_inside_its_fields(tmp_path):
    """Only the space around the separators is noise. Stripping all of it
    wrote `%TRANSMITTANCE` into ##YUNITS."""
    _absorbance_probe(tmp_path)
    source = tmp_path / 'absorbance.jdx'
    source.write_text(source.read_text().replace(
        '##YUNITS=ABSORBANCE',
        '##UNITS= 1/CM, % TRANSMITTANCE, ARBITRARY', 1))
    converter = JcampCurveConverter(JcampBaseConverter(str(source), {}))
    assert converter.label['y'] == '% TRANSMITTANCE'


# - - - the y unit is the one the file declares - - -
#
# Every spelling of `ARBITRARY UNITS` used to be relabelled `ARBITRARY`,
# which is not a unit JCAMP-DX defines, so every Bruker LINK export came
# back carrying a unit it never declared. The rule is the one the rest of
# this module follows: return what we receive.

ARBITRARY_SPELLINGS = [
    'ARBITRARY UNITS', 'ARBITRARYUNITS', 'Arbitrary Units', 'ARBITRARY',
    'a.u.',
]


@pytest.mark.parametrize('spelling', ARBITRARY_SPELLINGS)
def test_a_declared_y_unit_keeps_its_own_spelling(tmp_path, spelling):
    converter = JcampCurveConverter(JcampBaseConverter(
        _synthetic(tmp_path, [0.1] * 20, yunits=spelling), {}))
    assert converter.label['y'] == spelling


@pytest.mark.parametrize('spelling', ARBITRARY_SPELLINGS)
def test_the_units_triple_keeps_its_own_spelling_too(tmp_path, spelling):
    """Bruker writes the triple, and Mnova writes it with a trailing comma.
    Only the space around the separators is dropped."""
    source = tmp_path / 'absorbance.jdx'
    _absorbance_probe(tmp_path)
    source.write_text(source.read_text().replace(
        '##YUNITS=ABSORBANCE',
        f'##UNITS= HZ, {spelling}, {spelling},', 1))
    converter = JcampCurveConverter(JcampBaseConverter(str(source), {}))
    assert converter.label['y'] == spelling


@pytest.mark.parametrize('spelling', ARBITRARY_SPELLINGS)
def test_the_composed_file_declares_the_unit_it_was_given(client, tmp_path,
                                                          spelling):
    """Through the endpoint, and composed twice: every output this app
    writes is read back by it on the next save."""
    source = _synthetic(tmp_path, [0.1] * 20, yunits=spelling)
    first = _composed_jcamp(_post(client, source))
    assert f'##YUNITS={spelling}\n' in first

    again = tmp_path / 'recomposed.jdx'
    again.write_text(first)
    second = _composed_jcamp(_post(client, str(again)))
    assert f'##YUNITS={spelling}\n' in second


def test_a_file_declaring_no_y_unit_is_written_in_arbitrary_units(tmp_path):
    """The one place the app names the unit itself, so it uses the
    standard's spelling rather than `ARBITRARY`."""
    source = Path(_synthetic(tmp_path, [0.1] * 20))
    source.write_text(source.read_text().replace('##YUNITS=ABSORBANCE\n', ''))
    converter = JcampCurveConverter(JcampBaseConverter(str(source), {}))
    assert converter.label['y'] == 'ARBITRARY UNITS'


# - - - a datatype nobody mapped keeps its own units - - -

def test_an_unmapped_datatype_keeps_its_units_through_two_composes(client,
                                                                   tmp_path):
    """`target_idx = 0` means the first *data* block, so the record lookup
    has to name the same one.

    Taking position 0 of the declaring blocks named the outer LINK wrapper
    instead, which declares no units, and the file came back `PPM`/
    `ARBITRARY`. Composed twice because every output this app writes is
    LINK-wrapped: a single-block upload survived the first pass and lost its
    units on the second, which is the one the ELN performs on every save.
    """
    source = tmp_path / 'unmapped.jdx'
    xs = [300.0 + i * 10 for i in range(11)]
    ys = [0.1] * 11
    ys[5] = 0.6
    source.write_text('\n'.join(
        ['##TITLE=unmapped', '##JCAMP-DX=5.00', '##DATA TYPE=FOO SPECTRUM',
         '##DATA CLASS=XYPOINTS', '##XUNITS=NANOMETERS',
         '##YUNITS=ABSORBANCE', f'##FIRSTX={xs[0]}',
         f'##LASTX={xs[-1]}', '##NPOINTS=11',
         f'##FIRSTY={ys[0]}', '##XYPOINTS=(XY..XY)']
        + [f'{x:.1f}, {y:.3f}' for x, y in zip(xs, ys, strict=True)]
        + ['##END=', '']))

    first = _composed_jcamp(_post(client, str(source)))
    assert '##XUNITS=NANOMETERS' in first
    assert '##YUNITS=ABSORBANCE' in first

    again = tmp_path / 'unmapped_recomposed.jdx'
    again.write_text(first)
    second = _composed_jcamp(_post(client, str(again)))
    assert '##XUNITS=NANOMETERS' in second
    assert '##YUNITS=ABSORBANCE' in second


# - - - a conversion the request already prepared for - - -

def test_the_editors_way_of_removing_integrals_does_not_block(tmp_path):
    """`rmFromStack` sends an empty `stack` beside an `originStack` and never
    sets `edited`. The composer writes nothing for that shape, so refusing on
    the file's stale record refused a conversion the user had prepared."""
    source = _with_record(tmp_path, '$OBSERVEDINTEGRALS',
                          ' (X Y Z)\n(425.0, 415.0, 1.0)')
    removed = json.dumps({'stack': [], 'originStack': [
        {'xL': 415.0, 'xU': 425.0, 'area': 1.0}]})
    converter = JcampCurveConverter(JcampBaseConverter(
        str(source), {'transmittance': True, 'integration': removed}))
    assert converter.converted_to_transmittance


def test_integrals_still_sent_still_refuse(tmp_path):
    """The other half of the same rule, so the fix cannot be read as
    'integrals never block'."""
    source = _with_record(tmp_path, '$OBSERVEDINTEGRALS', ' (X Y Z)')
    kept = json.dumps({'stack': [{'xL': 415.0, 'xU': 425.0, 'area': 1.0}],
                       'originStack': []})
    with pytest.raises(UnconvertibleSpectrum, match='integrals or multiplets'):
        JcampCurveConverter(JcampBaseConverter(
            str(source), {'transmittance': True, 'integration': kept}))


# - - - a conversion only where it means something - - -

@pytest.mark.parametrize('key, convertible', [
    ('INFRARED', True), ('UVVIS', True), ('HPLC UVVIS', True),
    ('RAMAN', False), ('NMR', False), ('CYCLIC VOLTAMMETRY', False),
    ('X-RAY DIFFRACTION', False),
])
def test_only_absorption_techniques_may_be_converted(key, convertible):
    """Scattering, diffraction and voltammetry have no transmittance. Before
    this, a voltammogram accepted `transmittance=true`, came back a flat
    99.99-100.00 trace labelled `% TRANSMITTANCE`, and carried
    `##$CSTRANSMITTANCE=true` for good: every later recompose refused a second
    conversion and forced the label, so the file could not be recovered."""
    assert SPECTRUM_TECHNIQUES[key].beer_lambert is convertible


def test_a_voltammogram_is_refused(client):
    response = _post(client, './tests/fixtures/source/cyclicvoltammetry/'
                             'RCV_LSH-R444_full+Fc.jdx', transmittance='true')
    assert response.status_code == 422
    assert 'not meaningful' in json.loads(response.data)['error']


# - - - what the threshold record says is what the picker used - - -

def test_the_threshold_record_keeps_the_techniques_own_value(tmp_path):
    """`peak_threshold` is the fraction the picker used; `##$CSTHRESHOLD` is
    not it.

    The record would otherwise mean two different things depending on a
    polarity the file does not carry: 0.07 would be "maxima above 7%" for one
    infrared file and "dips below 93%" for another, with nothing to tell them
    apart. react-spectra-editor reads the record only in `extrFeaturesMs`,
    for the MS and LC/MS layouts; every other layout computes its own
    `thresRef` from the peak table, so nothing downstream wanted the flipped
    value either.
    """
    ir_pct = _probe(TRANSMITTANCE_SHAPED, 'INFRARED SPECTRUM', tmp_path)
    assert ir_pct.peaks_point_down is True
    assert ir_pct.peak_threshold == pytest.approx(ir_pct.technique.threshold)

    ir_abs = _absorbance_probe(tmp_path, datatype='INFRARED SPECTRUM')
    assert ir_abs.peaks_point_down is False
    # the %T fraction carried through Beer-Lambert: A >= A_min - log10(0.93)
    a_min, a_max = float(np.min(ir_abs.ys)), float(np.max(ir_abs.ys))
    assert ir_abs.peak_threshold == pytest.approx(
        (a_min - np.log10(ir_abs.technique.threshold)) / a_max, abs=1e-6)

    meta = ''.join(CurveComposer(ir_abs).meta)
    assert f'##$CSTHRESHOLD={ir_abs.technique.threshold}' in meta
    assert f'##$CSTHRESHOLD={ir_abs.peak_threshold}' not in meta


def _no_datatype_file(tmp_path, name, wrapped):
    xs = [300.0 + i * 10 for i in range(11)]
    ys = [0.1] * 11
    ys[5] = 0.6
    block = (['##TITLE=inner', '##JCAMP-DX=5.00', '##DATA CLASS=XYPOINTS',
              '##XUNITS=NANOMETERS', '##YUNITS=ABSORBANCE',
              f'##FIRSTX={xs[0]}', f'##LASTX={xs[-1]}',
              '##NPOINTS=11', f'##FIRSTY={ys[0]}',
              '##XYPOINTS=(XY..XY)']
             + [f'{x:.1f}, {y:.3f}' for x, y in zip(xs, ys, strict=True)]
             + ['##END='])
    if wrapped:
        block = (['##TITLE=outer', '##JCAMP-DX=5.00', '##DATA TYPE=LINK',
                  '##BLOCKS=1', ''] + block + ['##END='])
    target = tmp_path / name
    target.write_text('\n'.join(block) + '\n')
    return target


@pytest.mark.parametrize('wrapped', [False, True])
def test_a_file_with_no_datatype_keeps_its_units(client, tmp_path, wrapped,
                                                 caplog):
    """`base.py` supports a file with no `##DATA TYPE=` on purpose -- "an
    absent header is no more exceptional than an unrecognised one".

    Nothing then declares a datatype, so the list of declaring blocks is
    empty or holds only the LINK wrapper, and there is no position to index.
    Taking position 0 regardless returned the wrapper, which carries no
    units, and the file came back `PPM` / `ARBITRARY`. Composed twice, since
    everything this app writes is LINK-wrapped.
    """
    source = _no_datatype_file(tmp_path, 'nodt.jdx', wrapped)
    first = _composed_jcamp(_post(client, str(source)))
    assert '##XUNITS=NANOMETERS' in first
    assert '##YUNITS=ABSORBANCE' in first

    again = tmp_path / 'nodt_again.jdx'
    again.write_text(first)
    second = _composed_jcamp(_post(client, str(again)))
    assert '##XUNITS=NANOMETERS' in second
    assert '##YUNITS=ABSORBANCE' in second
    # and for the right reason: the block the units were read from is the one
    # holding the spectrum, not whichever block happened to come first in a
    # merged list.
    target = JcampBaseConverter(str(again), None).target
    assert target.ldr('XUNITS') == 'NANOMETERS'
    assert target.data is not None


def _spectrum_without_datatype_beside_a_peak_table(tmp_path):
    """A LINK file whose spectrum declares no `##DATA TYPE=` while a side
    table does. Both are legal, and only one of them describes the curve.
    """
    xs = [300.0 + i * 10 for i in range(11)]
    ys = [0.1] * 11
    ys[5] = 0.6
    lines = (['##TITLE=outer', '##JCAMP-DX=5.00', '##DATA TYPE=LINK',
              '##BLOCKS=2', '',
              '##TITLE=spectrum', '##JCAMP-DX=5.00', '##DATA CLASS=XYPOINTS',
              '##XUNITS=NANOMETERS', '##YUNITS=ABSORBANCE',
              f'##FIRSTX={xs[0]}', f'##LASTX={xs[-1]}',
              '##NPOINTS=11', f'##FIRSTY={ys[0]}',
              '##XYPOINTS=(XY..XY)']
             + [f'{x:.1f}, {y:.3f}' for x, y in zip(xs, ys, strict=True)]
             + ['##END=',
                '##TITLE=peaks', '##JCAMP-DX=5.00',
                '##DATA TYPE=UV/VIS PEAK TABLE',
                '##XUNITS=PPM', '##YUNITS=ARBITRARY', '##NPOINTS=1',
                '##PEAK TABLE=(XY..XY)', '350.0, 0.6', '##END=',
                '##END='])
    target = tmp_path / 'side_table.jdx'
    target.write_text('\n'.join(lines) + '\n')
    return target


def test_the_units_come_from_the_block_holding_the_spectrum(client, tmp_path):
    """Not from whichever block happens to declare a datatype first.

    When no declared datatype is one this app knows, there is no position to
    index, and the first non-wrapper *declaring* block was taken instead.
    Here that is the peak table, so a UV/VIS absorbance spectrum came back
    labelled `PPM` / `ARBITRARY` -- the peak table's own units, describing
    nothing in the curve. The block that opens the data table is the one the
    units belong to.
    """
    source = _spectrum_without_datatype_beside_a_peak_table(tmp_path)
    composed = _composed_jcamp(_post(client, str(source)))
    assert '##XUNITS=NANOMETERS' in composed
    assert '##YUNITS=ABSORBANCE' in composed


def test_an_indented_block_is_a_block(tmp_path):
    """A child block may be indented, and it is still a block.

    JCAMP-DX does not reserve column 1, and vendors do indent nested blocks.
    Carried over from the second reader this file used to have, where an
    indented `##TITLE=` opened no block and the two readings of one file then
    disagreed about how many blocks it holds. There is one reader now, so the
    claim is simply that the block and its records are seen.
    """
    source = tmp_path / 'indented.jdx'
    source.write_text(
        '##TITLE=outer\n##JCAMP-DX=5.00\n##DATA TYPE=LINK\n##BLOCKS=1\n'
        '  ##TITLE=inner\n  ##JCAMP-DX=5.00\n'
        '  ##DATA TYPE=UV/VIS SPECTRUM\n'
        '  ##XUNITS=NANOMETERS\n  ##YUNITS=ABSORBANCE\n'
        '  ##END=\n##END=\n')
    blocks = read_jcamp(str(source))
    assert [b.datatype for b in blocks] == ['LINK', 'UV/VIS SPECTRUM']
    assert blocks[1].ldr('XUNITS') == 'NANOMETERS'


def test_the_integral_label_keeps_its_upright_anchor(tmp_path):
    """The integral value label carried no `va` at all, so matplotlib's
    `baseline` applied. Handing it the multiplet label's anchor pair gave it
    `va='top'`, which with `rotation=90` and `rotation_mode='anchor'` moved
    every integral label across its centre line on every *upright* preview --
    the common case, and nothing to do with inversion.
    """
    upright = _ir_composer(tmp_path)
    flipped = _ir_composer(tmp_path, invert_y=True)
    assert upright._integral_anchor() == {'ha': 'right'}
    assert flipped._integral_anchor() == {'ha': 'left'}
    # the multiplet label does carry a va, and keeps it
    assert upright._rotated_anchor() == {
        'ha': 'right', 'va': 'top'}


# - - - the quantity decides; the technique is only the fallback - - -

def _relabelled(tmp_path, datatype, yunits):
    _absorbance_probe(tmp_path)
    source = tmp_path / 'absorbance.jdx'
    source.write_text(source.read_text()
                      .replace('##YUNITS=ABSORBANCE', '##YUNITS=' + yunits, 1)
                      .replace('##DATA TYPE=INFRARED SPECTRUM',
                               '##DATA TYPE=' + datatype, 1))
    return source


@pytest.mark.parametrize('datatype', [
    'FTIR SPECTRUM', 'NEAR INFRARED SPECTRUM', 'FOO SPECTRUM'])
def test_a_declared_absorbance_converts_whatever_the_datatype(datatype,
                                                              tmp_path):
    """An unmapped datatype has no descriptor, so gating on the technique
    alone refused a file that plainly declares what it measures. The rule
    this PR applies to peak polarity applies here too: the quantity decides,
    and the technique is the fallback for files whose unit says nothing."""
    source = _relabelled(tmp_path, datatype, 'ABSORBANCE')
    converter = JcampCurveConverter(
        JcampBaseConverter(str(source), {'transmittance': True}))
    assert converter.converted_to_transmittance


@pytest.mark.parametrize('yunits', ['REFLECTANCE', 'KUBELKA-MUNK',
                                    '% REFLECTANCE'])
def test_neither_absorbance_nor_transmittance_is_refused(yunits, tmp_path):
    """JCAMP-DX 4.24 lists both beside ABSORBANCE. `10**(-y)` means nothing
    for either: reflectance is already a ratio, Kubelka-Munk is
    (1-R)^2 / 2R. They used to convert, because the gate only knew the
    technique and infrared passes it."""
    source = _relabelled(tmp_path, 'INFRARED SPECTRUM', yunits)
    with pytest.raises(UnconvertibleSpectrum, match='neither absorbance'):
        JcampCurveConverter(
            JcampBaseConverter(str(source), {'transmittance': True}))


def test_milliabsorbance_is_absorbance_at_a_declared_scale(tmp_path):
    """Chromatograms are recorded in mAU. Converting 5 mAU as though it were
    5 AU gives 0.001 %T, and the record left behind refuses any undo.

    The unit states the factor, so applying it reads the declaration rather
    than inferring from the data -- the distinction this module is built on.
    """
    import numpy as np
    source = _relabelled(tmp_path, 'HPLC UV/VIS SPECTRUM', 'mAU')
    scaled = []
    for line in source.read_text().splitlines():
        if ',' in line and not line.startswith('##'):
            x, y = line.split(',')
            line = f'{x}, {float(y) * 1000.0:.6f}'
        scaled.append(line)
    source.write_text('\n'.join(scaled) + '\n')

    in_mau = JcampCurveConverter(
        JcampBaseConverter(str(source), {'transmittance': True}))
    in_au = _absorbance_probe(tmp_path, datatype='HPLC UV/VIS SPECTRUM',
                              params={'transmittance': True})
    assert np.allclose(in_mau.ys, in_au.ys)


def test_the_real_chromatogram_converts(client):
    """`hplc/chromatogram.jdx` declares mAU and peaks at 100. Judged as AU it
    was refused with "y values up to 100 are not absorbance", which named the
    wrong problem -- 100 mAU is 0.1 absorbance."""
    response = _post(client, './tests/fixtures/source/hplc/chromatogram.jdx',
                     transmittance='true')
    assert response.status_code == 200


# - - - a record this app wrote is read from the block it wrote it into - - -

def test_a_managed_flag_on_another_block_does_not_govern_the_spectrum(
        tmp_path):
    """`$CSINVERTY` and `$CSTRANSMITTANCE` are written by this app, into the
    block it composes. Read from nmrglue's merged dict, a copy on a
    peak-table block flipped the spectrum's viewport and relabelled untouched
    absorbance as `% TRANSMITTANCE`."""
    _absorbance_probe(tmp_path)
    source = tmp_path / 'absorbance.jdx'
    spectrum = source.read_text().replace('##END=\n', '')
    source.write_text('\n'.join(
        ['##TITLE=outer', '##JCAMP-DX=5.00', '##DATA TYPE=LINK',
         '##BLOCKS=2', '']) + '\n' + spectrum + '\n'.join([
            '##TITLE=side table', '##JCAMP-DX=5.00',
            '##DATA TYPE=INFRARED PEAK TABLE', '##DATA CLASS=PEAKTABLE',
            '##$CSINVERTY=true', '##$CSTRANSMITTANCE=true',
            '##PEAK TABLE=(XY..XY)', '420.0, 0.5', '##END=', '##END=', '']))
    converter = JcampCurveConverter(JcampBaseConverter(str(source), {}))
    assert converter.draw_y_inverted is False
    assert converter.transmittance_recorded is False
    assert converter.label['y'] == 'ABSORBANCE'


def test_a_scaled_absorbance_unit_is_absorbance_for_polarity_too(tmp_path):
    """`mAU` was recognised for the conversion but not for the band
    direction, so an infrared trace in mAU was searched for dips."""
    source = _relabelled(tmp_path, 'INFRARED SPECTRUM', 'mAU')
    converter = JcampCurveConverter(JcampBaseConverter(str(source), {}))
    assert converter.peaks_point_down is False


def test_a_declared_absorbance_outranks_the_shape_heuristic(tmp_path):
    """The median test is the last guard for a file that declares nothing.
    A strongly absorbing sample sits high and still is absorbance; an
    inference must not overrule a declaration."""
    source = tmp_path / 'high.jdx'
    xs = [400.0 + i for i in range(101)]
    ys = [1.8] * 101
    ys[50] = 2.0
    body = ['##TITLE=t\n', '##JCAMP-DX=5.00\n',
            '##DATA TYPE=INFRARED SPECTRUM\n', '##DATA CLASS=XYPOINTS\n',
            '##FIRSTX=400.0\n', '##LASTX=500.0\n', '##MINX=400.0\n',
            '##MAXX=500.0\n', '##MINY=1.8\n', '##MAXY=2.0\n',
            '##NPOINTS=101\n', '##FIRSTY=1.8\n', '##XUNITS=1/CM\n',
            '##YUNITS=ABSORBANCE\n', '##XYPOINTS=(XY..XY)\n']
    body += [f'{x:.6f}, {y:.6f}\n' for x, y in zip(xs, ys, strict=True)]
    body.append('##END=\n')
    source.write_text(''.join(body))
    converter = JcampCurveConverter(
        JcampBaseConverter(str(source), {'transmittance': True}))
    assert converter.converted_to_transmittance


def test_edited_peaks_carry_the_same_scale_as_the_trace(tmp_path):
    """A 100 mAU peak is 0.1 absorbance, so ~79.4 %T. Unscaled it computed
    `100 * 10**-100` and was refused, so a converted chromatogram's peak
    table no longer matched its own trace."""
    source = _relabelled(tmp_path, 'HPLC UV/VIS SPECTRUM', 'mAU')
    converter = JcampCurveConverter(JcampBaseConverter(
        str(source), {'transmittance': True, 'peaks_str': '480,100'}))
    assert converter.edit_peaks['y'] == pytest.approx([79.433], abs=0.01)


def test_multiplets_block_a_conversion_a_declared_unit_would_allow(tmp_path):
    """An NMR file declaring `##YUNITS=ABSORBANCE` reaches the guard now that
    a declared unit outranks the technique. Its multiplet table would have
    survived the conversion, which the refusal promises to prevent."""
    _absorbance_probe(tmp_path)
    source = tmp_path / 'absorbance.jdx'
    source.write_text(source.read_text()
                      .replace('##DATA TYPE=INFRARED SPECTRUM',
                               '##DATA TYPE=NMR SPECTRUM', 1)
                      .replace('##XYPOINTS=',
                               '##$OBSERVEDMULTIPLETS=\n'
                               '(1, 6.31, 8.13, 7.11, 1.08, 1, m, A)\n'
                               '##XYPOINTS=', 1))
    with pytest.raises(UnconvertibleSpectrum, match='integrals or multiplets'):
        JcampCurveConverter(
            JcampBaseConverter(str(source), {'transmittance': True}))


# - - - the declared unit, spelled the way instruments spell it - - -

def _curve(tmp_path, datatype, yunits, ys, name='curve.jdx'):
    """A minimal valid spectrum with the units and values asked for."""
    xs = [400.0 + i for i in range(len(ys))]
    head = ['##TITLE=probe', '##JCAMP-DX=5.00', '##DATA TYPE=' + datatype,
            '##DATA CLASS=XYPOINTS', '##XUNITS=1/CM', '##YUNITS=' + yunits,
            f'##FIRSTX={xs[0]}', f'##LASTX={xs[-1]}',
            f'##MINX={min(xs)}', f'##MAXX={max(xs)}',
            f'##MINY={min(ys)}', f'##MAXY={max(ys)}',
            f'##NPOINTS={len(xs)}', f'##FIRSTY={ys[0]}',
            '##XFACTOR=1', '##YFACTOR=1', '##XYPOINTS=(XY..XY)']
    rows = [f'{x:.1f}, {y:.6f}' for x, y in zip(xs, ys, strict=True)]
    target = tmp_path / name
    target.write_text('\n'.join(head + rows + ['##END=']) + '\n')
    return target


def _weak_chromatogram():
    """Milli-absorbance values small enough that nothing in the range checks
    objects to reading them as AU. That is what makes a missed milli spelling
    silent rather than a refusal."""
    ys = [0.2] * 21
    ys[5] = 5.0
    ys[12] = 1.5
    return ys


@pytest.mark.parametrize('yunits', [
    'mAU', 'Absorbance (mAU)', 'Absorbance Units (mAU)', 'mAbs',
    'MILLIABSORBANCE', 'mAU (Absorbance)',
])
def test_a_milli_absorbance_spelling_carries_its_factor(client, tmp_path,
                                                        yunits):
    """Normalisation only removes punctuation, so `Absorbance (mAU)` arrives
    as ABSORBANCEMAU. Matching nothing, it fell through to the technique and
    0.2 mAU was converted as 0.2 AU: a thousand times too dark, with
    `##$CSTRANSMITTANCE=true` written over it, which refuses every later
    conversion. A wrong scale is worse than a refusal, because it looks like
    a spectrum.
    """
    source = _curve(tmp_path, 'UV/VIS SPECTRUM', yunits, _weak_chromatogram())
    composed = _composed_jcamp(_post(client, str(source), transmittance='true'))
    maxy = float(re.search(r'##MAXY=(.*)', composed).group(1))
    # 0.2 mAU = 0.0002 A, so T = 99.954 %
    assert maxy == pytest.approx(99.954, abs=0.01)


@pytest.mark.parametrize('yunits', [
    'ABSORBANCE', 'ABS', 'Abs.', 'ABSORBANCE UNITS', 'Absorbance (AU)',
])
def test_an_unscaled_absorbance_spelling_carries_no_factor(client, tmp_path,
                                                           yunits):
    """The counterpart. `ABSORBANCE UNITS` is absorbance, not milli-anything,
    so the same numbers mean something else and must not be scaled. It used
    to reach the right answer only where the technique happened to absorb,
    and to be refused as "declares no absorbance unit" everywhere else.
    """
    source = _curve(tmp_path, 'FOO SPECTRUM', yunits, _weak_chromatogram())
    composed = _composed_jcamp(_post(client, str(source), transmittance='true'))
    maxy = float(re.search(r'##MAXY=(.*)', composed).group(1))
    # 0.2 A, so T = 63.096 %
    assert maxy == pytest.approx(63.096, abs=0.01)


@pytest.mark.parametrize('yunits', [
    'REFLECTANCE', '%R', 'R', 'F(R)', 'K-M', 'KUBELKA-MUNK',
    'Kubelka-Munk units', 'log(1/R)', 'REMISSION',
])
def test_a_reflectance_spelling_is_refused(client, tmp_path, yunits):
    """A dark sample: the baseline sits low, so the shape heuristic sees
    nothing wrong and the trace was converted and stamped `% TRANSMITTANCE`.
    The refusal this PR added caught only the spellings a catalogue uses --
    an instrument writes `%R`, `F(R)` or `K-M`.
    """
    dark = [0.05] * 21
    dark[5] = 0.80
    source = _curve(tmp_path, 'UV/VIS SPECTRUM', yunits, dark)
    response = _post(client, str(source), transmittance='true')
    assert response.status_code == 422
    assert 'neither absorbance nor transmittance' in json.loads(
        response.data)['error']


def test_the_peak_threshold_travels_through_the_conversion(tmp_path):
    """`technique.threshold` is a fraction of the maximum, and the two maxima
    are not linearly related: %T = 100 * 10**(-A).

    Mirroring the fraction linearly (`1 - threshold`) turned "above 5% of the
    absorbance maximum" into "deeper than about a quarter of it", so every
    small peak disappeared the moment a chromatogram was converted -- which
    is a conversion this PR is what made possible.
    """
    ys = [2.0] * 41
    ys[9], ys[10], ys[11] = 60.0, 100.0, 60.0
    ys[29], ys[30], ys[31] = 7.0, 12.0, 7.0
    source = _curve(tmp_path, 'UV/VIS SPECTRUM', 'mAU', ys)

    plain = JcampCurveConverter(JcampBaseConverter(str(source), {}))
    converted = JcampCurveConverter(
        JcampBaseConverter(str(source), {'transmittance': 'true'}))

    assert plain.peak_threshold == 0.05
    assert converted.peak_threshold == pytest.approx(0.9931, abs=1e-4)
    assert sorted(converted.auto_peaks['x']) == sorted(plain.auto_peaks['x'])
    assert len(converted.auto_peaks['x']) == 2


def test_the_inverted_multiplet_label_keeps_its_horizontal_side(tmp_path):
    """`rotation=90` with `rotation_mode='anchor'` swaps the two alignments:
    `ha` places the text vertically on screen, `va` horizontally. Flipping
    both moved the label across its own centre line as well as across the
    trace, and `invert_y` inverts the y axis, not the x.
    """
    upright = _ir_composer(tmp_path)
    flipped = _ir_composer(tmp_path, invert_y=True)
    assert upright._rotated_anchor() == {
        'ha': 'right', 'va': 'top'}
    assert flipped._rotated_anchor() == {
        'ha': 'left', 'va': 'top'}


# - - - an instruction is honoured or refused, never dropped - - -

def test_mass_spectrometry_refuses_a_transmittance_request(client):
    """MS has its own converter and composer and never reaches the code that
    answers `transmittance`, so the instruction was dropped and the file came
    back 200 and unconverted -- indistinguishable, to the caller, from a
    conversion that had happened. Every other non-absorbing technique says
    why it cannot.
    """
    response = _post(client, './tests/fixtures/source/ms/svs813f1.jdx',
                     transmittance='true')
    assert response.status_code == 422
    assert 'does not measure absorption' in json.loads(response.data)['error']
    # and without the instruction nothing changes
    assert _post(client, './tests/fixtures/source/ms/svs813f1.jdx'
                 ).status_code == 200


def _uvvis_archive(tmp_path, with_chromatogram):
    """A BagIt holding one UV/VIS absorbance spectrum, and with
    +with_chromatogram+ the HPLC UV/VIS trace that makes it an LC/MS dataset.
    A UV/VIS spectrum alone is not one."""
    import zipfile
    source = _curve(tmp_path, 'UV/VIS SPECTRUM', 'ABSORBANCE',
                    [0.02] * 20 + [1.0], name='member.jdx')
    target = tmp_path / 'archive.zip'
    with zipfile.ZipFile(target, 'w') as archive:
        archive.writestr('data/uv.jdx', source.read_text())
        if with_chromatogram:
            trace = _curve(tmp_path, 'HPLC UV/VIS SPECTRUM', 'ABSORBANCE',
                           [0.02] * 20 + [1.0], name='trace.jdx')
            archive.writestr('data/trace.jdx', trace.read_text())
        archive.writestr('bagit.txt', 'BagIt-Version: 0.97\n'
                                      'Tag-File-Character-Encoding: UTF-8\n')
        archive.writestr('manifest-sha256.txt', '')
    return target


def test_an_lcms_archive_refuses_a_transmittance_request(client, tmp_path):
    """The same instruction, the other path that silently dropped it. The
    member converts perfectly well on its own; read as part of an LC/MS
    dataset it cannot, and saying so is the only honest answer.
    """
    archive = _uvvis_archive(tmp_path, with_chromatogram=True)
    refused = _post(client, str(archive), transmittance='true')
    assert refused.status_code == 422
    assert 'LC/MS dataset' in json.loads(refused.data)['error']
    # the archive itself is fine; it is the instruction that cannot be met
    assert _post(client, str(archive)).status_code == 200


def test_a_uvvis_only_archive_honours_a_transmittance_request(client, tmp_path):
    """Without a chromatogram the archive is not an LC/MS dataset, so its
    UV/VIS member converts as it would on its own."""
    import io
    import zipfile
    archive = _uvvis_archive(tmp_path, with_chromatogram=False)
    response = _post(client, str(archive), transmittance='true')
    assert response.status_code == 200
    # a bare 200 cannot tell a converted file from a dropped instruction
    with zipfile.ZipFile(io.BytesIO(response.data)) as zf:
        name = next(n for n in zf.namelist() if n.endswith('.jdx'))
        jcamp = zf.read(name).decode('utf-8', 'replace')
    assert '##YUNITS=% TRANSMITTANCE' in jcamp
    assert '##$CSTRANSMITTANCE=true' in jcamp


@pytest.mark.parametrize('datatype', ['LC/MS', 'TOTAL ION CHROMATOGRAM'])
def test_a_single_lcms_file_refuses_a_transmittance_request(client, tmp_path,
                                                            datatype):
    """The third path that dropped it, and the one no fixture covers: an
    LC/MS file on its own goes to build_lcms_composer without an archive
    around it, so neither the MS guard nor the archive's guard saw it. It
    answered 200 with a zip that has no JCAMP in it at all, which is as
    silent as a dropped instruction gets.
    """
    source = _curve(tmp_path, datatype, 'ABSORBANCE', [0.02] * 20 + [1.0])
    refused = _post(client, str(source), transmittance='true')
    assert refused.status_code == 422
    assert 'does not measure absorption' in json.loads(refused.data)['error']
    assert _post(client, str(source)).status_code == 200


# - - - a label this app wrote over the data is not a declaration - - -

def _relabelled_legacy_chromatogram(tmp_path):
    """The shape every release before #298 produced: milli-absorbance values
    with `##YUNITS=TRANSMITTANCE` written over them.

    react-spectra-editor's own `hplc_uvvis_jcamp_2` fixture is this file:
    `##YUNITS=TRANSMITTANCE` with `##MAXY=409.8`, which no transmittance can
    be, and a `###YUNITS` dump that has been overwritten with `TRANSMITTANCE`
    as well. Two bands and a flat baseline, so a reversed polarity is visible
    as a peak in the gap between them.
    """
    ys = [2.0] * 41
    ys[9], ys[10], ys[11] = 60.0, 100.0, 60.0
    ys[29], ys[30], ys[31] = 7.0, 12.0, 7.0
    return _curve(tmp_path, 'HPLC UV/VIS SPECTRUM', 'TRANSMITTANCE', ys,
                  name='legacy.jdx')


def test_a_relabelled_legacy_file_is_not_read_as_transmittance(tmp_path):
    """These files are in production, and the ELN re-picks on every recompose.

    Letting the label decide gave `peaks_point_down`, and the picker then
    searched a milli-absorbance chromatogram for dips: one auto peak, at
    420 nm -- the *baseline between* the two bands. `##$CSTRANSMITTANCE` is
    what distinguishes a conversion this app actually made; without it the
    technique decides, as it did before this branch.
    """
    source = _relabelled_legacy_chromatogram(tmp_path)
    converter = JcampCurveConverter(JcampBaseConverter(str(source), {}))
    assert converter.peaks_point_down is False
    assert sorted(round(float(x), 1)
                  for x in converter.auto_peaks['x']) == [410.0, 430.0]


def test_our_own_record_still_says_the_trace_is_transmittance(tmp_path):
    """The other half: a file this app converted carries the record, and the
    record is believed. Otherwise the fix above would take the dips away from
    the spectra that really have them.
    """
    source = _relabelled_legacy_chromatogram(tmp_path)
    source.write_text(source.read_text().replace(
        '##YUNITS=TRANSMITTANCE',
        '##YUNITS=TRANSMITTANCE\n##$CSTRANSMITTANCE=true', 1))
    converter = JcampCurveConverter(JcampBaseConverter(str(source), {}))
    assert converter.peaks_point_down is True


def test_an_infrared_percent_transmittance_file_still_dips(tmp_path):
    """And the common case is untouched: a third-party %T infrared file
    carries no record either, and the infrared descriptor says dips, so the
    answer is the same from either direction.
    """
    converter = _probe(TRANSMITTANCE_SHAPED, 'INFRARED SPECTRUM', tmp_path)
    assert converter.technique.peaks_inverted is True
    assert converter.peaks_point_down is True


# `is_absorbance_unit` has no caller: `absorbance_scale` covers every use.
# It is kept as a public predicate beside `is_transmittance_unit`, so it is
# tested like one.
@pytest.mark.parametrize('unit, expected', [
    ('ABSORBANCE', True), ('Absorbance', True), ('ABSORBANCE UNITS', True),
    ('mAU', True), ('MILLI-ABSORBANCE UNITS', True),
    ('TRANSMITTANCE', False), ('%T', False), ('ARBITRARY UNITS', False),
    ('', False), (None, False),
])
def test_is_absorbance_unit(unit, expected):
    from chem_spectra.lib.converter.jcamp.units import absorbance_scale, is_absorbance_unit
    assert is_absorbance_unit(unit) is expected
    # the same answer as absorbance_scale, which the conversion uses
    assert (absorbance_scale(unit) is not None) is expected
