"""What every fixture produces, recorded, so a change in output is noticed.

`tests/test_snapshots.py` compares each fixture's current observables with the
record under `tests/snapshots/`, so any change in what the app reads or
composes fails a test and names the fixture. When a change is intended,
re-record and commit the new records with it:

    python -m tests.tools.snapshot_baseline          # write
    python -m tests.tools.snapshot_baseline --check  # compare, exit 1 on drift

It was written for the nmrglue migration (#305), where every observable had to
stay identical across the move or be justified one by one. It outlives that as
a guard.

**What a record holds.** The chosen block's datatype and data class, x and y
(length, first, last and a hash), factors, the boundary, labels, peaks and
integral tables, the MS runs for mass spectra, and the composed JCAMP's length
and hash. Not the composed text itself: kept whole it was 6 MB of output that
every intended change would rewrite. The hash catches any change to it; to see
*what* changed, render the fixture on both commits.

**What it deliberately does not record:** indices or descriptor field names,
which refactors rename. The chosen block is identified by its datatype and the
x range it produced.

Everything is reached through `TransformerModel`, the same entry point the
endpoints use.
"""

import argparse
import hashlib
import json
import os
import sys
from pathlib import Path

from werkzeug.datastructures import FileStorage

from chem_spectra.controller.helper.file_container import FileContainer
from chem_spectra.lib.converter.bagit.base import BagItBaseConverter
from chem_spectra.model.transformer import TransformerModel

ROOT = Path(__file__).resolve().parents[2]
FIXTURES = ROOT / 'tests' / 'fixtures'
# Deliberately not under tests/fixtures/. These are harness output, not
# fixtures, and `test_shorten_label.py` asserts that every basename under
# tests/fixtures is short enough to survive legend truncation -- which the
# flattened snapshot names are not. Keeping them out also stops the harness
# from globbing its own composed .jdx files back in as inputs.
SNAPSHOTS = ROOT / 'tests' / 'snapshots'

# Bruker FIDs arrive as zips and take a different branch through the
# transformer, so they carry the molfile the zip path expects.
MOLFILE = FIXTURES / 'source' / 'molfile' / 'svs813f1_B.mol'


def _digest(value):
    return hashlib.sha1(repr(value).encode()).hexdigest()[:16]


def _array(values, exact=True):
    """A sequence recorded so that a diff names what moved.

    The hash catches any change at all; first/last/len say where to look.
    Without `exact`, the hash is left out -- see `_drive`.
    """
    if values is None:
        return None
    seq = list(values)
    if not seq:
        return {'len': 0}
    summary = {
        'len': len(seq),
        'first': round(float(seq[0]), 8),
        'last': round(float(seq[-1]), 8),
    }
    if exact:
        # separated, or [0, 1, 23] and [0, 12, 3] hash alike
        summary['sha1'] = hashlib.sha1(
            b','.join(f'{float(v):.10g}'.encode() for v in seq)
        ).hexdigest()
    return summary


def _peaks(peaks, exact=True):
    if not peaks:
        return None
    summary = {'n': len(peaks.get('x') or [])}
    if exact:
        summary['sha1'] = _digest(peaks)
    return summary


def _text(lines):
    """Composed JCAMP, as text, to be measured."""
    if not lines:
        return None
    body = lines.read() if hasattr(lines, 'read') else ''.join(lines)
    if isinstance(body, bytes):
        body = body.decode('utf-8', 'replace')
    return body


def _observables(converter, composer, exact=True):
    """The per-fixture record.

    `target` is how the chosen block is identified without an index: its
    declared datatype plus the x range it produced. If A3 selects a different
    block, one of the two moves.
    """
    xs = getattr(converter, 'xs', None)
    ys = getattr(converter, 'ys', None)
    record = {
        'typ': getattr(converter, 'typ', None),
        'threshold': getattr(converter, 'threshold', None),
        'title': getattr(converter, 'title', None),
        'target': {
            'datatype': getattr(converter, 'datatype', None),
            'dataclass': getattr(converter, 'dataclass', None),
        },
        'xs': _array(xs),
        'ys': _array(ys, exact=exact),
        'factor': getattr(converter, 'factor', None),
        'boundary': getattr(converter, 'boundary', None),
        'label': getattr(converter, 'label', None),
        'auto_peaks': _peaks(getattr(converter, 'auto_peaks', None), exact),
        'edit_peaks': _peaks(getattr(converter, 'edit_peaks', None), exact),
        # Integrals live in two tables, not one attribute named for them.
        'itg_table': getattr(converter, 'itg_table', None),
        'mpy_itg_table': getattr(converter, 'mpy_itg_table', None),
    }
    record.update(_ms_observables(converter))
    if composer is not None and exact:
        jcamp = _text(composer.tf_jcamp())
        record['jcamp'] = {
            'len': len(jcamp) if jcamp else 0,
            'sha1': hashlib.sha1(jcamp.encode()).hexdigest() if jcamp else None,
        }
    return json.loads(json.dumps(record, default=_jsonable))


def _ms_observables(converter):
    """MS takes a different converter with a different vocabulary.

    `JcampMSConverter` has no xs/ys, factor or peaks; its spectrum lives in
    `.data` as an (N, 2) array per run. Without this the MS fixtures record
    almost nothing, and a migration could lose a whole run unnoticed -- which
    is exactly what A4 changes, since it replaces the cross-block merge.
    """
    if type(converter).__name__ not in ('JcampMSConverter', 'MSConverter'):
        return {}
    data = getattr(converter, 'data', None)
    runs = []
    if data is not None:
        for run in data:
            pairs = run.reshape(-1, 2) if hasattr(run, 'reshape') else run
            runs.append({
                'mz': _array([p[0] for p in pairs]),
                'intensity': _array([p[1] for p in pairs]),
            })
    return {
        'ms': {
            'runs': runs,
            'n_spectra': len(getattr(converter, 'spectra', []) or []),
            'auto_scan': getattr(converter, 'auto_scan', None),
            'exact_mz': getattr(converter, 'exact_mz', None),
            'thres': getattr(converter, 'thres', None),
            'n_datatables': len(getattr(converter, 'datatables', []) or []),
        }
    }


def _jsonable(value):
    """numpy scalars and arrays reach here; nothing else should."""
    if hasattr(value, 'tolist'):
        return value.tolist()
    return str(value)


def fixtures():
    """Every JCAMP the app can be asked to read, plus the Bruker zips.

    The files under `result/`, `edit/` and `auto/` are composed outputs that
    the app reads back in, so they are inputs too.
    """
    found = []
    for path in sorted(FIXTURES.rglob('*')):
        if path.suffix.lower() in {'.jdx', '.dx', '.jcamp'}:
            found.append(path)
    for path in sorted((FIXTURES / 'source' / 'bruker').glob('*.zip')):
        found.append(path)
    # The synthetic LC/MS BagIt (tests/tools/make_lcms_fixture.py): the only
    # upload that drives the LC/MS reader and writer end to end.
    found.append(FIXTURES / 'source' / 'lcms' / 'lcms_synthetic.zip')
    return found


def record(path):
    ext = path.suffix.lower().lstrip('.')
    # to_converter reads params['ext'] unconditionally, so it is always set.
    params = {'ext': ext}
    # A bare filename, as an upload carries. `FileStorage(handle)` alone takes
    # `handle.name`, the absolute path, and the Bruker path writes it into the
    # title -- so the record named the machine it was made on and failed
    # everywhere else.
    with open(path, 'rb') as handle:
        container = FileContainer(FileStorage(handle, filename=path.name))
        molfile = None
        if path.parent.name == 'lcms':
            return _drive(container, molfile, params)
        if ext == 'zip' and MOLFILE.exists():
            with open(MOLFILE, 'rb') as molhandle:
                molfile = FileContainer(
                    FileStorage(molhandle, filename=MOLFILE.name))
                return _drive(container, molfile, params, exact=False)
        return _drive(container, molfile, params, exact=ext != 'zip')


def _drive(container, molfile, params, exact=True):
    """`exact` is False for a Bruker FID, which is processed here rather than
    read: it is phased by `autops`, an iterative optimiser whose path turns on
    bit-level floating-point differences between builds and CPUs. Measured: CI's
    Python 3.12 runner and this machine, with the same numpy and scipy, agree
    on x, length, first and last y, y boundaries, factors and peak counts, and
    disagree in the tenth significant digit of interior y values -- so in the
    y hash, the peak hashes and the composed JCAMP's hash. Those are left out
    for an FID; everything that agreed is kept. A JCAMP is read, not
    optimised, and keeps every hash.

    A Bruker zip with processed data returns a list: the raw FID first,
    phased as above, then one spectrum per processed `pdata` directory, which
    is read and baseline-corrected rather than optimised. Each is recorded,
    in order, under `spectra`, so a changed or dropped output is noticed;
    `exact` applies to the raw FID alone.
    """
    model = TransformerModel(container, molfile=molfile, params=params)
    converter = model.to_converter()
    composer, _ = model.to_composer()
    if isinstance(composer, list):
        # the endpoints render every entry (transform_api's sequence branch)
        return {'spectra': [
            _observables(c.core, c, exact=exact if idx == 0 else True)
            for idx, c in enumerate(composer)
        ]}
    if isinstance(composer, BagItBaseConverter):
        return _bagit_observables(composer)
    if isinstance(converter, list):
        converter = converter[0] if converter else None
    if converter is None or converter is False:
        return {'error': 'no converter'}
    # The zip/FID path hands back a `FidBaseConverter`, which carries none of
    # the observables -- those live on the `JcampCurveConverter` the
    # composer was built from. That core is the technique converter on every
    # path, so read from it wherever there is one.
    subject = getattr(composer, 'core', None) if composer else None
    return _observables(subject if subject is not None else converter,
                        composer or None, exact=exact)


def _bagit_observables(bagit):
    """A BagIt answers its members' composed JCAMPs, in order, plus images.
    Each JCAMP is recorded by its member stem, length and hash."""
    members = []
    for stem, tf in zip(bagit.archive_entry_stems, bagit.data or [], strict=True):
        body = _text(tf)
        members.append({
            'stem': stem,
            'len': len(body) if body else 0,
            'sha1': hashlib.sha1(body.encode()).hexdigest() if body else None,
        })
    return {
        'bagit': members,
        'images': len(bagit.images or []),
        'combined_image': bagit.combined_image is not None,
    }


def snapshot_path(path):
    return SNAPSHOTS / (
        str(path.relative_to(FIXTURES)).replace(os.sep, '__') + '.json'
    )


def render(path):
    """The record for one fixture, exactly as it is stored."""
    try:
        current = record(path)
    except Exception as err:            # a fixture that stops parsing is
        current = {'error': f'{type(err).__name__}: {err}'}   # itself news
    return json.dumps(current, indent=2, sort_keys=True) + '\n'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        '--check', action='store_true',
        help='compare against the stored snapshots instead of writing them',
    )
    args = parser.parse_args()

    SNAPSHOTS.mkdir(parents=True, exist_ok=True)
    drift = []
    for path in fixtures():
        body = render(path)
        target = snapshot_path(path)
        if args.check:
            if not target.exists():
                drift.append(f'{path.name}: no snapshot recorded')
            elif target.read_text(encoding='utf-8') != body:
                drift.append(f'{path.name}: differs')
        else:
            target.write_text(body, encoding='utf-8')
            print(f'wrote {target.relative_to(ROOT)}')

    if args.check:
        for line in drift:
            print(line)
        print(f'{len(drift)} drift(s) across {len(fixtures())} fixtures')
        return 1 if drift else 0
    return 0


if __name__ == '__main__':
    sys.exit(main())
