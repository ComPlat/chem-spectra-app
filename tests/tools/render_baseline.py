"""What every fixture draws, recorded, so a refactor of the rendering code can
show that it draws the same.

`snapshot_baseline` pins what the app reads and composes; nothing there pins
the images. This records a hash of every PNG (and of every composed JCAMP,
with its date lines dropped) that the endpoints answer, for:

- each fixture under tests/fixtures/source through `/zip_jcamp_n_img`, the
  route that answers every upload shape (one curve, a processed Bruker
  upload's several, a BagIt archive's members and their combined image, an
  LC/MS preview);
- a few overlay sets through `/combine_images`;
- optionally every file under a directory of your own (`--corpus`).

    python -m tests.tools.render_baseline record before.json [--corpus DIR]
    python -m tests.tools.render_baseline check  before.json [--corpus DIR]

Record on the commit before a change, check on the commit after.

**A local check, not a CI gate.** PNG bytes depend on the installed fonts and
freetype, so a record is only comparable with one made on the same machine
and environment. A Bruker FID is phased by an iterative optimiser whose last
digits can differ between builds (see `snapshot_baseline._drive`), which is
another reason to compare like with like.
"""

import argparse
import hashlib
import io
import json
import logging
import re
import sys
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / 'tests' / 'fixtures' / 'source'
MOLFILE = SOURCE / 'molfile' / 'svs813f1_B.mol'

# Inputs that are not spectra, or that other routes own.
SKIP_DIRS = {'molfile', 'nmrium'}
SKIP_SUFFIXES = {
    '.md', '.json', '.txt', '.csv', '.png', '.jpg', '.pdf', '.yaml', '.yml',
    '.mol',
}

# Lines that carry the time of the run, not the content.
DATE_PREFIXES = (
    b'##DATE', b'##TIME', b'##LONGDATE', b'##$CSDATE', b'##$CSAUTOMETADATA',
)

# Overlay sets for /combine_images: same-technique groups, the way the
# editor combines them.
COMBINE_SETS = {
    'nmr-13c': ['13C-DEPT135.dx', '13C-CPD.dx'],
    'nmr-1h': ['1H.dx', 'edit/edit_1H.dx', 'auto/auto_1H.dx'],
    'ir': ['IR.dx', 'edit/edit_IR.dx', 'auto/auto_IR.dx'],
    'xrd': ['xrd/Test_data_op_001_XRD.jdx', 'xrd/Test_data_op_002_XRD.jdx'],
    'cv': ['cyclicvoltammetry/RCV_LSH-R444_full+Fc.jdx', 'CHI-224_10.jdx'],
    'ms': ['ms/ms_v6.dx', 'ms/svs813f1.jdx', 'ms/MS_ESI.jdx'],
}


def _hash(data):
    return hashlib.sha1(data).hexdigest()[:16]


def _jcamp_hash(data):
    lines = data.split(b'\n')
    return _hash(b'\n'.join(
        line for line in lines if not line.startswith(DATE_PREFIXES)))


def _member_hash(name, data):
    if data.startswith(b'\x89PNG'):
        return 'png ' + _hash(data)
    return 'jdx ' + _jcamp_hash(data)


def _zip_record(response):
    if response.status_code != 200:
        body = response.get_json(silent=True) or {}
        # File names in a message can be temporary ones, different each run.
        error = re.sub(r'\S+\.[A-Za-z]{2,6}\b', '<file>', str(body.get('error', '')))
        return {'status': response.status_code, 'error': error[:120]}
    if response.mimetype != 'application/zip':
        return {'status': 200, 'body': _hash(response.data)}
    with zipfile.ZipFile(io.BytesIO(response.data)) as archive:
        members = [_member_hash(n, archive.read(n)) for n in archive.namelist()]
    return {'status': 200, 'members': members}


def _upload(client, path):
    data = {'file': (io.BytesIO(path.read_bytes()), path.name)}
    if path.suffix.lower() == '.zip':
        data['molfile'] = (io.BytesIO(MOLFILE.read_bytes()), MOLFILE.name)
    return client.post('/zip_jcamp_n_img', data=data,
                       content_type='multipart/form-data')


def _combine(client, names):
    files = [(io.BytesIO((SOURCE / n).read_bytes()), Path(n).name)
             for n in names]
    labels = [Path(n).name for n in names]
    return client.post('/combine_images',
                       data={'files[]': files, 'list_file_names[]': labels},
                       content_type='multipart/form-data')


def _inputs(directory):
    for path in sorted(directory.rglob('*')):
        if not path.is_file() or path.suffix.lower() in SKIP_SUFFIXES:
            continue
        if SKIP_DIRS.intersection(path.relative_to(directory).parts[:-1]):
            continue
        yield path


def collect(corpus=None):
    logging.disable(logging.CRITICAL)
    from chem_spectra import create_app
    app = create_app()
    client = app.test_client()

    record = {}
    for path in _inputs(SOURCE):
        key = 'fixture/' + str(path.relative_to(SOURCE))
        record[key] = _zip_record(_upload(client, path))
    for name, names in COMBINE_SETS.items():
        record['combine/' + name] = _zip_record(_combine(client, names))
    if corpus:
        corpus = Path(corpus)
        for path in _inputs(corpus):
            key = 'corpus/' + str(path.relative_to(corpus))
            record[key] = _zip_record(_upload(client, path))
    return record


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    parser.add_argument('mode', choices=['record', 'check'])
    parser.add_argument('path', help='the record to write or compare with')
    parser.add_argument('--corpus', help='a directory of further inputs')
    args = parser.parse_args(argv)

    current = collect(args.corpus)
    images = sum(m.startswith('png ')
                 for r in current.values() for m in r.get('members', []))
    if args.mode == 'record':
        Path(args.path).write_text(json.dumps(current, indent=1, sort_keys=True))
        print(f'recorded {len(current)} inputs, {images} images')
        return 0

    before = json.loads(Path(args.path).read_text())
    # Only what ran this time: a record made with --corpus can be checked
    # without it, against the fixtures and overlays alone.
    changed = sorted(k for k in current if before.get(k) != current[k])
    for key in changed:
        print(f'{key}\n  before {before.get(key)}\n  after  {current.get(key)}')
    print(f'{len(changed)} of {len(current)} inputs differ; {images} images')
    return 1 if changed else 0


if __name__ == '__main__':
    sys.exit(main())
