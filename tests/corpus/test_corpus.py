"""Every file of the chem-spectra-test-files corpus converts or is refused
with a reason; none answers 500.

The corpus is a separate, private repository of real instrument exports:
the file shapes the fixtures here do not have. It is a check, not the
source of the fixtures, which stay in tests/fixtures/. These tests run only
when `CHEMSPECTRA_TEST_FILES` points at a clone of it, and skip otherwise --
in an ordinary test run, a fork, or Dependabot. See INSTALL.md, "Corpus
check".

Each file goes through /zip_jcamp_n_img, the route the ELN uploads to.
"""
import io
import os
from pathlib import Path

import pytest

ROOT = os.environ.get('CHEMSPECTRA_TEST_FILES')
DATA = Path(ROOT) / 'test_data' if ROOT else None

# Not spectra: documentation, the corpus's own metadata, and molfiles, which
# are sent alongside a spectrum rather than on their own.
SKIP_DIRS = {'molfile'}
SKIP_SUFFIXES = {
    '.md', '.json', '.txt', '.csv', '.png', '.jpg', '.pdf', '.yaml', '.yml',
    '.mol',
}


def _inputs():
    if DATA is None or not DATA.is_dir():
        return []
    return [
        path for path in sorted(DATA.rglob('*'))
        if path.is_file()
        and path.suffix.lower() not in SKIP_SUFFIXES
        and not SKIP_DIRS.intersection(path.relative_to(DATA).parts[:-1])
    ]


INPUTS = _inputs()

pytestmark = pytest.mark.skipif(
    not INPUTS,
    reason='CHEMSPECTRA_TEST_FILES is not set to a clone of chem-spectra-test-files',
)


@pytest.mark.parametrize(
    'path', INPUTS or [None],
    ids=[str(p.relative_to(DATA)) for p in INPUTS] or ['no-corpus'],
)
def test_converts_or_is_refused_with_a_reason(client, path):
    response = client.post(
        '/zip_jcamp_n_img', content_type='multipart/form-data',
        data={'file': (io.BytesIO(path.read_bytes()), path.name)},
    )

    assert response.status_code != 500, f'{path.name} answered 500'
    if response.status_code >= 400:
        body = response.get_json(silent=True) or {}
        assert str(body.get('error', '')).strip(), (
            f'{path.name} was refused ({response.status_code}) without a reason')
