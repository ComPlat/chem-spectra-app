# INSTALL

## 1. Requirements

- **Python ≥ 3.14.** CI tests 3.14, and the `Dockerfile.p2d` image runs it.
- **[uv](https://docs.astral.sh/uv/)** for the environment and
  **[just](https://just.systems/)** for the recipes (`just` lists them).
- **Docker**, for the msconvert sidecar that converts RAW mass-spectrometry files.

## 2. Local setup

```sh
git clone https://github.com/ComPlat/chem-spectra-app.git
cd chem-spectra-app
just sync        # uv sync --frozen --all-groups: the locked dependencies, dev tools included
```

All commands below run from the repository root.

### 2.1. msconvert

```sh
just msconvert        # starts `msconvert_docker`, mounting ./chem_spectra/tmp as /data
just msconvert-stop
```

Locally the app runs `docker exec … msconvert_docker wine msconvert …` for real.
Run the ProteoWizard build CI tests against: the version is pinned in
`.github/workflows/unit_test.yml`.

### 2.2. `instance/config.py` (optional)

Every key has a default; create the file only to change one. The two
predictor URLs default to unset, and a prediction then answers that it is not
configured on this server.

```python
# instance/config.py
URL_DEEPIR = 'http://xxx.xxx.xxx.xxx:3008/infer_ir'
URL_NSHIFTDB = 'https://nmrshiftdb.nmr.uni-koeln.de/NmrshiftdbServlet/nmrshiftdbaction/quickcheck'
PREDICT_TIMEOUT = 120               # seconds to wait for either predictor
LOGS_FILE = '/path/to/logging.log'  # default: instance/logging.log
MAX_CONTENT_LENGTH = 200 * 1024 * 1024  # bytes; the largest request body accepted
MAX_ZIP_SIZE = 200                  # MB; the most an uploaded archive may unpack to
MAX_ZIP_MEMBERS = 1000              # the most files an uploaded archive may hold
```

Any key can also be set as a `FLASK_`-prefixed environment variable, which
overrides the file: for example `FLASK_MAX_ZIP_SIZE=500`.

A request over any of these limits is refused with **422** and the sizes, for
example `{"error": "the upload is 250.0 MB; the limit is 200.0 MB."}`. The
defaults leave room above the largest real files measured: LC/MS JCAMP exports
of about 47 MB, mzML of 38 MB, and a BagIt LC/MS archive that unpacks to about
120 MB.

## 3. Run

```sh
# development, on the port chem-spectra-client proxies to
FLASK_APP=chem_spectra FLASK_DEBUG=true uv run flask run --host=0.0.0.0 --port=3007

# production-style
just serve       # gunicorn -w 4 on :4000
```

Check that it answers:

```sh
curl localhost:3007/ping     # pong
```

## 4. Usage

Send a JCAMP-DX file (`.jdx`, `.dx`, `.jcamp`), a Bruker zip, a BagIt archive,
or a RAW / mzML file:

```sh
curl -F file=@target.jdx localhost:3007/zip_jcamp_n_img -o spectrum.zip
```

The answer is `spectrum.zip`, holding the composed JCAMP with its peak tables and
the preview image. A file the service will not process comes back as **422**
with `{"error": "<reason>"}`; see `docs/api-reference.md`.

## 5. Deployment

**Production** is the Chemotion stack, deployed with
[ChemOrc](https://github.com/Chemotion/ChemOrc). Its compose file runs the
`ptrxyz/chemotion:spectra-<version>` image, built by `chemotion-bakery` and not
from this repository's Dockerfile. That image sits beside the
`ptrxyz/chemotion:msconvert-<version>` sidecar, on the stack's network, with a
shared `spectra` volume.

**Developer deployments** of a branch use this repository's
`docker-compose.p2d.yml`. It builds the app from `Dockerfile.p2d`, which
installs the locked dependencies from `uv.lock` (`uv sync --frozen`), and runs
it beside the same msconvert sidecar, as a Dokploy *Docker Compose*
application:
- route a domain to the `app` service on port 4000 in the Domains tab;
- set environment variables in the UI. They reach the container through
  `.env`, which the compose file loads.

**Both images** wire msconvert the same way:
- `/bin/docker` is a shim that POSTs the msconvert command to the sidecar
  (`MSC_HOST=msconvert`, `MSC_PORT=4000`);
- the two containers exchange files through the shared volume, mounted at
  `/shared`.

**A deployment shared by several ELNs, or reachable from outside them**,
should also limit request bodies and request rates at its proxy. The app
enforces the limits above but has no rate limit of its own.

`just image` builds the developer image locally.

### 5.1. The proxy in front of the app

**Compression.** MS answers are large: `/api/v1/chemspectra/file/convert`
answers a big mzML with about 84 MB of JSON, which gzip at the proxy brings to
about 36 MB on the wire. With Traefik, put the `compress` middleware on the
app's router, for example as labels on the `app` service:

```yaml
    labels:
      - "traefik.http.middlewares.spectra-compress.compress=true"
      - "traefik.http.routers.spectra.rule=Host(`spectra.example.org`)"
      - "traefik.http.routers.spectra.middlewares=spectra-compress"
```

`/file/convert` sends the JCAMP base64-encoded inside JSON: a third larger than
the JCAMP, and it compresses less well than the text. A client that can take a
zip gets the JCAMP as plain text from `/zip_jcamp_n_img`; that zip is stored
uncompressed, so it gains from the same middleware.

**Timeouts.** Traefik's `transport.respondingTimeouts.readTimeout` defaults to
`60s` and bounds reading the whole request, body included, so an upload near
the 200 MB `MAX_CONTENT_LENGTH` over a slow link can be cut off. It is static
configuration on the entrypoint, not a router label:

```yaml
# traefik.yml
entryPoints:
  websecure:
    address: ":443"
    transport:
      respondingTimeouts:
        readTimeout: 600s
```

or `--entryPoints.websecure.transport.respondingTimeouts.readTimeout=600s`.
Traefik's defaults put no limit on the conversion itself (`writeTimeout` and
the servers transport's `responseHeaderTimeout` are `0s`); gunicorn's
`--timeout 600` in `Dockerfile.p2d` does. Keep it at least as long as any
proxy timeout you set, since RAW files converted through msconvert can take
minutes.

## 6. Tests and checks

```sh
just test        # pytest
just check       # ruff, mypy and pytest: what CI runs
just cov         # coverage report
```

The RAW conversion test needs `just msconvert` running.

Two harnesses compare what the app produces before and after a change:

```sh
python -m tests.tools.snapshot_baseline --check    # what each fixture reads and composes; also a test
python -m tests.tools.render_baseline record before.json   # on the commit before
python -m tests.tools.render_baseline check  before.json   # on the commit after
```

The render harness hashes every PNG and JCAMP the endpoints answer
(`--corpus DIR` adds files of your own). PNG bytes depend on fonts and
freetype, so compare records made on the same machine only.

## 7. Logging

Logs go to `instance/logging.log`, or to `LOGS_FILE` when set. Log through the
package logger:

```python
import logging

logger = logging.getLogger(__name__)
logger.warning('message')
```

`chem_spectra.*` module loggers propagate to the one file handler the app
factory installs.

## 8. Corpus check (optional)

`chem-spectra-test-files` is a separate, private repository of real
instrument exports: file shapes the fixtures in `tests/fixtures/` do not
have. `tests/corpus/` sends every file in it through `/zip_jcamp_n_img` and
fails on any 500, or on a refusal without a reason. It is a check beside the
fixtures, not their source; without the corpus those tests skip.

Locally, with read access to the repository:

```sh
git clone --depth 1 git@github.com:ComPlat/chem-spectra-test-files.git ../chem-spectra-test-files
just msconvert       # the corpus has RAW files
CHEMSPECTRA_TEST_FILES=../chem-spectra-test-files uv run python -m pytest tests/corpus
```

In CI, `.github/workflows/corpus.yml` runs it weekly and on demand
(Actions -> Corpus check -> Run workflow). It needs the repository secret
`TEST_FILES_TOKEN`:

1. Create a fine-grained personal access token: resource owner `ComPlat`,
   repository access *Only select repositories* -> `chem-spectra-test-files`,
   repository permissions *Contents: Read-only*, and nothing else. Give it an
   expiry and a name that says what it is for.
2. In this repository: Settings -> Secrets and variables -> Actions -> New
   repository secret, named `TEST_FILES_TOKEN`, with the token as its value.
3. Run the workflow once by hand to see it pass.

Without the secret the corpus job is skipped, not failed. Renew the token
before it expires; an expired one fails the checkout step.
