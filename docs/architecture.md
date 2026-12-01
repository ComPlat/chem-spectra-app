# Backend Architecture

This document describes the internal architecture of `chem-spectra-app` for developers who need to modify the backend safely.

It focuses on code structure, system boundaries, and the main data handoffs. For first-time project context, read `docs/onboarding.md` first. For runtime execution paths, read `docs/core-flows.md`.

## 1. Architecture Overview

`chem-spectra-app` is a modular Flask monolith.

<div align="center" style="overflow-x: auto;">
  <img src="./diagrams/generated/backend-layers-technical.svg" alt="Backend Layers Technical View" width="100%" style="width: 100%; min-width: 1000px; max-height: 840px; height: auto; object-fit: contain;">
</div>
<br />
The application runs as one Flask app, created by `create_app()` in `chem_spectra/__init__.py`. The WSGI entrypoint is `server.py`, which exposes `app = create_app()` for Gunicorn.

The code is organized into three main layers:

| Layer | Main path | Primary responsibility |
|---|---|---|
| Controller | `chem_spectra/controller/` | HTTP request handling, input extraction, response formatting |
| Model | `chem_spectra/model/` | Application orchestration and workflow decisions |
| Lib | `chem_spectra/lib/` | Domain-specific conversion, composition, chemistry, and shared utilities |

The application is not split into separate backend services in this repository. It registers multiple Flask blueprints in a single app:

- `file_api` from `chem_spectra/controller/file_api.py`
- `infer_api` from `chem_spectra/controller/inference_api.py`
- `trans_api` from `chem_spectra/controller/transform_api.py`
- `spectra_layout_api` from `chem_spectra/controller/spectra_layout_api.py`

The backend is mostly file-oriented:

- it receives uploaded files;
- reads file content into wrappers such as `FileContainer`;
- writes temporary files for libraries that need paths;
- converts spectra into generated outputs;
- returns JSON, direct files, or ZIP archives.

`chem-spectra-app` processes uploaded files in request-scoped workflows and returns generated outputs to callers.

In the Chemotion ELN integration, the ELN Rails backend stores generated results as attachments after proxying requests to `chem-spectra-app`.

## 2. Layer Responsibilities

### Controller Layer

Path: `chem_spectra/controller/`

The controller layer is responsible for HTTP-level behavior.

It should contain:

- Flask route declarations.
- Request parsing.
- Upload extraction through `FileContainer`.
- Form parameter extraction through `extract_params()`.
- Calling model-layer classes.
- Response formatting through `jsonify()`, `send_file()`, ZIP helpers, or `refuse()` (422 with `{"error": ...}`).
- HTTP-specific behavior such as response headers.

Important files:

- `chem_spectra/controller/file_api.py`
- `chem_spectra/controller/transform_api.py`
- `chem_spectra/controller/inference_api.py`
- `chem_spectra/controller/spectra_layout_api.py`
- `chem_spectra/controller/helper/file_container.py`
- `chem_spectra/controller/helper/refusal.py`
- `chem_spectra/controller/helper/params.py` (what a request asks for)
- `chem_spectra/controller/helper/responses.py` (zip answers)

Logic that belongs in controllers:

- Selecting the endpoint contract.
- Reading `request.files`, `request.form`, or `request.json`.
- Constructing the correct model call.
- Returning the result in the expected HTTP format.

Logic that should not be placed in controllers:

- Format parsing logic.
- Spectral calculations.
- RDKit molecule processing.
- Matplotlib rendering logic.
- External prediction protocol details beyond calling the model.
- Reusable conversion decisions that belong in `TransformerModel`.

Examples:

- `file_api.py` handles versioned file conversion, refresh, save, and molfile conversion endpoints.
- `transform_api.py` handles transformation-oriented endpoints such as `/zip_jcamp_n_img`, `/jcamp`, `/image`, `/nmrium`, and `/combine_images`.
- `inference_api.py` handles prediction routes and delegates NMR, IR, and MS logic to `InferencerModel`.
- `spectra_layout_api.py` reads the JCAMP data type mapping and returns it as JSON.

#### Controller Endpoint Map

The controller surface is easier to understand by grouping routes by blueprint and response type.

<div align="center" style="overflow-x: auto;">
  <img src="./diagrams/generated/controller-endpoint-map.svg" alt="Controller Endpoint Map" width="100%" style="width: 100%; min-width: 1000px; max-height: 840px; height: auto; object-fit: contain;">
</div>

<br />

Blueprint responsibilities:

- `file_api` exposes the versioned API for file conversion, save, refresh, and molfile conversion.
- `transform_api` exposes transformation helpers that return ZIP archives or direct generated files.
- `inference_api` exposes NMR, IR, and MS prediction routes.
- `spectra_layout_api` exposes the JCAMP layout mapping used by clients.

For the exact route, handler, main input, and main output table, see `docs/api-reference.md`.

### Model Layer

Path: `chem_spectra/model/`

The model layer is responsible for application-level orchestration. It connects HTTP requests to lower-level libraries without being tied to Flask response formatting.

It should contain:

- Workflow decisions.
- Coordination between converters and composers.
- Coordination between molecule processing and predictions.
- Handling of domain-level return shapes used by controllers.
- Integration points with external services.

Important files:

- `chem_spectra/model/transformer.py`
- `chem_spectra/model/inferencer.py`
- `chem_spectra/model/molecule.py`
- `chem_spectra/model/concern/property.py`

Logic that belongs in models:

- Deciding which conversion pipeline applies to a file.
- Calling the right converter and composer combination.
- Preparing data for external prediction services.
- Combining molecule-derived data with spectrum-derived data.
- Returning generated temporary files or structured prediction results.

Logic that should not be placed in models:

- Flask route declarations.
- Direct HTTP response construction.
- Low-level JCAMP parsing.
- Low-level Matplotlib drawing details.
- File-format-specific parsing that belongs in converters.
- Output-file rendering logic that belongs in composers.

### Lib Layer

Path: `chem_spectra/lib/`

The lib layer contains the domain-specific implementation details.

It should contain:

- File format parsers.
- Spectral data converters.
- Output composers.
- Chemistry helper code.
- Shared numerical and buffer utilities.
- Data preparation pipelines such as IR standardization.

Important subdirectories:

- `chem_spectra/lib/converter/`
- `chem_spectra/lib/composer/`
- `chem_spectra/lib/chem/`
- `chem_spectra/lib/data_pipeline/`
- `chem_spectra/lib/shared/`

Logic that belongs in `lib`:

- Reading JCAMP, Bruker FID, CDF, mzML, mzXML, RAW, BagIt, and NMRium inputs.
- Classifying spectrum types.
- Building JCAMP output.
- Rendering images.
- Generating CSV output.
- Reducing points, calculating peaks, handling integrations, and formatting spectral metadata.

Logic that should not be placed in `lib`:

- Flask request parsing.
- Endpoint-specific response construction.
- Application-wide routing decisions that choose an entire workflow.
- Production deployment configuration.

## 3. Key Components

### `TransformerModel`

File: `chem_spectra/model/transformer.py`

`TransformerModel` is the central orchestration class for spectrum transformation.

`convert()` is what controllers call: it runs the reader the upload needs
and returns a `Conversion`, one shape on every path -- the composers and
their converters (empty when nothing converted), `invalid_molfile`, the
`BagItModel` for an archive upload (`model/bagit.py`), and `sequence` for a
processed Bruker upload, which answers several spectra. Which kind of zip an
upload is, is read by `model/upload_routing.py`.

The older methods are built on `convert()` and kept for tests and a few
routes:

- `convert2jcamp()`
- `convert2img()`
- `convert2jcamp_img()`
- `to_composer()`
- `to_converter()`
- `tf_predict()`
- `tf_nmrium()`
- `tf_combine()`: one image of several spectra. Every curve is drawn; the
  spectrum `jcamp_idx` names (default `0`, counted in the order the files
  were sent) is drawn with its annotations too: peaks, integrals,
  multiplets, CV pairs and its info box. Combined images are rendered at
  200 dpi, like single ones. It draws through `composer/overlay.py`, as a
  BagIt archive's combined image does; the two differ only where the
  renderer's arguments say (x fitted to every curve or by matplotlib, and
  where the CV exponent is read from).

#### Role

`TransformerModel` decides which conversion pipeline to use for a given uploaded file.

It chooses and wires together:

- a converter, which reads or normalizes the input;
- a composer, which produces output artifacts.

#### Decision Logic

The main decision point is `convert()` (its `_path()` picks the reader).

<div align="center" style="overflow-x: auto;">
  <img src="./diagrams/generated/transformer-decision-flow.svg" alt="Transformer Decision Flow" width="100%" style="width: 100%; min-width: 1000px; max-height: 840px; height: auto; object-fit: contain;">
</div>

<br />

It checks:

- the uploaded filename extension via `self.file.name`;
- the requested extension override via `self.params['ext']`.

The main branches are:

| Input type | Pipeline |
|---|---|
| `raw`, `mzml`, `mzxml` | `MSConverter` -> `MSComposer` |
| `cdf` | `CdfBaseConverter` -> `CdfMSConverter` -> `MSComposer` |
| `zip` with Bruker `fid` | `FidBaseConverter` or `FidHasBruckerProcessed` -> `JcampCurveConverter` -> `CurveComposer` |
| `zip` with `bagit.txt` | `BagItModel` |
| JCAMP-like input | `JcampBaseConverter` -> `JcampMSConverter`/`MSComposer` or `JcampCurveConverter`/`CurveComposer` |

The ZIP path is more complex:

- `zip2cvp()` extracts the ZIP into a `TemporaryDirectory`.
- It searches for Bruker FID data through `search_brucker_binary()`.
- It checks whether processed Bruker data exists through `search_processed_file()`.
- It searches for BagIt data through `search_bag_it_file()`.
- It returns one of several shapes depending on the input: a single composer, a sequence of composers, a BagIt converter, or failure values.

#### Interaction With Converters and Composers

`TransformerModel` creates converters first, then composers.

Examples:

- `ms2composer()` creates `MSConverter` and then wraps it in `MSComposer`.
- `cdf2cvp()` writes the uploaded bytes to a temporary `.cdf` file, creates `CdfBaseConverter`, then `CdfMSConverter`, then `MSComposer`.
- `jcamp2cvp()` writes the uploaded text to a temporary file, creates `JcampBaseConverter`, then branches on `jbcv.typ`.
- Bruker ZIP conversion produces NMR-like converter data, then creates `JcampCurveConverter` and `CurveComposer`.

New callers read a `Conversion` from `convert()`. The older methods keep
their shapes for the tests that read them: `to_composer()` gives
`(composer, invalid_molfile)` with the composer `False`, a list (processed
Bruker), or the `BagItModel`; `to_converter()` likewise.

The code currently assumes `self.params['ext']` exists in `convert()`. Some helpers can return `params=False` when no form parameters are present. If extending call paths, validate how `params` is constructed before invoking these methods.

### `InferencerModel`

File: `chem_spectra/model/inferencer.py`

`InferencerModel` orchestrates prediction workflows.

It supports:

- NMR prediction through `predict_nmr()`
- NMR simulation through `simulate_nmr()`
- IR prediction through `predict_ir()`
- MS prediction through `predict_ms()`

#### External Calls

NMR prediction calls:

- `current_app.config.get('URL_NSHIFTDB')`
- via `requests.post(...)`
- with `Content-Type: application/json`
- with `verify=False`

The NMR request body is built by `__build_data()` and includes:

- an `inputs` list with spectrum type and shifts;
- `moltxt` from `MoleculeModel`.

Supported NMR layouts in `__predict_nmr()` are:

- `1H`
- `13C`
- `19F`

IR prediction calls:

- `current_app.config.get('URL_DEEPIR')`
- via `requests.post(...)`
- with file data produced by `np.savez(...)`
- with functional groups from `MoleculeModel.fgs()`

Before calling DeepIR, IR data is standardized through `InfraredLib` in `chem_spectra/lib/data_pipeline/infrared.py`.

MS prediction uses local peak data from:

- `self.tm.prism_peaks()`
- `self.tm.core.thres`

The `tm` object is expected to be a mass spectrum composer created before calling `InferencerModel.predict_ms()`.

#### Error Handling

Every prediction route answers HTTP 200, and a failure comes back as an outline with a code and a reason. The ELN keeps only a 200. The HTTP status is set in one place, `_respond()` in `inference_api.py`.

- **`422`, nothing to ask about:** no or unreadable molfile; peaks that are missing or not a list of objects with a numeric `x`; a `shift` that is not an object; no spectrum, an unreadable one, or (MS) one that is not a mass spectrum; an NMR layout other than 1H, 13C, 19F. Checked before anything is sent.
- **`503`:** the predictor's URL is unset (`PredictorNotConfigured`), `requests.ConnectionError`, or msconvert unavailable (`MSConverterUnavailable`) while converting the upload.
- **`504`:** `requests.Timeout`, after `PREDICT_TIMEOUT` seconds (default 120). Every outbound call has the timeout.
- **`502`:** an error status, an answer that is not JSON (IR), or one without the expected fields, including IR groups that `ArtistLib.draw_ir` could not draw. `text` quotes the answer. A predictor that sends its own `outline` keeps its code and reason (`_unreadable_answer()`).
- **`400`, kept from before:** an NMR answer that is not JSON (the editor's "Peak & Element count mismatch"), and an IR spectrum that cannot be read (`UnconvertibleSpectrum`, `UnparsableJcampData`, `TypeError`).

MS prediction handles `TypeError` with `400`.

`simulate_nmr()` catches broad exceptions, logs them, and returns an empty list. That includes an unset `URL_NSHIFTDB`.

`docs/api-reference.md` has the code table, with what the editor shows for each code.

#### Runtime Flow Reference

For step-by-step NMR, IR, and MS execution paths, see `docs/core-flows.md`.

This architecture document keeps the structural boundary clear:

- controllers collect request input;
- `MoleculeModel` prepares molecule-derived data;
- `InferencerModel` coordinates prediction workflows;
- external services or composers provide prediction results.

### `MoleculeModel`

File: `chem_spectra/model/molecule.py`

`MoleculeModel` wraps RDKit molecule handling.

#### Responsibilities

It is responsible for:

- reading molfile content from either a string or a `FileContainer`;
- creating a RDKit molecule via `Chem.MolFromMolFile()`;
- generating canonical SMILES with `Chem.MolToSmiles()`;
- computing exact molecular weight with `Descriptors.ExactMolWt()`;
- generating molecule SVG with `Draw.MolDraw2DSVG`;
- adding hydrogens and 2D coordinates for `1H` layout when `decorate=True`;
- identifying functional groups through `chem_spectra/lib/chem/ifg.py`.

#### RDKit Usage

RDKit is used directly in this model:

- `Chem.MolFromMolFile()`
- `Chem.MolToSmiles()`
- `Chem.AddHs()`
- `AllChem.Compute2DCoords()`
- `Chem.MolToMolBlock()`
- `Descriptors.ExactMolWt()`
- `Draw.MolDraw2DSVG()`
- `Chem.MolFromSmarts()`
- `Chem.MolToSmarts()`

#### Limitations

The class assumes that RDKit can parse the molfile content. When `self.mol` is false or invalid, methods such as `Chem.MolToSmiles(self.mol, ...)` fail.

`__set_mol()` contains `tf.close` without calling it as `tf.close()`. This is a maintenance risk around temporary file cleanup.

Behavior for every invalid molfile scenario is not fully normalized in `MoleculeModel`. Some invalid molfile handling is performed indirectly in `decorate_sim_property()` in `chem_spectra/model/concern/property.py`.

## 4. Internal Boundaries and Data Handoffs

### Request to Response Handoffs

The diagram below shows the main component handoffs for conversion requests. For step-by-step runtime paths and debugging checkpoints, see `docs/core-flows.md`.

<div align="center" style="overflow-x: auto;">
  <img src="./diagrams/generated/internal-conversion-flow.svg" alt="Internal Conversion Flow" width="100%" style="width: 100%; min-width: 1000px; max-height: 840px; height: auto; object-fit: contain;">
</div>

<br />

Architectural ownership:

- controllers own request extraction and response formatting;
- `FileContainer` owns uploaded file wrapping;
- `extract_params()` owns form parameter extraction;
- `TransformerModel` owns conversion route selection;
- converters own input parsing and normalization;
- composers own output generation;
- ZIP helpers own response packaging.

### Parameter Flow

`extract_params()` centralizes many frontend-controlled form fields, including:

- `scan`
- `thres`
- `mass`
- `ext`
- `predict`
- `integration`
- `multiplicity`
- `simulatenmr`
- `wave_length`
- `axes_units`
- `cyclic_volta`
- `jcamp_idx`
- `list_file_names[]`
- `data_type_mapping`
- `detector`
- `dsc_meta_data`

Downstream converters and composers depend on these fields after normalization by `parse_params()` in `chem_spectra/lib/converter/share.py`.

For runtime failure modes around `params=False`, `params['ext']`, and malformed JSON-like fields, see `docs/core-flows.md`.

When adding a new parameter:

- add extraction in `extract_params()`;
- normalize it in `parse_params()` if it is used by converters or composers;
- add tests for at least one endpoint that passes the parameter.

### How a Technique Is Classified

Almost every rendering decision in the non-MS pipeline derives from one
value: `typ`, the technique the file represents. Nothing else in the backend
has this much reach, and until recently nothing documented it.

The chain is:

```
##DATA TYPE=  ->  data_type.json  ->  typ  ->  SpectrumTechnique  ->  rendering
```

1. `JcampBaseConverter` reads the file block by block, through
   `read_jcamp()` in `converter/jcamp/reader.py` over nmrglue's
   `read_blocks()`; every block's `##DATA TYPE=` lands in `self.datatypes`,
   uppercased, in the order the blocks appear.
2. `__set_datatype()` walks those datatypes **in the file's own order** and
   returns the first that appears in `data_type.json`.
3. `__typ()` maps that back onto the mapping's key, which is `typ`.
4. `__select_target()` independently picks the **first recognised** block as
   `self.target`, the one whose numbers are read. With nothing recognised it
   takes the first block that holds data and is not a peak table or an
   interferogram, and otherwise none.
5. `typ` selects one `SpectrumTechnique` descriptor from
   `SPECTRUM_TECHNIQUES` in `converter/jcamp/techniques.py`, which is what
   consumers read to decide axis labels, x-orientation, peak threshold,
   integration and multiplicity. An unrecognised datatype gets
   `UNKNOWN_TECHNIQUE`.

**Add a technique by adding a `data_type.json` entry and a
`SPECTRUM_TECHNIQUES` entry — not by adding a branch.** A parity test fails
if either exists without the other. Do not derive new behaviour from `typ`
directly; read the descriptor.

**Every converter a composer is given carries a descriptor.** Those not fed
by `data_type.json` set it themselves: Bruker FID and NMRium the NMR entry,
the MS converters the MS entry. `BaseComposer._technique()` reads
`core.technique` and nothing else; a core without one is drawn as the
generic curve. `tests/lib/converter/test_every_core_carries_a_descriptor.py`
makes each new `*Converter` class either show its descriptor or say why it
never reaches a composer.

Three properties of this chain are load-bearing and easy to break:

**File order decides, not mapping order.** Steps 2 and 4 both take the
*first recognised* datatype in the file. They used to disagree — one took
the first matching mapping key, the other the last matching mapping value —
so a file could be classified from one block and have its data read from
another. The order of keys in `data_type.json` is an accident of when
entries were appended and must not be treated as precedence.

**Auxiliary blocks are deliberately absent from the mapping.** A JCAMP file
routinely carries a primary block plus auxiliary ones — `NMR FID`,
`PEAK ASSIGNMENTS`, `NMR PEAK TABLE`, `NMRPEAKTABLE`,
`NMR PEAK ASSIGNMENTS`, and from `chemotion-converter-app` also
`NMP PEAK ASSIGNMENTS`, `INFRARED PEAK TABLE` and `INFRARED INTERFEROGRAM`.
Because step 4 stops at the first *recognised* block, adding any of these to
`data_type.json` would make every affected file read the auxiliary block
instead of its spectrum. `test_auxiliary_blocks_stay_unmapped` enforces this.

**Two kinds of file are refused while reading**, with `422` and the reason
(`UnconvertibleSpectrum`):

- a multi-dimensional dataset such as 2D NMR, by
  `refuse_if_multi_dimensional()`, from the header text alone, before the
  file is parsed: `##NUM DIM=` above 1, or failing that a `##DATA TYPE=`
  that says `2D` or `nD`;
- a block whose parsed data does not have the `##NPOINTS` it declares, by
  `refuse_if_point_count_disagrees()` in `jcamp/data_parse.py`. This is how a
  file written with decimal commas shows up: the comma is JCAMP-DX's
  delimiter, so each decimal splits in two and the count no longer matches.

**An unrecognised datatype is not an error.** `typ` becomes `''`, a warning
naming the datatype is logged, and the file is processed as a generic curve
rather than being rejected or — as it once was — silently treated as NMR.
Callers can supply their own mapping through the `data_type_mapping` form
field, which **replaces** the built-in file rather than extending it.

`data_type.json` is served verbatim to the frontend by
`spectra_layout_api.load_data_types()`, so any key added to that document
becomes part of the API payload. Notes about the mapping belong in code, not
in the JSON. `data_type.json.example` seeds a fresh install when the live
file is missing and must stay identical to it.

### Converter and Composer Interaction

Converters are input-oriented. They answer: "What data is in this file?"

Composers are output-oriented. They answer: "How should this normalized data be written or rendered?"

Examples:

- `JcampBaseConverter` reads JCAMP and classifies the spectrum.
- `JcampCurveConverter` converts non-MS JCAMP data into the shape expected by `CurveComposer`.
- `JcampMSConverter` converts MS JCAMP data into the shape expected by `MSComposer`.
- `MSConverter` reads or prepares mass spectrometry data from RAW, mzML, or mzXML.
- `CurveComposer` writes JCAMP-like output, renders PNG images, and can produce CSV data for supported non-MS workflows.
- `MSComposer` writes mass-spectrum JCAMP output, renders MS images, and exposes `prism_peaks()`.

### Temporary Files

Temporary files are used because several parsing and rendering libraries operate on file paths or file-like objects.

Relevant helpers:

- `FileContainer.temp_file()` in `chem_spectra/controller/helper/file_container.py`
- `store_str_in_tmp()` in `chem_spectra/lib/shared/buffer.py`
- `store_byte_in_tmp()` in `chem_spectra/lib/shared/buffer.py`

Common temporary-file patterns:

- Uploaded bytes are written to a temporary file before CDF parsing.
- JCAMP text is written to a temporary file before `nmrglue` parsing.
- ZIP files are written to a temporary file before extraction.
- Generated JCAMP, PNG, and CSV outputs are returned as temporary files.
- ZIP responses are built in memory with `io.BytesIO`.

ZIP handling:

- `FileContainer` refuses an archive over `MAX_ZIP_SIZE` or `MAX_ZIP_MEMBERS` with `UnconvertibleSpectrum` (422 and the sizes), before anything is extracted.
- `TransformerModel.zip2cvp()` extracts ZIP content into `TemporaryDirectory`.
- `to_zip_response()` and `to_zip_bag_it_response()` package generated temporary files into ZIP responses.

Be careful to close generated temporary files after packaging. The ZIP helpers close some temporary files, but not every return path has identical cleanup behavior.

## 5. File Structure Explained

### `chem_spectra/controller/`

Contains Flask blueprints and HTTP helpers.

Use this directory when:

- adding or modifying API endpoints;
- changing request/response contracts;
- changing upload parsing;
- changing ZIP response behavior;
- adding endpoint tests.

Do not place spectral parsing or rendering logic here.

### `chem_spectra/model/`

Contains application orchestration classes.

Use this directory when:

- changing which pipeline handles a file type;
- changing prediction workflows;
- changing molecule-level behavior;
- coordinating multiple lower-level libraries.

Do not place Flask response formatting here.

### `chem_spectra/lib/`

Contains the lower-level domain implementation.

Use this directory when:

- changing format parsing;
- changing generated JCAMP output;
- changing image rendering;
- changing chemistry helpers;
- changing shared calculations or buffers.

### `chem_spectra/lib/converter/`

Contains format-specific readers and normalizers.

Important areas:

- `jcamp/` for JCAMP parsing and classification.
- `fid/` for Bruker FID handling.
- `cdf/` for CDF mass spectrum input.
- `bagit/` for BagIt archives.
- `nmrium/` for NMRium JSON conversion.
- `ms.py` for RAW, mzML, and mzXML mass spectrum workflows.
- `datatable.py` for JCAMP-style data table encoding.
- `share.py` for parameter normalization and shared converter helpers.

Modify this layer when the input data format changes.

### `chem_spectra/lib/composer/`

Contains output-generation logic.

Important files:

- `base.py` for common JCAMP output sections, metadata, peak tables, integration, and multiplicity support.
- `curve.py` for every non-MS technique.
- `ms.py` for mass spectrum output and peak extraction.

Modify this layer when generated output changes.

## 6. External Dependencies

### `msconvert`

Used in: `chem_spectra/lib/converter/msconvert.py`

`MSConverter` depends on an external msconvert service for RAW mass spectrometry conversion. It reaches it two ways, with the same command:

- **Locally** (`just msconvert`), `docker exec` really runs in a ProteoWizard container named `msconvert_docker`, with `./chem_spectra/tmp` mounted as `/data`.
- **In the container images** -- production's bakery-built `ptrxyz/chemotion:spectra` (deployed with ChemOrc) and the developer `Dockerfile.p2d` -- `/bin/docker` is a shim that POSTs the command to the `msconvert` sidecar (`MSC_HOST`, `MSC_PORT=4000`). Both containers mount the shared `spectra` volume at `/shared`, which each links to its own working path.

The command is built in `__build_cmd_msconvert()` and uses:

- `docker`
- `exec`
- `msconvert_docker`
- `wine`
- `msconvert`
- files under `/data/{hash}/...`

The local temporary path is `./chem_spectra/tmp`.

Operational requirements:

- `chem_spectra/tmp` must exist and be mounted into the container as `/data`.
- Locally, a running container named `msconvert_docker` is expected; in the container images, the `msconvert` service.
- RAW conversion runs with `subprocess.run(..., timeout=SIDECAR_TIMEOUT)`,
  currently 30s. It must stay above the ceiling the sidecar imposes on itself
  (`mscrunner.py` runs msconvert under `timeout=10`), or the sidecar's own
  reply is cut off before it arrives.
- The result of that call is checked: a non-zero exit raises
  `MSConversionFailed`. The `/bin/docker` shim exits non-zero when it cannot
  reach the service, so this is what catches an absent sidecar.
- After the sidecar answers, the `.mzML` is waited for up to `MZML_WAIT`
  (120s). In this topology it should already exist; the wait is for the
  `docker exec -d` setup in `INSTALL.md`, where the command genuinely detaches.
  mzML and mzXML uploads are not waited for at all — nothing converts them.
- ProteoWizard is **4.0** (`4.0.26299-fb75aff`), pinned by tag and digest in
  CI and in `just msconvert`. Earlier 4.0 builds do not run on Ubuntu 26.04:
  Wine dies at startup there, refused by Docker's default seccomp profile. The command is an argv list, so no shell strips
  quotes on the way: the `--filter` values must not carry literal quotes.
  3.0 stripped them itself; 4.0 rejects `"peakPicking` as an unknown filter,
  exits 1 and writes nothing, which the app sees only as "no mzML appeared".
  `tests/lib/converter/test_msconvert_command.py` pins the argv.

`Dockerfile.p2d` references `fake-docker.py` as part of the P2D image setup.

### NMRShiftDB

Used in: `chem_spectra/model/inferencer.py`

Configuration key:

- `URL_NSHIFTDB`

Used by:

- `InferencerModel.__predict_nmr()`
- `InferencerModel.simulate_nmr()`
- `decorate_sim_property()` indirectly when simulation is enabled

The code posts JSON data and disables TLS verification with `verify=False`.

Supported layouts in code:

- `1H`
- `13C`
- `19F`

Every call has a timeout, `PREDICT_TIMEOUT` (default 120 s). Failures come back as an outline, never as an exception: `503` when `URL_NSHIFTDB` is unset or the service cannot be reached, `504` on a timeout, `502` for an error status or an answer without `result[0].shifts`, and `400`, the editor's "Peak & Element count mismatch", when the answer is not JSON, as before. A layout outside the three above is refused with `422` before anything is sent. `docs/api-reference.md` has the table.

### DeepIR

Used in: `chem_spectra/model/inferencer.py`

Configuration key:

- `URL_DEEPIR`

Used by:

- `InferencerModel.__predict_ir()`

Input preparation:

- `InfraredLib` standardizes the spectrum.
- `MoleculeModel.fgs()` provides functional groups.
- NumPy writes standardized data into an in-memory `.npz` payload.

The call has the same `PREDICT_TIMEOUT`. Failures come back as an outline: `503` when `URL_DEEPIR` is unset or the service cannot be reached (production leaves it unset), `504` on a timeout, `502` for an error status, a body that is not JSON, or one without `output.result[0].fgs`, and `400` when the spectrum cannot be read.

### nmrglue

Used in:

- `chem_spectra/lib/converter/jcamp/base.py`
- `chem_spectra/lib/converter/fid/base.py`
- `chem_spectra/lib/converter/fid/bruker.py`
- `chem_spectra/lib/converter/nmrium/base.py`

`nmrglue` is a Python dependency used by converter code to read JCAMP, Bruker FID, and NMRium-related data. It is not an external runtime service, but it is part of the parsing boundary between uploaded scientific files and normalized converter data.

It is installed from ComPlat's `chemotion-main` build of nmrglue (upstream plus the changes proposed upstream), pinned by commit in `pyproject.toml` and `uv.lock`. Pin only commits that carry a `chemotion-main/<sha7>` tag: the branch is rebuilt and force-pushed. JCAMP is read through `read_blocks()`, one dict per block; selecting and merging blocks is this app's job, in `converter/jcamp/reader.py`, not nmrglue's.

## 7. Design Decisions and Constraints

### Naming: `Technique` is the whole set, `Curve` is the pair that excludes MS

Two families of name sit close together and the difference between them is
load-bearing. Mass spectrometry is a technique, but it does not go through the
general converter and composer.

**`Technique` names the descriptor registry, which covers every technique,
mass spectrometry included.** `SpectrumTechnique`, `SPECTRUM_TECHNIQUES`,
`technique_for`, `BaseComposer._technique()`, and
`chem_spectra/lib/converter/jcamp/techniques.py`. MS has an entry there like
everything else, so these names mean what they say.

**`Curve` names the converter and composer pair that handles every technique
*except* mass spectrometry.** `JcampCurveConverter` and
`CurveComposer`, in `converter/jcamp/curve.py` and
`composer/curve.py`. The converter's concerns sit in mixins beside it:
units and transmittance (`jcamp/units.py`), peaks (`jcamp/peaks.py`), and
integrals, multiplets and CV pairs from the file (`jcamp/file_tables.py`). MS keeps `JcampMSConverter` and `MSComposer`.

The exclusion is permanent, not pending. PR #297 measured the overlap between
the two composers before deciding: 2 of 27 shared base methods, and `tf_img`
21 lines against 296. Unifying them would have meant one class with two
unrelated bodies.

"Curve" is the word the code already uses for this set — `technique_for` logs
an unrecognised `##DATA TYPE=` as *"processing it as a generic curve"* — and a
mass spectrum is drawn as sticks rather than a curve.

**When adding a technique**, the registry is almost always the only place to
touch. Reach for a `Curve` name only when the change is about the non-MS
pipeline specifically, and check whether `MSComposer` needs the same change.


### Modular Flask Monolith

The codebase is structured as a single Flask application with internal modules rather than separate services.

This keeps endpoint registration and deployment simple, but it means shared workflows such as `TransformerModel` and `CurveComposer` have a broad impact. Test changes in these areas across multiple endpoint families.

### Request-Scoped Processing

The service treats uploaded files as the source of truth for each request and returns generated artifacts directly.

Chemotion ELN handles persistence externally by storing generated results as attachments.

### Stateless Request-Oriented Design

The backend is mostly stateless at the application level:

- inputs arrive as request uploads;
- temporary files are created for processing;
- outputs are returned immediately to the caller.

Important exception:

- logs are written to `LOGS_FILE` or `./instance/logging.log`;
- `chem_spectra/tmp` is used by MS conversion workflows;
- generated temporary files exist during request processing.

### Reliance on External Services

Prediction and RAW conversion depend on services outside the Flask process:

- `URL_NSHIFTDB` for NMR prediction;
- `URL_DEEPIR` for IR prediction;
- msconvert (`msconvert_docker` locally, the `msconvert` sidecar in the container images) for RAW conversion.

When modifying related code, consider:

- timeout behavior;
- unavailable services;
- missing configuration;
- whether tests mock external calls;
- whether local development has the required containers running.

### State and Access

The app is meant to be a stateless endpoint that several ELNs may share. A request carries everything it needs, files and form parameters, the data-type mapping included. Nothing is kept for the next request: no session, no signed cookie, and therefore no `SECRET_KEY`.

One thing still outlives a request, deliberately: the per-request msconvert working directory on the shared volume, which `MSConverter` removes in a `finally`.

Images carry no state between requests. Each is drawn on a matplotlib `Figure` of its own, in a style applied only while it is drawn (`lib/shared/figure.py`); nothing in the app uses pyplot's process-global figure or sets `rcParams`.

The app does no access control of its own. The old IP allow-list was never enforced and has been removed. Restricting who may call it belongs at the proxy, or in per-ELN API keys if a shared deployment needs them.

What a single request may cost is bounded in the app: the request body by `MAX_CONTENT_LENGTH` (default 200 MB), each form field by Flask's `MAX_FORM_MEMORY_SIZE`, and an uploaded archive by `MAX_ZIP_SIZE` (uncompressed MB, default 200) and `MAX_ZIP_MEMBERS` (default 1000), checked from the archive's directory before anything is extracted (`refuse_if_archive_too_large()` in `controller/helper/file_container.py`). Each is refused with `422` and the sizes; on the prediction routes, as an outline. How many requests arrive is not bounded here: a shared or public deployment sets that, and a body-size limit, at its proxy.

### File-Based Workflows

The architecture is strongly file-based because the supported scientific libraries and formats often expect files or file-like objects.

Practical constraints:

- File extensions influence routing.
- Some request parameters override extension-based decisions.
- ZIP archives can contain multiple logical spectra.
- Generated files are often temporary files with meaningful suffixes.
- ZIP responses are built from temporary files.

When adding a feature, decide whether the change belongs to:

- request handling in `controller`;
- workflow selection in `model`;
- input parsing in `lib/converter`;
- output generation in `lib/composer`.

This boundary is the most important guideline for avoiding regressions in core flows.

