"""The members of a BagIt archive (or a flat zip of JCAMP files), read.

This is the reading half of an archive upload: which files are spectra,
each one's base converter, whether together they are one LC/MS run, and
whether the request can be honoured for them. Building composers and
images from the members is the model's job (model/bagit.py).
"""

import os
from dataclasses import dataclass

from chem_spectra.lib.converter.jcamp.base import (
    JcampBaseConverter, header_records, read_header,
)
from chem_spectra.lib.converter.share import (
    UnconvertibleSpectrum, is_jcamp_filename,
)

# ##DATA TYPE spellings only an LC/MS run carries: its total ion chromatogram,
# or the LC/MS label ChemSpectra writes on the peak file it generates. Matched
# on the file's own text rather than on the mapped typ, because a request's
# data_type_mapping replaces the built-in mapping and need not list them.
LCMS_MARKER_DATATYPES = frozenset((
    'LC/MS', 'LCMS', 'LC-MS', 'MASS TIC',
    'TOTAL ION CHROMATOGRAM', 'TOTAL ION CHROMATOGRAPHY',
))
MASS_SPECTRUM_DATATYPES = frozenset(('MASS SPECTRUM', 'CONTINUOUS MASS SPECTRUM'))
HPLC_UVVIS_DATATYPES = frozenset(('HPLC UV/VIS SPECTRUM', 'HPLC UV-VIS'))
UVVIS_DATATYPES = frozenset(('UV/VIS SPECTRUM', 'UV-VIS', 'ULTRAVIOLET SPECTRUM'))


def _is_lcms_marker(cv):
    return cv.typ == 'LC/MS' or bool(set(cv.datatypes) & LCMS_MARKER_DATATYPES)


def _is_mass_spectrum(cv):
    return cv.typ == 'MS' or bool(set(cv.datatypes) & MASS_SPECTRUM_DATATYPES)


def _is_paged_ntuples(path):
    """Whether the block is an NTUPLES table read page by page.

    From the header text (#314's reader), since the base converter's
    dataclass only knows XYPOINTS and XYDATA.
    """
    records = list(header_records(read_header(path)))
    return (any(label == 'DATACLASS' and 'NTUPLES' in value.upper()
                for label, value in records)
            and any(label == 'PAGE' for label, _ in records))


def _is_lc_uv(cv, path):
    """Whether the member is a UV/VIS chromatogram, the LC half of a run.

    An HPLC UV/VIS block under either spelling, or a UV/VIS block that comes
    as wavelength pages. The converter's DATA TYPE is a profile dropdown, so
    the same LC-UV run can be labelled UV-VIS; its pages are what tells it
    from a spectrum, and only the LC/MS composer reads them.
    """
    datatypes = set(cv.datatypes)
    if cv.typ == 'HPLC UVVIS' or datatypes & HPLC_UVVIS_DATATYPES:
        return True
    is_uvvis = cv.typ == 'UVVIS' or bool(datatypes & UVVIS_DATATYPES)
    return is_uvvis and _is_paged_ntuples(path)


def _has_lcms_evidence(detected):
    """Whether the archive members together make an LC/MS run.

    A member is LC/MS outright (a TIC, or a re-uploaded LC/MS peak file), or
    is a UV/VIS chromatogram, or mass spectra come with a UV/VIS spectrum. A
    plain UV/VIS spectrum alone is not enough. `detected` maps each member's
    path to its base converter.
    """
    if any(_is_lcms_marker(cv) or _is_lc_uv(cv, path)
           for path, cv in detected.items()):
        return True
    converters = detected.values()
    has_ms = any(_is_mass_spectrum(cv) for cv in converters)
    return has_ms and any(cv.typ == 'UVVIS' for cv in converters)


@dataclass
class Member:
    """One JCAMP member: its name, path, the stem that names its outputs,
    its base converter, and whether it belongs to the archive's LC/MS run."""
    file_name: str
    path: str
    stem: str
    base: JcampBaseConverter
    lcms: bool


def read_members(target_dir, raw_params, params):  # noqa: C901
    """The archive's JCAMP members in name order, or None when it has none.

    Raises UnconvertibleSpectrum, before any member is converted, when a
    member refuses (a 2D file) or the request cannot be honoured for the
    archive (a transmittance request on an LC/MS run).
    """
    list_file_names = []
    data_dir_path = os.path.join(target_dir, 'data')
    flat_layout = not os.path.isdir(data_dir_path)
    if flat_layout:
        data_dir_path = target_dir
    for (_dirpath, _dirnames, filenames) in os.walk(data_dir_path):
        filenames.sort()
        list_file_names.extend(filenames)
        break
    if flat_layout:
        list_file_names = [n for n in list_file_names if is_jcamp_filename(n)]
    if (len(list_file_names) == 0):
        return None

    # Every member is read once here and kept for the second pass, so
    # the archive is judged as a whole before anything is grouped.
    detected = {}
    for file_name in list_file_names:
        if not is_jcamp_filename(file_name):
            continue
        jcamp_path = os.path.join(data_dir_path, file_name)
        try:
            detected[jcamp_path] = JcampBaseConverter(
                jcamp_path, raw_params)
        except UnconvertibleSpectrum:
            # A member the converter refuses (a 2D file, say) refuses the
            # archive whole, here, before any member is converted or drawn.
            raise
        except Exception:
            pass
    has_lcms_context = _has_lcms_evidence(detected)
    if has_lcms_context and params.get('transmittance'):
        # The LC/MS composer has no conversion, and these members are
        # read as one LC/MS dataset rather than as separate spectra, so
        # the instruction cannot be honoured here -- not even for a
        # UV/VIS member that converts perfectly well on its own. Said
        # rather than dropped: the archive came back 200 and unconverted,
        # which is indistinguishable from a conversion that happened.
        #
        # Here, as soon as the members have been read, before any is
        # converted or rendered for nothing. Every kind of evidence above is
        # a member classified into the LC/MS group below, so the context and
        # a non-empty group are the same thing.
        raise UnconvertibleSpectrum(
            'this archive is read as one LC/MS dataset, which has no '
            'transmittance conversion; convert the absorbance members '
            'on their own instead'
        )

    members = []
    for file_name in list_file_names:
        if not is_jcamp_filename(file_name):
            continue
        jcamp_path = os.path.join(data_dir_path, file_name)
        stem = os.path.splitext(file_name)[0].replace('.', '_')
        base_cv = detected.get(jcamp_path) or JcampBaseConverter(
            jcamp_path, raw_params)
        # BagIt / flat LCMS zips: keep all chromatogram and MS traces in one
        # LCMSConverterAppComposer (incl. MASS SPECTRUM), not JcampMSConverter (jcamp/ms.py).
        # Only an archive that is an LC/MS run: a UV/VIS spectrum on its
        # own (the converter ships every table as a BagIt) is a UV/VIS
        # spectrum, as it is when it arrives as a single file.
        # Also by the file's own DATA TYPE: a mass spectrum or chromatogram
        # the request's mapping does not name gets typ '' and would
        # otherwise go to the technique converter, which cannot read it.
        is_lcms_candidate = has_lcms_context and (
            base_cv.typ in ('HPLC UVVIS', 'UVVIS')
            or _is_lcms_marker(base_cv)
            or _is_mass_spectrum(base_cv)
            or _is_lc_uv(base_cv, jcamp_path))
        members.append(Member(
            file_name, jcamp_path, stem, base_cv, is_lcms_candidate))
    return members
