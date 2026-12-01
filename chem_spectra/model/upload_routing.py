"""Where an uploaded zip's spectra are: which kind of upload it is, read
from the unpacked directory.

A zip is a Bruker experiment (an `fid`, perhaps with processed `pdata`), a
BagIt archive (a `bagit.txt`), or a folder of JCAMP files. These look, and
refuse the uploads that cannot be read as one of them, before anything is
converted. TransformerModel.zip2cvp routes by what they find.
"""

import os

from chem_spectra.lib.converter.share import UnconvertibleSpectrum, is_jcamp_filename


def find_dir(path, name):
    for root, _, files in os.walk(path):
        if name in files:
            return os.path.join(root)
    return False


def refuse_if_bruker_multi_dimensional(td):
    """Refuse an upload whose Bruker experiment is two- or more-dimensional.

    Bruker writes a multi-dimensional experiment's data to `ser` and a 1D
    one's to `fid`. A 2D experiment can carry a 1D one inside it, e.g. a DOSY
    with its reference proton spectrum in a subdirectory (#250), and the
    `fid` search found that one and converted it, as though the upload were
    1D. So refuse when the `fid` that would be converted lies inside an
    experiment with a `ser`, or when there is a `ser` and no `fid` at all.
    A 1D experiment that merely sits beside a 2D one is still converted.
    """
    top = os.path.realpath(td)
    ser_dirs = sorted(
        os.path.realpath(root) for root, _, files in os.walk(td)
        if 'ser' in files
    )
    if not ser_dirs:
        return
    fid_dir = find_dir(td, 'fid')
    if fid_dir:
        enclosing = None
        d = os.path.realpath(fid_dir)
        while d.startswith(top):
            if d in ser_dirs:
                enclosing = d
                break
            if d == top:
                break
            d = os.path.dirname(d)
        if enclosing is None:
            return
    else:
        enclosing = ser_dirs[0]
    files = os.listdir(enclosing)
    dimensions = 1 + sum(
        f'acqu{n}s' in files for n in range(2, 9))
    where = os.path.relpath(enclosing, top)
    prefix = '' if where == '.' else f'{where}: '
    raise UnconvertibleSpectrum(
        prefix + f'this is a {max(dimensions, 2)}D NMR experiment. ChemSpectra reads '
        'one-dimensional spectra only; open it in NMRium '
        'instead')


def search_brucker_binary(td):
    try:
        has_processed_files = search_processed_file(td)
        target_dir = find_dir(td, 'fid')
        if target_dir:
            return target_dir, has_processed_files
        return False, has_processed_files
    except Exception:  # noqa: E722
        return False, False

def search_processed_file(td):
    try:
        pdata_dir = find_and_get_dir(td, 'pdata')
        for _root, dirs, _ in os.walk(pdata_dir):
            return (len(dirs) > 0)
    except (OSError, TypeError):
        return False

def find_and_get_dir(path, name):
    for root, dirs, _ in os.walk(path):
        if name in dirs:
            return os.path.join(root, name)
    return False

def find_dirs(path, name):
    """Every directory under `path` holding a file called `name`, sorted.

    `find_dir` returns the first and stops, which is right when looking for
    the one `fid` in a Bruker upload. For BagIt it silently decided which of
    several archives to process -- see `search_bag_it_file`.
    """
    found = []
    for root, _, files in os.walk(path):
        if name in files:
            found.append(root)
    return sorted(found)


def search_bag_it_file(td):
    """The single BagIt root in this upload, or False.

    Raises when there is more than one. A BagIt archive is a dataset, so two
    of them in one upload are two datasets; merging them into one attachment
    group would be wrong, and picking one -- which is what happened, whichever
    `os.walk` reached first -- silently discarded the rest. Issue #244, where
    the reporter asked for exactly this: "ELN needs to send feedback / warning
    to user, to ask them to create additional Datasets".
    """
    try:
        roots = find_dirs(td, 'bagit.txt')
    except (OSError, TypeError):
        return False
    if len(roots) > 1:
        raise UnconvertibleSpectrum(
            f'this upload contains {len(roots)} BagIt archives. Each one is a separate '
            'dataset, so they cannot be combined into a single attachment — '
            'please upload them one at a time.')
    return roots[0] if roots else False


def search_jdx_dir(td):
    try:
        def _has_jdx(path):
            try:
                return any(
                    is_jcamp_filename(name)
                    for name in os.listdir(path)
                    if os.path.isfile(os.path.join(path, name))
                )
            except OSError:
                return False

        if _has_jdx(td):
            return td
        subdirs = []
        for entry in os.listdir(td):
            sub = os.path.join(td, entry)
            if os.path.isdir(sub) and _has_jdx(sub):
                subdirs.append(sub)
        return subdirs[0] if len(subdirs) == 1 else False
    except OSError:
        return False
    return False
