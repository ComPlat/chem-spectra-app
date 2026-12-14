"""How the routes answer: a zip of the files a conversion produced."""

import collections.abc
import io
import zipfile
import os.path as os_path
from os.path import basename


def get_fname(abs_path, filename, is_src):
    if not filename:
        return basename(abs_path)

    ext = abs_path.split('.')[-1]
    header = 'orig_' if is_src else ''

    return f'{header}{filename}.{ext}'


def to_zip_response(src_tmp_arr, filename=False, src_idx=-1, names=None):
    """The files in a zip. Each entry is named `names[i]` when given (the
    extension added), else after `filename`, else after its temporary file."""
    pairs = [(el, names[i] if names else None)
             for i, el in enumerate(src_tmp_arr) if el]
    tmp_arr = [el for el, _ in pairs]
    memory = io.BytesIO()
    with zipfile.ZipFile(memory, 'w') as zf:
        for idx, (tmp, name) in enumerate(pairs):
            abs_path = tmp.name
            is_src = idx == src_idx
            fname = get_fname(abs_path, name or filename, is_src).replace(' ', '_')
            zf.write(abs_path, fname)
    memory.seek(0)
    for tmp in tmp_arr:
        tmp.close()
    return memory


def processed_entry_names(fname, count):
    """Entry stems for an upload that answers several spectra (a processed
    Bruker upload): `<base>_processed_<i>`, where `<base>` is the upload's
    name up to its first dot. The ELN names each such attachment after its
    entry, and falls back to exactly this when an entry name says nothing."""
    base = str(fname or 'spectrum').replace('\\', '/').split('/')[-1].split('.')[0]
    return [f'{base or "spectrum"}_processed_{i}' for i in range(count)]


def zip_base_stem_from_fname(fname):
    """Stem of the uploaded file name (e.g. ``LCMS_OpenLab.zip`` → ``LCMS_OpenLab``)."""
    if not fname:
        return 'spectrum'
    s = str(fname).replace('\\', '/').split('/')[-1]
    parts = s.split('.')
    if len(parts) > 2 and parts[-2] in ('edit', 'peak'):
        base = '.'.join(parts[:-2])
    elif len(parts) > 1:
        base = '.'.join(parts[:-1])
    else:
        base = parts[0]
    return base.replace(' ', '_')


def to_zip_flat_bagit_response(dst_list, fname, entry_stems):
    """Build a single-level zip (no ``curve_N/`` folders) for ELN clients.

    Each spectrum row becomes files named ``{zip_base}_{entry_stem}.{ext}`` at
    the archive root. Combined preview uses ``{zip_base}_combined.{ext}``.
    """
    base = zip_base_stem_from_fname(fname)
    memory = io.BytesIO()
    used = set()
    curve_idx = 0
    with zipfile.ZipFile(memory, 'w', zipfile.ZIP_DEFLATED) as zf:
        for sub in dst_list:
            if isinstance(sub, (list, tuple)):
                stem = (
                    entry_stems[curve_idx]
                    if curve_idx < len(entry_stems)
                    else str(curve_idx)
                )
                curve_idx += 1
                sub_list = [el for el in sub if el]
                for tmp in sub_list:
                    abs_path = tmp.name
                    ext = basename(abs_path).split('.')[-1]
                    arc = f'{base}_{stem}.{ext}'.replace(' ', '_')
                    n = 0
                    while arc in used:
                        n += 1
                        arc = f'{base}_{stem}_{n}.{ext}'.replace(' ', '_')
                    used.add(arc)
                    zf.write(abs_path, arc)
                for tmp in sub_list:
                    tmp.close()
            else:
                tmp = sub
                if not tmp:
                    continue
                abs_path = tmp.name
                ext = basename(abs_path).split('.')[-1]
                arc = f'{base}_combined.{ext}'.replace(' ', '_')
                n = 0
                while arc in used:
                    n += 1
                    arc = f'{base}_combined_{n}.{ext}'.replace(' ', '_')
                used.add(arc)
                zf.write(abs_path, arc)
                tmp.close()
    memory.seek(0)
    return memory


def to_zip_bag_it_response(src_tmp_arr, filename=False, src_idx=-1):
    tmp_arr = [el for el in src_tmp_arr if el]
    memory = io.BytesIO()
    with zipfile.ZipFile(memory, 'w') as zf:
        for idx_sub, sub_arr in enumerate(tmp_arr):
            if isinstance(sub_arr, collections.abc.Sequence):
              folder_path = 'curve_' + str(idx_sub)
              tmp_sub_arr = [el for el in sub_arr if el]
              for idx, tmp in enumerate(tmp_sub_arr):
                  abs_path = tmp.name
                  is_src = idx == src_idx
                  fname = get_fname(abs_path, filename, is_src).replace(' ', '_')
                  fname = os_path.join(folder_path, fname)
                  zf.write(abs_path, fname)
              for tmp in tmp_sub_arr:
                  tmp.close()
            else:
                tmp = sub_arr
                abs_path = tmp.name
                is_src = idx == src_idx
                fname = get_fname(abs_path, filename, is_src).replace(' ', '_')
                zf.write(abs_path, fname)
    memory.seek(0)

    return memory
