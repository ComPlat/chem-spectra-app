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


def to_zip_response(src_tmp_arr, filename=False, src_idx=-1):
    tmp_arr = [el for el in src_tmp_arr if el]
    memory = io.BytesIO()
    with zipfile.ZipFile(memory, 'w') as zf:
        for idx, tmp in enumerate(tmp_arr):
            abs_path = tmp.name
            is_src = idx == src_idx
            fname = get_fname(abs_path, filename, is_src).replace(' ', '_')
            zf.write(abs_path, fname)
    memory.seek(0)
    for tmp in tmp_arr:
        tmp.close()
    return memory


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
