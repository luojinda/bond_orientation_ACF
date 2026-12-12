# -*- coding: utf-8 -*-
"""Portable JSON data embedded in Matplotlib PNG/SVG files.

Reading and PPTX extraction require only Python 3.8+ standard library.
Saving requires a Matplotlib Figure. No pickle, no Office automation.
"""
import argparse
import datetime
import io
import json
import math
import os
from pathlib import Path
import posixpath
import struct
import tempfile
import xml.etree.ElementTree as ET
from xml.sax.saxutils import escape
import zipfile
import zlib

__all__ = ['save_plot_with_data', 'read_plot_data', 'extract_ppt_data',
           'PlotDataNotFoundError']

_KEY = b'plot_data'
_MAGIC = 'python-plot-data'
_PNG = b'\x89PNG\r\n\x1a\n'
_SVG_ID = 'python-plot-data-v1'
_MAX_JSON = 64 * 1024 * 1024


class PlotDataNotFoundError(ValueError):
    """The image has no recognized embedded plot data."""


def _normalize(value):
    """Convert scientific Python containers to portable JSON values."""
    if value is None or isinstance(value, (str, bool, int)):
        return value
    if isinstance(value, float):
        # JSON does not have a portable NaN/Inf representation.
        if not math.isfinite(value):
            raise ValueError('Non-finite numbers (NaN/Inf) are not supported. '
                             'Replace them explicitly with None before saving.')
        return value
    if isinstance(value, dict):
        if any(not isinstance(k, str) for k in value):
            raise TypeError('JSON dictionary keys must be strings.')
        return {k: _normalize(v) for k, v in value.items()}
    if isinstance(value, (tuple, list)):
        return [_normalize(v) for v in value]
    if isinstance(value, (datetime.date, datetime.datetime)):
        return value.isoformat()
    if isinstance(value, Path):
        return str(value)
    # No import of numpy or pandas is needed at read time.
    module = type(value).__module__.split('.')[0]
    if module == 'numpy':
        if hasattr(value, 'tolist'):
            return _normalize(value.tolist())
    if module == 'pandas':
        if type(value).__name__ == 'DataFrame':
            if not value.columns.is_unique:
                raise ValueError('DataFrame column names must be unique.')
            # Preserve data, column order, and original row index.
            return {'columns': _normalize(value.columns.tolist()),
                    'index': _normalize(value.index.tolist()),
                    'values': _normalize(value.to_numpy().tolist())}
        if hasattr(value, 'tolist'):
            return _normalize(value.tolist())
    raise TypeError('Unsupported data type: {}. Convert it to JSON-compatible values.'
                    .format(type(value).__name__))


def _json_bytes(value):
    raw = json.dumps(_normalize(value), ensure_ascii=True, allow_nan=False,
                     separators=(',', ':')).encode('ascii')
    if len(raw) > _MAX_JSON:
        raise ValueError('Embedded JSON exceeds the 64 MiB safety limit.')
    return raw


def _write_bytes(path, content, overwrite=True):
    """Write to a temporary file first, then atomically replace the destination."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists() and not overwrite:
        raise FileExistsError(str(path))
    temp = None
    try:
        with tempfile.NamedTemporaryFile(dir=str(path.parent), delete=False) as f:
            temp = Path(f.name)
            f.write(content)
        if not overwrite and path.exists():
            raise FileExistsError(str(path))
        os.replace(str(temp), str(path))
    finally:
        if temp is not None and temp.exists():
            temp.unlink()
    return path


def _png_chunks(raw):
    if not raw.startswith(_PNG):
        raise ValueError('Not a PNG file.')
    offset = len(_PNG)
    while offset + 12 <= len(raw):
        length = struct.unpack_from('>I', raw, offset)[0]
        end = offset + 12 + length
        if end > len(raw):
            raise ValueError('Truncated PNG chunk.')
        kind = raw[offset + 4:offset + 8]
        data = raw[offset + 8:end - 4]
        yield offset, kind, data, raw[end - 4:end]
        if kind == b'IEND':
            return
        offset = end
    raise ValueError('PNG IEND chunk not found.')


def _make_chunk(kind, data):
    return (struct.pack('>I', len(data)) + kind + data +
            struct.pack('>I', zlib.crc32(kind + data) & 0xffffffff))


def _insert_png(raw, payload):
    # Standard zTXt chunk; PNG image pixels are unchanged.
    chunk = _make_chunk(b'zTXt', _KEY + b'\0\0' + zlib.compress(payload))
    for offset, kind, _, _ in _png_chunks(raw):
        if kind == b'IDAT':
            return raw[:offset] + chunk + raw[offset:]
    raise ValueError('PNG has no image data (IDAT).')


def _decompress_limited(raw):
    decoder = zlib.decompressobj()
    result = decoder.decompress(raw, _MAX_JSON + 1)
    if len(result) > _MAX_JSON or decoder.unconsumed_tail:
        raise ValueError('Embedded JSON exceeds the 64 MiB safety limit.')
    if not decoder.eof or decoder.unused_data:
        raise ValueError('Invalid compressed plot metadata.')
    return result


def _png_payload(raw):
    for _, kind, content, crc in _png_chunks(raw):
        if kind not in (b'tEXt', b'zTXt', b'iTXt'):
            continue
        key, sep, rest = content.partition(b'\0')
        if not sep or key != _KEY:
            continue
        if struct.unpack('>I', crc)[0] != zlib.crc32(kind + content) & 0xffffffff:
            raise ValueError('Plot metadata CRC mismatch (corrupted PNG).')
        if kind == b'tEXt':
            # PNG tEXt is Latin-1; older scripts usually write ASCII JSON.
            payload = rest.decode('latin-1')
        elif kind == b'zTXt':
            if not rest or rest[0] != 0:
                raise ValueError('Unknown PNG text compression method.')
            payload = _decompress_limited(rest[1:]).decode('latin-1')
        else:
            if len(rest) < 2 or rest[0] not in (0, 1) or rest[1] != 0:
                raise ValueError('Invalid PNG international text chunk.')
            flag = rest[0]
            _, sep, tail = rest[2:].partition(b'\0')
            if not sep:
                raise ValueError('Invalid PNG language field.')
            _, sep, tail = tail.partition(b'\0')
            if not sep:
                raise ValueError('Invalid PNG translated keyword.')
            payload = (_decompress_limited(tail) if flag else tail).decode('utf-8')
        return payload
    raise PlotDataNotFoundError('PNG has no plot_data metadata.')


def _svg_payload(raw):
    root = ET.fromstring(raw)
    if root.tag.split('}')[-1] != 'svg':
        raise ValueError('Not an SVG file.')
    for element in root.iter():
        if element.tag.split('}')[-1] == 'metadata' and element.get('id') == _SVG_ID:
            return element.text or ''
    raise PlotDataNotFoundError('SVG has no recognized plot_data metadata.')


def _insert_svg(raw, payload):
    # Keep Matplotlib's vector paths, font settings, and RDF metadata unchanged.
    close = raw.rfind(b'</svg>')
    if close < 0:
        raise ValueError('SVG closing tag not found.')
    tag = ('\n<metadata id="' + _SVG_ID + '">' +
           escape(payload.decode('ascii')) + '</metadata>\n').encode('utf-8')
    return raw[:close] + tag + raw[close:]


def _figure_curves(fig):
    """Optional snapshot of Line2D artists, including plotted fit lines.

    Not a substitute for raw data: e.g. errorbar collections and scatter plots
    are not included automatically. Supply their underlying arrays as data.
    """
    result = []
    for i, ax in enumerate(fig.axes):
        lines = []
        for line in ax.get_lines():
            lines.append({'label': line.get_label(),
                          'x': line.get_xdata(orig=False),
                          'y': line.get_ydata(orig=False)})
        result.append({'axis_index': i, 'xlabel': ax.get_xlabel(),
                       'ylabel': ax.get_ylabel(), 'lines': lines})
    return result


def save_plot_with_data(fig, data, filename='plot.png', dpi=600, *,
                        fit_results=None, metadata=None, include_curves=False,
                        overwrite=True, **savefig_kwargs):
    """Save a Figure as PNG or SVG and embed a portable JSON data package.

    data: dictionary, list, NumPy array or pandas DataFrame, etc.
    fit_results/metadata: optional JSON-compatible results and parameters.
    include_curves: additionally snapshot plotted Line2D x/y arrays.
    Extra keyword arguments are passed to fig.savefig (e.g. transparent=True).
    The default bbox is the whole Figure, not a tight crop.
    Returns the saved Path. No extra files are created.
    """
    path = Path(filename)
    extension = path.suffix.lower()
    if extension not in ('.png', '.svg'):
        raise ValueError('Only .png and .svg are supported.')
    if 'format' in savefig_kwargs:
        raise TypeError('File format is determined by the filename extension.')
    if not overwrite and path.exists():
        raise FileExistsError(str(path))
    envelope = {'format': _MAGIC, 'version': 1, 'data': data}
    if fit_results is not None:
        envelope['fit_results'] = fit_results
    if metadata is not None:
        envelope['metadata'] = metadata
    if include_curves:
        envelope['curves'] = _figure_curves(fig)
    payload = _json_bytes(envelope)
    buffer = io.BytesIO()
    # metadata is our user metadata, not backend-specific savefig metadata.
    fig.savefig(buffer, format=extension[1:], dpi=dpi, **savefig_kwargs)
    raw = buffer.getvalue()
    if extension == '.png':
        raw = _insert_png(raw, payload)
    else:
        raw = _insert_svg(raw, payload)
    return _write_bytes(path, raw, overwrite=overwrite)


def _decode(raw):
    payload = _png_payload(raw) if raw.startswith(_PNG) else _svg_payload(raw)
    if len(payload) > _MAX_JSON:
        raise ValueError('Embedded JSON exceeds the 64 MiB safety limit.')
    obj = json.loads(payload)
    if isinstance(obj, dict) and obj.get('format') == _MAGIC:
        if obj.get('version') != 1 or 'data' not in obj:
            raise ValueError('Unsupported plot data schema.')
        return obj
    # Compatible with earlier examples using plain JSON in PNG plot_data.
    return {'format': _MAGIC, 'version': 1, 'data': obj, 'legacy': True}


def read_plot_data(filename, full=False):
    """Read PNG/SVG metadata. Return original data, or full package if full=True."""
    package = _decode(Path(filename).read_bytes())
    return package if full else package['data']


def _local(tag):
    return tag.split('}')[-1]


def _rels_name(part):
    return posixpath.join(posixpath.dirname(part), '_rels',
                          posixpath.basename(part) + '.rels')


def _relationships(archive, part):
    name = _rels_name(part)
    if name not in archive.namelist():
        return {}
    result = {}
    for rel in ET.fromstring(archive.read(name)):
        if rel.get('TargetMode') == 'External':
            continue
        target = rel.get('Target', '')
        if target.startswith('/'):
            resolved = target.lstrip('/')
        else:
            resolved = posixpath.normpath(posixpath.join(posixpath.dirname(part), target))
        result[rel.get('Id')] = resolved
    return result


def _slide_occurrences(archive):
    """Map direct slide image relationships to slide number and shape name."""
    ns = '{http://schemas.openxmlformats.org/officeDocument/2006/relationships}'
    pres = 'ppt/presentation.xml'
    if pres not in archive.namelist():
        raise ValueError('Not a standard PPTX presentation.')
    pres_rels = _relationships(archive, pres)
    root = ET.fromstring(archive.read(pres))
    slide_list = next((x for x in root if _local(x.tag) == 'sldIdLst'), None)
    if slide_list is None:
        return {}
    result = {}
    for slide_number, slide_id in enumerate(slide_list, 1):
        part = pres_rels.get(slide_id.get(ns + 'id'))
        if not part or part not in archive.namelist():
            continue
        rels = _relationships(archive, part)
        slide = ET.fromstring(archive.read(part))
        # Includes pictures in groups; direct slide relationships only.
        for pic in slide.iter():
            if _local(pic.tag) != 'pic':
                continue
            info = next((x for x in pic.iter() if _local(x.tag) == 'cNvPr'), None)
            shape = info.get('name', '') if info is not None else ''
            shape_id = info.get('id', '') if info is not None else ''
            media = set()
            for child in pic.iter():
                if _local(child.tag) in ('blip', 'svgBlip'):
                    target = rels.get(child.get(ns + 'embed'))
                    if target:
                        media.add(target)
            for target in media:
                result.setdefault(target, []).append({'slide': slide_number,
                                                      'shape': shape, 'shape_id': shape_id})
    return result


def _pretty_json(obj):
    return (json.dumps(obj, ensure_ascii=False, allow_nan=False, indent=2)
            + '\n').encode('utf-8')


def extract_ppt_data(ppt_file, output_dir=None, *, save_images=False, verbose=True):
    """Recover data from all PNG/SVG media in a .pptx (no Office needed).

    Writes one JSON per unique media file with metadata, plus manifest.json.
    Returns the manifest dictionary; repeated pictures list all direct-slide
    occurrences. Images without metadata are reported, not silently omitted.
    Media from masters/layouts/backgrounds may have no direct slide mapping.
    """
    ppt_file = Path(ppt_file)
    if ppt_file.suffix.lower() != '.pptx':
        raise ValueError('Only .pptx is supported (not legacy .ppt).')
    folder = (Path(output_dir) if output_dir is not None else
              ppt_file.with_name(ppt_file.stem + '_plot_data'))
    folder.mkdir(parents=True, exist_ok=True)
    manifest = {'ppt_file': str(ppt_file), 'media': [], 'warnings': []}
    with zipfile.ZipFile(ppt_file, 'r') as archive:
        try:
            occurrences = _slide_occurrences(archive)
        except (ValueError, KeyError, ET.ParseError) as exc:
            occurrences = {}
            manifest['warnings'].append('Slide mapping unavailable: ' + str(exc))
        for name in archive.namelist():
            if not name.startswith('ppt/media/') or name.endswith('/'):
                continue
            ext = Path(name).suffix.lower()
            item = {'media': name, 'occurrences': occurrences.get(name, [])}
            manifest['media'].append(item)
            if ext not in ('.png', '.svg'):
                item['status'] = 'unsupported_format'
                continue
            raw = archive.read(name)
            try:
                package = _decode(raw)
                # Distinguish image1.png and image1.svg; no zip path extraction.
                stem = Path(name).stem + '_' + ext[1:]
                destination = folder / (stem + '_data.json')
                _write_bytes(destination, _pretty_json(package))
                item['status'] = 'recovered'
                item['json_file'] = destination.name
                if save_images:
                    image_file = folder / (stem + ext)
                    _write_bytes(image_file, raw)
                    item['image_file'] = image_file.name
            except PlotDataNotFoundError:
                item['status'] = 'no_metadata'
            except (ValueError, UnicodeError, ET.ParseError, zlib.error) as exc:
                item['status'] = 'invalid_metadata'
                item['error'] = str(exc)
    counts = {}
    for item in manifest['media']:
        status = item['status']
        counts[status] = counts.get(status, 0) + 1
        if verbose:
            slides = sorted({x['slide'] for x in item['occurrences']})
            print('{}: {} | slides: {}'.format(item['media'], status, slides or '-'))
    manifest['counts'] = counts
    _write_bytes(folder / 'manifest.json', _pretty_json(manifest))
    if verbose:
        print('Recovered {} image(s); results: {}'.format(counts.get('recovered', 0), folder))
    return manifest


def _main():
    parser = argparse.ArgumentParser(description=__doc__)
    subs = parser.add_subparsers(dest='command', required=True)
    image = subs.add_parser('image', help='Read data from a PNG or SVG')
    image.add_argument('filename')
    image.add_argument('-o', '--output', help='Optional JSON output path')
    ppt = subs.add_parser('ppt', help='Extract embedded plot data from a PPTX')
    ppt.add_argument('filename')
    ppt.add_argument('-o', '--output-dir')
    ppt.add_argument('--save-images', action='store_true')
    args = parser.parse_args()
    if args.command == 'image':
        package = read_plot_data(args.filename, full=True)
        if args.output:
            _write_bytes(args.output, _pretty_json(package))
            print('Saved:', args.output)
        else:
            print(_pretty_json(package).decode('utf-8'), end='')
    else:
        extract_ppt_data(args.filename, args.output_dir, save_images=args.save_images)


if __name__ == '__main__':
    _main()
