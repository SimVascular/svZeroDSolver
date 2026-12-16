"""Read the numeric zlib-appended arrays in this benchmark without VTK."""
import base64
import math
import re
import struct
import zlib
from pathlib import Path
from xml.etree import ElementTree as ET

def read_vtk_array(path: Path, parent_name: str, array_name: str):
    """Read a zlib-compressed appended VTK array from the supplied VTP files."""
    data = path.read_bytes()
    header, _ = data.split(b'<AppendedData', 1)
    root = ET.fromstring(header + b'</VTKFile>')
    vtk = root.find(f'.//{parent_name}/DataArray[@Name="{array_name}"]')
    if vtk is None or vtk.get('format') != 'appended':
        raise ValueError(f'Missing appended {parent_name}/{array_name}: {path}')
    if root.get('header_type', 'UInt32') != 'UInt32' or root.get('byte_order') != 'LittleEndian':
        raise ValueError(f'Unsupported VTK binary header: {path}')
    if root.get('compressor') != 'vtkZLibDataCompressor':
        raise ValueError(f'Unsupported VTK compressor: {path}')
    appended_tag = data[data.index(b'<AppendedData'):data.index(b'>', data.index(b'<AppendedData')) + 1]
    encoding = re.search(rb'encoding="([^"]+)"', appended_tag).group(1)
    base = data.index(b'_', data.index(b'<AppendedData')) + 1
    offset = int(vtk.get('offset'))
    if encoding == b'base64':
        following = [int(x) for x in re.findall(rb'offset="(\d+)"', header) if int(x) > offset]
        end = base + min(following) if following else data.index(b'</AppendedData>')
        encoded = data[base + offset:end]
        first = base64.b64decode(encoded[:16])
        n_blocks, block_size, last_size = struct.unpack_from('<III', first)
        header_length = 12 + 4 * n_blocks
        encoded_header_length = 4 * ((header_length + 2) // 3)
        raw_header = base64.b64decode(encoded[:encoded_header_length])
        compressed = base64.b64decode(encoded[encoded_header_length:])
        compressed_sizes = struct.unpack_from('<' + 'I' * n_blocks, raw_header, 12)
        cursor = 0
        payload = compressed
    elif encoding == b'raw':
        payload = data
        cursor = base + offset
        n_blocks, block_size, last_size = struct.unpack_from('<III', payload, cursor)
        compressed_sizes = struct.unpack_from('<' + 'I' * n_blocks, payload, cursor + 12)
        cursor += 12 + 4 * n_blocks
    else:
        raise ValueError(f'Unsupported VTK appended encoding: {encoding!r}')
    if n_blocks < 1 or n_blocks > 100000:
        raise ValueError(f'Invalid VTK block count: {path}')
    blocks = []
    for index, size in enumerate(compressed_sizes):
        block = zlib.decompress(payload[cursor:cursor + size])
        expected = last_size if index == n_blocks - 1 else block_size
        if len(block) != expected:
            raise ValueError(f'Wrong decompressed block length: {path}')
        blocks.append(block)
        cursor += size
    raw = b''.join(blocks)
    kind = {'Float32': 'f', 'Float64': 'd', 'Int32': 'i', 'Int64': 'q'}[vtk.get('type')]
    width = struct.calcsize(kind)
    if len(raw) % width:
        raise ValueError(f'Incomplete VTK array: {path}')
    return struct.unpack('<' + kind * (len(raw) // width), raw)


def cap_geometry(path: Path, scale: float):
    flat = read_vtk_array(path, 'Points', 'Points')
    if len(flat) % 3:
        raise ValueError(f'Invalid point triples: {path}')
    points = [(flat[i] * scale, flat[i + 1] * scale, flat[i + 2] * scale)
              for i in range(0, len(flat), 3)]
    connectivity = read_vtk_array(path, 'Polys', 'connectivity')
    offsets = read_vtk_array(path, 'Polys', 'offsets')
    area = 0.0
    start = 0
    for stop in offsets:
        ids = connectivity[start:stop]
        if len(ids) < 3:
            raise ValueError(f'Degenerate cap polygon: {path}')
        a = points[ids[0]]
        for j in range(1, len(ids) - 1):
            b, c = points[ids[j]], points[ids[j + 1]]
            ab = [b[k] - a[k] for k in range(3)]
            ac = [c[k] - a[k] for k in range(3)]
            cross = (ab[1] * ac[2] - ab[2] * ac[1],
                     ab[2] * ac[0] - ab[0] * ac[2],
                     ab[0] * ac[1] - ab[1] * ac[0])
            area += 0.5 * math.sqrt(sum(v * v for v in cross))
        start = stop
    if start != len(connectivity):
        raise ValueError(f'Unused cap connectivity: {path}')
    return {'point_count': len(points), 'polygon_count': len(offsets),
            'z_min_cm': min(p[2] for p in points),
            'z_max_cm': max(p[2] for p in points),
            'area_cm2': area, 'equivalent_diameter_cm': math.sqrt(4 * area / math.pi)}
