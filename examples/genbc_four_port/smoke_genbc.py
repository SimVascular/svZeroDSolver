"""Exercise the compiled genBC file interface in a fresh temporary directory.

Zero external flows are used only for this short interface trial, not as a
standalone closed-loop replacement for the 3D connection.
"""
import argparse
import math
import struct
import subprocess
import tempfile
from pathlib import Path


def record(data):
    size = struct.pack('<i', len(data))
    return size + data + size


def values(path):
    raw = path.read_bytes()
    out = []
    offset = 0
    while offset < len(raw):
        n = struct.unpack_from('<i', raw, offset)[0]
        if n != 8 or struct.unpack_from('<i', raw, offset + 4 + n)[0] != n:
            raise ValueError('Expected GNU Fortran little-endian double records')
        out.append(struct.unpack_from('<d', raw, offset + 4)[0])
        offset += 8 + n
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    args = parser.parse_args()
    executable = args.executable.resolve()
    dt = 0.000455996352029184
    with tempfile.TemporaryDirectory() as directory:
        cwd = Path(directory)
        pressures = []
        for flag in ['I', 'T', 'T', 'L']:
            payload = record(flag.encode()) + record(struct.pack('<d', dt))
            payload += record(struct.pack('<i', 0)) + record(struct.pack('<i', 4))
            payload += 8 * record(struct.pack('<d', 0.))
            (cwd / 'GenBC.int').write_bytes(payload)
            subprocess.run([str(executable)], cwd=cwd, check=True, capture_output=True)
            p = values(cwd / 'GenBC.int')
            if len(p) != 4 or not all(math.isfinite(x) for x in p):
                raise ValueError('Invalid four-port pressure result')
            pressures.append(p)
        if pressures[1] != pressures[2]:
            raise ValueError('Repeated uncommitted trial changed pressures')
        state = values(cwd / 'InitialData')
        if len(state) != 50 or not all(math.isfinite(x) for x in state):
            raise ValueError('Invalid committed genBC state')
        if state[14] <= 0 or state[16] <= 0:
            raise ValueError('Nonpositive saved chamber volume')
        if not math.isclose(state[0], dt, rel_tol=1e-12):
            raise ValueError('Commit advanced time incorrectly')
        print('GENBC_INTERFACE_SMOKE_PASS: four pressures, repeatable trial, positive saved chambers, one committed step')


if __name__ == '__main__':
    main()
