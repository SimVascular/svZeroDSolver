"""Validate immutable benchmark inputs and stage a fresh coupled run."""
import argparse
import hashlib
import json
import math
import shutil
from pathlib import Path
from xml.etree import ElementTree as ET

from mesh_io import cap_geometry, read_vtk_array

ROOT = Path(__file__).resolve().parent


def validate():
    manifest = json.loads((ROOT / 'manifest.json').read_text())
    for name, expected in manifest['sha256'].items():
        actual = hashlib.sha256((ROOT / name).read_bytes()).hexdigest()
        if actual != expected:
            raise ValueError(f'Benchmark input changed: {name}')
    geometry = {}
    common = []
    for backend in ['genbc', 'svzerod']:
        tree = ET.parse(ROOT / f'solver_{backend}.xml')
        mesh = tree.find('.//Add_mesh')
        if float(mesh.findtext('Mesh_scale_factor')) != .1:
            raise ValueError('Expected millimetre-to-centimetre scale 0.1')
        faces = mesh.findall('Add_face')
        if [f.get('name') for f in faces] != manifest['port_order'] + ['wall']:
            raise ValueError('Unexpected face order')
        for face in faces:
            if not (ROOT / face.findtext('Face_file_path')).is_file():
                raise ValueError('Missing face')
        equation = tree.find('Add_equation')
        coupling = equation.find('Couple_to_genBC' if backend == 'genbc' else 'Couple_to_svZeroD')
        if coupling is None or coupling.get('type') != 'SI':
            raise ValueError('Expected semi-implicit coupling')
        equation.remove(coupling)
        def canonical(e):
            return (e.tag, e.attrib, (e.text or '').strip(), [canonical(c) for c in e])
        common.append(canonical(tree.getroot()))
    if common[0] != common[1]:
        raise ValueError('Common CFD settings differ between backends')
    for cap in manifest['port_order']:
        path = ROOT / 'mesh' / f'{cap}.vtp'
        actual = cap_geometry(path, .1)
        for key, expected in manifest['geometry_cgs'][cap].items():
            if not math.isclose(actual[key], expected, rel_tol=1e-9, abs_tol=1e-9):
                raise ValueError(f'Physical mesh geometry changed: {cap}/{key}')
        actual['face_ids'] = sorted(set(read_vtk_array(path, 'CellData', 'ModelFaceID')))
        geometry[cap] = actual
    model = json.loads((ROOT / 'svzerod/model.json').read_text())
    ports = model['external_solver_coupling_blocks']
    expected_locations = ['outlet', 'outlet', 'inlet', 'inlet']
    if [p['name'] for p in ports] != list(manifest['port_map'].values()):
        raise ValueError('Unexpected LPN port order')
    if [p['location'] for p in ports] != expected_locations:
        raise ValueError('Unexpected LPN flow direction')
    if model['simulation_parameters']['number_of_time_pts'] != 101:
        raise ValueError('Expected 100 internal subintervals per external step')
    if set(model['initial_condition']) != set(model['initial_condition_d']):
        raise ValueError('State/derivative names differ')
    if not all(math.isfinite(v) for k in ['initial_condition', 'initial_condition_d']
               for v in model[k].values()):
        raise ValueError('Nonfinite initial state')
    return {'input_hashes_verified': True, 'common_CFD_settings_match': True,
            'geometry_cgs': geometry, 'initial_states': len(model['initial_condition'])}


def prepare(backend, output, refinement=1, cycles=20, library=None, genbc_exe=None):
    report = validate()
    if backend not in ['genbc', 'svzerod'] or refinement not in [1, 2] or cycles < 1:
        raise ValueError('Invalid run selection')
    output = Path(output).resolve()
    if output.exists():
        raise FileExistsError(f'Refusing to overwrite {output}')
    if backend == 'svzerod':
        if library is None or not Path(library).is_file():
            raise ValueError('Supply --library pointing to the built svZeroD interface')
        library = Path(library).resolve()
        if '\n' in str(library):
            raise ValueError('Library path cannot contain a newline')
    if genbc_exe is not None and not Path(genbc_exe).is_file():
        raise ValueError('genBC executable does not exist')
    manifest = json.loads((ROOT / 'manifest.json').read_text())
    dt = manifest['base_dt_s'] / refinement
    output.mkdir(parents=True)
    shutil.copytree(ROOT / 'mesh', output / 'mesh')
    tree = ET.parse(ROOT / f'solver_{backend}.xml')
    changes = {'Number_of_time_steps': cycles * 1000 * refinement,
               'Time_step_size': format(dt, '.17g'),
               'Increment_in_saving_VTK_files': 50 * refinement,
               'Increment_in_saving_restart_files': 1000 * refinement}
    for key, value in changes.items():
        tree.find('.//' + key).text = str(value)
    tree.write(output / 'solver.xml', encoding='utf-8', xml_declaration=True)
    if backend == 'genbc':
        shutil.copytree(ROOT / 'genbc', output / 'genbc')
        if genbc_exe is not None:
            shutil.copy2(genbc_exe, output / 'genbc/genBC.exe')
    else:
        model = json.loads((ROOT / 'svzerod/model.json').read_text())
        model['simulation_parameters']['external_step_size'] = dt
        # All physiology, initial y/ydot, and interpolation placeholders stay fixed.
        (output / 'svzerod').mkdir()
        (output / 'svzerod/model.json').write_text(json.dumps(model, indent=2) + '\n')
        lines = ['# library', str(library), '', '# model', 'svzerod/model.json', '',
                 '# block / zero-based coupled face index']
        lines += [f'{block} {i}' for i, block in enumerate(manifest['port_map'].values())]
        lines += ['0', '# initial flow disabled', '0', '# pressure override disabled',
                  '0', '# initial pressure disabled', '0']
        (output / 'svZeroD_interface.dat').write_text('\n'.join(lines) + '\n')
    report.update(backend=backend, refinement=refinement, cycles=cycles, dt_s=dt,
                  physiology_changed=False)
    (output / 'preparation.json').write_text(json.dumps(report, indent=2) + '\n')
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check', action='store_true')
    parser.add_argument('--backend', choices=['genbc', 'svzerod'])
    parser.add_argument('--output', type=Path)
    parser.add_argument('--refinement', type=int, choices=[1, 2], default=1)
    parser.add_argument('--cycles', type=int, default=20)
    parser.add_argument('--library', type=Path)
    parser.add_argument('--genbc-exe', type=Path)
    args = parser.parse_args()
    if args.check:
        result = validate()
    else:
        if args.backend is None or args.output is None:
            parser.error('--backend and --output are required unless --check is used')
        result = prepare(args.backend, args.output, args.refinement, args.cycles,
                         args.library, args.genbc_exe)
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
