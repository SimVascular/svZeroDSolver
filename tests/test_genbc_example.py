"""Portable four-port example checks; these do not launch MPI CFD."""
import importlib.util
import json
import sys
from pathlib import Path

import pytest

EXAMPLE = Path(__file__).resolve().parents[1] / 'examples' / 'genbc_four_port'


@pytest.fixture(scope='module')
def example():
    sys.path.insert(0, str(EXAMPLE))
    spec = importlib.util.spec_from_file_location('genbc_example_prepare', EXAMPLE / 'prepare.py')
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    try:
        yield module
    finally:
        sys.path.remove(str(EXAMPLE))


def test_mesh_scale_and_four_port_configuration(example):
    report = example.validate()
    assert report['input_hashes_verified']
    assert report['common_CFD_settings_match']
    ivc = report['geometry_cgs']['IVC']
    assert ivc['z_min_cm'] == pytest.approx(-7., abs=1e-8)
    assert ivc['equivalent_diameter_cm'] == pytest.approx(1.1568062632, rel=1e-8)
    assert [report['geometry_cgs'][p]['face_ids'] for p in ['IVC', 'SVC', 'LPA', 'RPA']] == [[1], [2], [3], [4]]
    assert report['initial_states'] == 428


@pytest.mark.parametrize('backend', ['genbc', 'svzerod'])
@pytest.mark.parametrize('refinement', [1, 2])
def test_prepare_preserves_physiology(example, tmp_path, backend, refinement):
    # Staging accepts an existing library path; actual loading is a separate probe.
    library = tmp_path / 'interface-placeholder.so'
    library.touch()
    dest = tmp_path / 'run'
    report = example.prepare(backend, dest, refinement, 3, library=library)
    from xml.etree import ElementTree as ET
    tree = ET.parse(dest / 'solver.xml')
    assert int(tree.findtext('.//Number_of_time_steps')) == 3000 * refinement
    assert float(tree.findtext('.//Time_step_size')) == report['dt_s']
    assert report['physiology_changed'] is False
    if backend == 'svzerod':
        original = json.loads((EXAMPLE / 'svzerod/model.json').read_text())
        actual = json.loads((dest / 'svzerod/model.json').read_text())
        assert actual['simulation_parameters']['external_step_size'] == report['dt_s']
        actual['simulation_parameters']['external_step_size'] = original['simulation_parameters']['external_step_size']
        assert actual == original
        lines = (dest / 'svZeroD_interface.dat').read_text().splitlines()
        assert all(f'{name} {i}' in lines for i, name in enumerate(['BC_IVC', 'BC_CON', 'BC_LPA', 'BC_RPA']))
    else:
        for source in (EXAMPLE / 'genbc').rglob('*.f'):
            assert (dest / source.relative_to(EXAMPLE)).read_bytes() == source.read_bytes()


def test_existing_run_is_not_overwritten(example, tmp_path):
    example.prepare('genbc', tmp_path / 'run')
    with pytest.raises(FileExistsError, match='Refusing to overwrite'):
        example.prepare('genbc', tmp_path / 'run')
