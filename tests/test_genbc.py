# SPDX-FileCopyrightText: Copyright (c) Stanford University, The Regents of the University of California, and others.
# SPDX-License-Identifier: BSD-3-Clause
"""Synthetic equation-level integration checks; not patient validation."""
import copy
import json
from pathlib import Path

import numpy as np
import pytest
import svzerod

CASE = Path(__file__).parent / 'cases' / 'genbc' / 'synthetic_closed_loop.json'


def run(config):
    result = svzerod.simulate(config)
    assert np.isfinite(result[['y', 'ydot']].to_numpy()).all()
    return (result.pivot(index='time', columns='name', values='y'),
            result.pivot(index='time', columns='name', values='ydot'))


@pytest.fixture(scope='module')
def periodic():
    config = json.loads(CASE.read_text())
    y, dy = run(config)
    return config, y, dy


def test_closed_loop_storage_and_periodicity(periodic):
    config, y, dy = periodic
    storage = y['Vc:AT'] + y['Vc:VT'] + y['pressure:AO:ART'] + 10*y['pressure:J0:VEN']
    dstorage = dy['Vc:AT'] + dy['Vc:VT'] + dy['pressure:AO:ART'] + 10*dy['pressure:J0:VEN']
    np.testing.assert_allclose(storage, 240., atol=2e-8, rtol=0)
    np.testing.assert_allclose(dstorage, 0., atol=2e-7, rtol=0)
    np.testing.assert_allclose(y.iloc[0], y.iloc[-1], atol=2e-5, rtol=2e-5)
    assert y[['Vc:AT', 'Vc:VT']].min().min() > 0
    assert y[['flow:AT:AV', 'flow:VT:AO']].min().min() > -1e-8
    # rho_infty=0: generalized-alpha enforces derivatives at alpha_m=1.5,
    # whereas flows are at alpha_f=1. Compare the same time levels.
    d_at = 1.5*dy['Vc:AT'].to_numpy()[1:]-.5*dy['Vc:AT'].to_numpy()[:-1]
    np.testing.assert_allclose(d_at, (y['flow:J1:AT']-y['flow:AT:AV']).to_numpy()[1:], atol=2e-7)
    d_vt = 1.5*dy['Vc:VT'].to_numpy()[1:]-.5*dy['Vc:VT'].to_numpy()[:-1]
    np.testing.assert_allclose(d_vt, (y['flow:AV:VT']-y['flow:VT:AO']).to_numpy()[1:], atol=2e-7)


def source_rhs(t, state):
    """Independent genBC-form ODE with synthetic coefficients/parameters.

    Order: VA, VV, Qav, Pao, Pven. q is clipped before source evaluation;
    all RK stages also project that flow coordinate as USER.f does.
    """
    va, vv, q, pao, pven = state
    tau = t % 1.
    if abs(tau-1.) < 1e-12 or abs(tau) < 1e-12:
        tau = 0.
    if tau <= .04:
        act = .5*(1-np.cos(2*np.pi*(tau-.04+.15)/.15))
    elif tau >= .89:
        act = .5*(1-np.cos(2*np.pi*(tau-.04-.85)/.15))
    else:
        act = 0.
    pat = act*(va-5.)/8. + .5*np.expm1(.04*(va-5.))
    en = .5-.5*np.cos(2*np.pi*tau)
    if tau/.3 > 3.33333:
        en = 0.
    pvt = (1.5*en+.05)*(vv-10.)
    q = max(q, 0.)
    dp = pvt-pao
    qao = 2*dp/(.02+np.sqrt(.02**2+4*.002*dp)) if dp > 0 else 0.
    dq = (pat-pvt-.001*q*q)/.01
    if q == 0 and pat < pvt-.02*qao:
        dq = 0.
    qsys = pao-pven
    qven = (pven-pat)/.2
    return np.array([qven-q, q-qao, dq, qao-qsys, (qsys-qven)/10.])


def source_cycle(initial, n=16000):
    dt = 1./n
    out = np.empty((n+1, 5)); out[0] = initial
    def projected(x):
        x = x.copy(); x[2] = max(0., x[2]); return x
    for i in range(n):
        t = i*dt; x = projected(out[i])
        k1 = source_rhs(t, x)
        k2 = source_rhs(t+dt/2, projected(x+dt*k1/2))
        k3 = source_rhs(t+dt/2, projected(x+dt*k2/2))
        k4 = source_rhs(t+dt, projected(x+dt*k3))
        out[i+1] = projected(x+dt*(k1+2*k2+2*k3+k4)/6)
    return out


@pytest.mark.parametrize("rho", [0., .5])
def test_waveforms_against_genbc_formulas_under_refinement(periodic, rho):
    config, y, dy = periodic
    names = ['Vc:AT','Vc:VT','flow:AT:AV','pressure:AO:ART','pressure:J0:VEN']
    initial = y.iloc[0][names].to_numpy()
    reference = source_cycle(initial)
    errors = []
    for n in [2000, 4000]:
        c = copy.deepcopy(config)
        c['simulation_parameters'].update(rho_infty=rho, number_of_cardiac_cycles=1,
            number_of_time_pts_per_cardiac_cycle=n+1, output_all_cycles=True)
        c['initial_condition'] = y.iloc[0].to_dict()
        c['initial_condition_d'] = dy.iloc[0].to_dict()
        actual, _ = run(c)
        truth = reference[::16000//n]
        assert len(actual) == len(truth)
        assert actual[["Vc:AT", "Vc:VT"]].min().min() > 0
        # Scales are synthetic test characteristic values in mL, mL/s, mmHg.
        scaled = (actual[names].to_numpy()-truth)/np.array([70,40,90,30,10])
        errors.append(np.sqrt(np.mean(scaled**2)))
        assert np.max(np.abs(scaled)) < 1e-4
    assert errors[1] < errors[0]
    assert errors[1] < 5e-6


@pytest.mark.parametrize(('change', 'message'), [
    ('bad_coefficients', 'genbc_fourier requires positive period/Tsvs/cutoff'),
    ('bad_timing', 'genbc_fourier requires positive period/Tsvs/cutoff'),
    ('bad_compliance', 'GenBCChamber requires finite V0, CC>0'),
    ('bad_valve', 'GenBCAVValve requires finite Lav>0'),
    ('bad_topology', 'GenBCAVValve requires GenBCAorticValve directly after the ventricle'),
])
def test_invalid_inputs(change, message):
    c = json.loads(CASE.read_text())
    if change == 'bad_coefficients': c['chambers'][1]['activation_function']['imag_coefficients'] = [0.]
    if change == 'bad_timing': c['chambers'][1]['activation_function']['Tsvs'] = 0.
    if change == 'bad_compliance': c['chambers'][0]['values']['CC'] = 0.
    if change == 'bad_valve': c['valves'][0]['params']['Lav'] = 0.
    if change == 'bad_topology':
        # Use a registered, valid valve so this exercises the AV dependency,
        # rather than failing earlier on an unknown block type.
        c['valves'][1]['type'] = 'ValveDiode'
        c['valves'][1]['params'] = {'R_forward':.02,'upstream_block':'VT','downstream_block':'ART'}
    with pytest.raises(RuntimeError, match=message): svzerod.simulate(c)


@pytest.mark.parametrize("rmyo", [.02, 1e-6])
def test_default_generalized_alpha_switching(rmyo):
    c = json.loads(CASE.read_text())
    c['simulation_parameters']['rho_infty'] = .5
    c['valves'][1]['params']['Rmyo'] = rmyo
    y, dy = run(c)
    assert y[['flow:AT:AV', 'flow:VT:AO']].min().min() >= -1e-10
    storage = y['Vc:AT'] + y['Vc:VT'] + y['pressure:AO:ART'] + 10*y['pressure:J0:VEN']
    np.testing.assert_allclose(storage, 240., atol=2e-8, rtol=0)
    np.testing.assert_allclose(y.iloc[0], y.iloc[-1], atol=2e-5, rtol=2e-5)
    assert y[['Vc:AT', 'Vc:VT']].min().min() > 0


def test_pressure_unit_conversion_preserves_waveforms():
    """Same synthetic model in mmHg and cgs pressure, including valve units."""
    native = json.loads(CASE.read_text())
    native['simulation_parameters']['rho_infty'] = .5
    y, _ = run(native)
    cgs = copy.deepcopy(native)
    factor = 1334.
    for vessel in cgs['vessels']:
        values = vessel['zero_d_element_values']
        values['R_poiseuille'] *= factor
        values['L'] *= factor
        values['C'] /= factor
    atrium, ventricle = cgs['chambers']
    atrium['values']['CC'] /= factor
    atrium['values']['c'] *= factor
    ventricle['values']['Emax'] *= factor
    ventricle['values']['Epass'] *= factor
    for valve in cgs['valves']:
        for key in ['Lav', 'Kav', 'Rmyo', 'Kao']:
            if key in valve['params']:
                valve['params'][key] *= factor
    for key in cgs['initial_condition']:
        if key.startswith('pressure:'):
            cgs['initial_condition'][key] *= factor
    converted, _ = run(cgs)
    for key in converted.columns:
        if key.startswith('pressure:'):
            converted[key] /= factor
    np.testing.assert_allclose(converted, y, atol=2e-7, rtol=2e-7)


@pytest.mark.parametrize('rho', [0., .5])
@pytest.mark.parametrize('n', [1000, 2000])
def test_discontinuous_activation_endpoint_pressure_and_conservation(rho, n):
    """Check actual solver pressures, not a reconstructed output column.

    This synthetic activation jumps at both the source cutoff and cycle wrap.
    The algebraic PV relation must hold inside the solved circulation at every
    accepted endpoint, including the first endpoint after each discontinuity.
    """
    c = json.loads(CASE.read_text())
    c['simulation_parameters'].update(rho_infty=rho, number_of_cardiac_cycles=3,
        number_of_time_pts_per_cardiac_cycle=n+1, output_all_cycles=True)
    activation = c['chambers'][1]['activation_function']
    activation.update(Tsvs=.2, real_coefficients=[.6, -.4])
    y, dy = run(c)
    time = y.index.to_numpy()
    phase = np.remainder(time, 1.)
    phase[np.isclose(time, np.round(time), atol=1e-14, rtol=0)] = 0.
    phi = .6-.4*np.cos(2*np.pi*.3*phase/.2)
    phi[phase/.2 > 3.33333] = 0.
    expected = (.05+1.5*phi)*(y['Vc:VT'].to_numpy()-10.)
    # The fixture does not prescribe an initially consistent ventricular
    # pressure, so check every solved endpoint rather than its input t=0.
    np.testing.assert_allclose(y['pressure:AV:VT'].to_numpy()[1:], expected[1:],
                               atol=2e-8, rtol=0)
    np.testing.assert_allclose(y['pressure:VT:AO'].to_numpy()[1:], expected[1:],
                               atol=2e-8, rtol=0)
    storage = y['Vc:AT']+y['Vc:VT']+y['pressure:AO:ART']+10*y['pressure:J0:VEN']
    np.testing.assert_allclose(storage, 240., atol=2e-8, rtol=0)
    assert y[['Vc:AT','Vc:VT']].min().min() > 0
    assert y[['flow:AT:AV','flow:VT:AO']].min().min() >= -1e-9


def test_endpoint_ventricle_unchanged_parameter_restart():
    c = json.loads(CASE.read_text())
    c['simulation_parameters']['rho_infty'] = .5
    y, dy = run(c)
    c['initial_condition'] = y.iloc[0].to_dict()
    c['initial_condition_d'] = dy.iloc[0].to_dict()
    c['simulation_parameters'].update(number_of_cardiac_cycles=1,
                                      output_all_cycles=True)
    restarted, _ = run(c)
    # Compare the whole first restarted cycle, not recovery after many cycles.
    np.testing.assert_allclose(restarted.to_numpy(), y.to_numpy(),
                               atol=2e-7, rtol=2e-7)
