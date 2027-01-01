"""Module for energy balance model tests."""

import os

import numpy as np
import pytest

from fair.earth_params import earth_radius, seconds_per_year
from fair.energy_balance_model import EnergyBalanceModel

HERE = os.path.dirname(os.path.realpath(__file__))

# this model has the potential to cause problems for scipy's linear algebra
EBM_CAMS_STOCHASTIC = EnergyBalanceModel(
    ocean_heat_capacity=[2.632438882, 9.262194928, 52.92769715],
    ocean_heat_transfer=[1.876253552, 5.15359085, 0.643546006],
    deep_ocean_efficacy=1.285458434,
    gamma_autocorrelation=28.2398724,
    sigma_xi=0.439493317,
    sigma_eta=2.690512385,
    forcing_4co2=8.870602356,
    seed=23,
    stochastic_run=True,
    n_timesteps=5,
)

EBM_CAMS_DETERMINISTIC = EnergyBalanceModel(
    ocean_heat_capacity=[2.632438882, 9.262194928, 52.92769715],
    ocean_heat_transfer=[1.876253552, 5.15359085, 0.643546006],
    deep_ocean_efficacy=1.285458434,
    gamma_autocorrelation=28.2398724,
    forcing_4co2=8.870602356,
    seed=None,
    stochastic_run=False,
    n_timesteps=5,
)


def test_ebm_init_array_mismatch_error():
    with pytest.raises(ValueError):
        EnergyBalanceModel(
            ocean_heat_capacity=[2, 10, 75], ocean_heat_transfer=[1.0, 3.0]
        )


def test_ebm_init_ocean_layers_less_than_two_error():
    with pytest.raises(ValueError):
        EnergyBalanceModel(ocean_heat_capacity=[2], ocean_heat_transfer=[1.0])


def test_ebm_stochastic_d():
    np.testing.assert_array_equal(EBM_CAMS_DETERMINISTIC.stochastic_d, 0)


def test_ebm_emergent_parameters():
    EBM_CAMS_STOCHASTIC.impulse_response()
    EBM_CAMS_STOCHASTIC.emergent_parameters()
    # Generates the test data. Uncomment next lines if you want it.
    # np.savetxt(os.path.join(
    #     HERE, "..", "test_data", "ebm3_cams-csm1-0_timescales.txt"),
    #     EBM_CAMS_STOCHASTIC.timescales
    # )
    # np.savetxt(os.path.join(
    #     HERE, "..", "test_data", "ebm3_cams-csm1-0_response_coefficients.txt"),
    #     EBM_CAMS_STOCHASTIC.response_coefficients
    # )
    # np.savetxt(os.path.join(
    #     HERE, "..", "test_data", "ebm3_cams-csm1-0_ecs_tcr.txt"),
    #     np.array([EBM_CAMS_STOCHASTIC.ecs, EBM_CAMS_STOCHASTIC.tcr])
    # )
    timescales = np.loadtxt(
        os.path.join(HERE, "..", "test_data", "ebm3_cams-csm1-0_timescales.txt")
    )
    response_coefficients = np.loadtxt(
        os.path.join(
            HERE, "..", "test_data", "ebm3_cams-csm1-0_response_coefficients.txt"
        )
    )
    ecs_tcr = np.loadtxt(
        os.path.join(HERE, "..", "test_data", "ebm3_cams-csm1-0_ecs_tcr.txt")
    )
    np.testing.assert_allclose(EBM_CAMS_STOCHASTIC.timescales, timescales)
    np.testing.assert_allclose(
        EBM_CAMS_STOCHASTIC.response_coefficients, response_coefficients
    )
    np.testing.assert_allclose(
        np.array([EBM_CAMS_STOCHASTIC.ecs, EBM_CAMS_STOCHASTIC.tcr]), ecs_tcr
    )


@pytest.mark.filterwarnings("ignore:covariance")
def test_ebm_run():
    EBM_CAMS_STOCHASTIC.add_forcing(np.zeros(5), timestep=1)
    EBM_CAMS_STOCHASTIC.run()
    # Generates the test data. Uncomment next lines if you want it.
    # np.savetxt(os.path.join(
    #     HERE, "test_data", "ebm3_cams-csm1-0_temperature.txt"),
    #     EBM_CAMS_STOCHASTIC.temperature
    # )
    temperature = np.loadtxt(
        os.path.join(HERE, "..", "test_data", "ebm3_cams-csm1-0_temperature.txt")
    )
    # implement a fairly generous absolute tolerance on the temperature differences
    # because the scipy linalg routines seem to change with each version, and if they
    # are out by less than one microkelvin I am sure we can accept this.
    np.testing.assert_allclose(EBM_CAMS_STOCHASTIC.temperature, temperature, atol=1e-6)


def test_ebm_stochastic_timestep_invariance(monkeypatch):
    # with the same sigma_eta and sigma_xi, the noise built up over twelve monthly
    # timesteps should have the same covariance as the noise over one annual timestep
    monkeypatch.setattr(
        "scipy.stats.multivariate_normal.rvs", lambda size, mean, cov, random_state: cov
    )

    def noise(timestep):
        ebm = EnergyBalanceModel(
            ocean_heat_capacity=[2.632438882, 9.262194928, 52.92769715],
            ocean_heat_transfer=[1.876253552, 5.15359085, 0.643546006],
            deep_ocean_efficacy=1.285458434,
            gamma_autocorrelation=2,
            sigma_eta=0.5439493,
            sigma_xi=0.7209256,
            stochastic_run=True,
            timestep=timestep,
        )
        return ebm.eb_matrix_d, ebm.stochastic_d

    _, annual = noise(1)
    eb_matrix_d, monthly = noise(1 / 12)
    accumulated = np.zeros_like(monthly)
    for _ in range(12):
        accumulated = eb_matrix_d @ accumulated @ eb_matrix_d.T + monthly
    np.testing.assert_allclose(accumulated, annual)


def test_ebm_timestep_invariance():
    # the same forcing should give the same temperatures at the same times,
    # whatever the timestep
    temperature = {}
    for timestep in (1, 0.5, 0.25):
        n_timesteps = int(10 / timestep) + 1
        ebm = EnergyBalanceModel(
            ocean_heat_capacity=[2.632438882, 9.262194928, 52.92769715],
            ocean_heat_transfer=[1.876253552, 5.15359085, 0.643546006],
            deep_ocean_efficacy=1.285458434,
            gamma_autocorrelation=2,
            timestep=timestep,
            n_timesteps=n_timesteps,
        )
        ebm.add_forcing(np.ones(n_timesteps) * 4, timestep)
        ebm.run()
        temperature[timestep] = ebm.temperature[:: int(1 / timestep)]
    np.testing.assert_allclose(temperature[0.5], temperature[1])
    np.testing.assert_allclose(temperature[0.25], temperature[1])


@pytest.mark.parametrize("timestep", [0.5, 0.25])
def test_ebm_add_forcing_changes_timestep(timestep):
    # a timestep given to add_forcing only should give the same results as when it
    # is also given to EnergyBalanceModel
    params = dict(
        ocean_heat_capacity=[2.632438882, 9.262194928, 52.92769715],
        ocean_heat_transfer=[1.876253552, 5.15359085, 0.643546006],
        deep_ocean_efficacy=1.285458434,
        gamma_autocorrelation=2,
        stochastic_run=True,
        seed=0,
    )
    forcing = np.ones(41) * 4
    ebm_ref = EnergyBalanceModel(timestep=timestep, **params)
    ebm = EnergyBalanceModel(**params)
    for model in (ebm_ref, ebm):
        model.add_forcing(forcing, timestep)
        model.run()
        model.emergent_parameters()
    np.testing.assert_allclose(ebm.temperature, ebm_ref.temperature)
    np.testing.assert_allclose(ebm.toa_imbalance, ebm_ref.toa_imbalance)
    np.testing.assert_allclose([ebm.ecs, ebm.tcr], [ebm_ref.ecs, ebm_ref.tcr])


@pytest.mark.parametrize("timestep", [1, 0.25])
def test_ebm_energy_is_conserved(timestep):
    ebm = EnergyBalanceModel(
        ocean_heat_capacity=[2.632438882, 9.262194928, 52.92769715],
        ocean_heat_transfer=[1.876253552, 5.15359085, 0.643546006],
        deep_ocean_efficacy=1.285458434,
        gamma_autocorrelation=2,
        stochastic_run=True,
        seed=0,
        timestep=timestep,
    )
    ebm.add_forcing(np.ones(41) * 4, timestep)
    ebm.run()

    joules_per_wm2_yr = 4 * np.pi * earth_radius**2 * seconds_per_year
    heat_in_layers = ebm.temperature @ np.array([2.632438882, 9.262194928, 52.92769715])
    np.testing.assert_allclose(
        ebm.ocean_heat_content_change, heat_in_layers * joules_per_wm2_yr
    )
    np.testing.assert_allclose(
        np.cumsum(ebm.toa_imbalance) * timestep * joules_per_wm2_yr,
        ebm.ocean_heat_content_change,
    )
