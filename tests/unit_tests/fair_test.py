"""Module for unit test of fair."""

import os
import tempfile
import warnings

import numpy as np
import pandas as pd
import pytest

from fair import FAIR
from fair.earth_params import earth_radius, seconds_per_year
from fair.fair import DEFAULT_SPECIES_CONFIG_FILE
from fair.forcing.ghg import meinshausen2020
from fair.gas_cycle.ch4_lifetime import calculate_alpha_ch4
from fair.interface import fill, initialise
from fair.io import read_properties

f = FAIR()
HERE = os.path.dirname(os.path.realpath(__file__))


def minimal_empty_run(mode="concentration", timestep=270, temperature_prescribed=False):
    fair_obj = FAIR(temperature_prescribed=temperature_prescribed)
    species = ["CO2", "CH4", "N2O"]
    species, properties = read_properties(species=species)
    for specie in species:
        properties[specie]["input_mode"] = mode
    fair_obj.define_species(species, properties)
    fair_obj.define_time(1750, 2020, timestep)
    fair_obj.define_scenarios(["historical"])
    fair_obj.define_configs(["UKESM1-0-LL"])
    fair_obj.allocate()
    return fair_obj


def minimal_fair_run(
    stochastic_run=False,
    seed=37,
    mode="concentration",
    timestep=270,
    temperature_prescribed=False,
):
    fair_obj = minimal_empty_run(
        mode=mode, timestep=timestep, temperature_prescribed=temperature_prescribed
    )
    fair_obj.climate_configs["ocean_heat_capacity"][0, :] = np.array(
        [2.917300055, 11.28317472, 73.2487238]
    )
    fair_obj.climate_configs["ocean_heat_transfer"][0, :] = np.array(
        [0.65576633, 2.597877675, 0.612933889]
    )
    fair_obj.climate_configs["deep_ocean_efficacy"][0] = 1.133708775
    fair_obj.climate_configs["gamma_autocorrelation"][0] = 3.548407499
    fair_obj.climate_configs["sigma_xi"][0] = 0.439126403 / np.sqrt(timestep)
    fair_obj.climate_configs["sigma_eta"][0] = 0.497441140 / np.sqrt(timestep)
    fair_obj.climate_configs["forcing_4co2"][0] = 7.378788155
    fair_obj.climate_configs["stochastic_run"][0] = stochastic_run
    fair_obj.climate_configs["use_seed"][0] = True
    fair_obj.climate_configs["seed"][0] = seed
    fair_obj.fill_species_configs()
    fair_obj.species_configs["baseline_concentration"][0, :] = [277, 731, 270]
    fair_obj.species_configs["forcing_reference_concentration"][0, :] = [277, 731, 270]
    fair_obj.concentration[0, 0, 0, :] = [277, 731, 270]
    fair_obj.concentration[1:, 0, 0, :] = [410, 1900, 325]
    fair_obj.forcing[0, 0, 0, :] = 0
    fair_obj.temperature[0, 0, 0, :] = 0
    fair_obj.cumulative_emissions[0, 0, 0, :] = 0
    fair_obj.airborne_emissions[0, 0, 0, :] = 0
    return fair_obj


def test_ghg_method():
    f.ghg_method = "LEACH2021"
    assert f.ghg_method == "leach2021"


def test_invalid_ghg_method():
    with pytest.raises(ValueError):
        f.ghg_method = "Quaas2022"


def test_ch4_method():
    f.ch4_method = "LEACH2021"
    assert f.ch4_method == "leach2021"


@pytest.mark.parametrize(
    "exponential, temperature, expected",
    [
        (False, 2, 1 - 0.1 * 2),
        (True, 2, np.exp(-0.1 * 2)),
        (False, 20, 0.01),
        (True, 20, np.exp(-0.1 * 20)),
    ],
)
def test_ch4_lifetime_temperature_dependence(exponential, temperature, expected):
    zeros = np.zeros((1, 1, 1, 1))
    indices = np.array([False])
    alpha = calculate_alpha_ch4(
        zeros,
        zeros,
        np.full((1, 1, 1, 1), temperature),
        zeros,
        zeros,
        zeros,
        np.full((1, 1, 1, 1), -0.1),
        indices,
        indices,
        exponential_temperature=exponential,
    )
    np.testing.assert_allclose(alpha, expected)


def test_invalid_ch4_method():
    with pytest.raises(ValueError):
        f.ch4_method = "Quaas2022"


def test_specie_not_in_properties():
    species, properties = read_properties()
    with pytest.raises(ValueError):
        f.define_species(["Kryponite"], properties)


def test_species_invalid_type():
    species, properties = read_properties()
    properties["N2O"]["type"] = "laughing gas"
    with pytest.raises(ValueError):
        f.define_species(species, properties)


def test_species_invalid_input_mode():
    species, properties = read_properties()
    properties["N2O"]["input_mode"] = "inhaled"
    with pytest.raises(ValueError):
        f.define_species(species, properties)


def test_duplicate_species():
    species, properties = read_properties()
    properties["CO2 FFI"]["type"] = "co2"
    properties["CO2 AFOLU"]["type"] = "co2"
    with pytest.raises(ValueError):
        f.define_species(species, properties)


def test_allocate_before_definitions():
    with pytest.raises(AttributeError):
        f.allocate()


# If there is a numerics issue with scipy.sparse.linalg, this is often the first test
# to fail (for reasons unknown) and may be unrelated to the GHG formulae.
def test_ghg_routines():
    EXPECTED_RESULTS = {
        "myhre1998": np.array([2.2028445, 0.44916397, 0.19313647]),
        "etminan2016": np.array([2.21891894, 0.55302311, 0.18624564]),
        "meinshausen2020": np.array([2.1849852, 0.55574659, 0.18577101]),
        "leach2021": np.array([2.20722625, 0.54091863, 0.18102735]),
    }
    for method, results in EXPECTED_RESULTS.items():
        ftest = minimal_fair_run()
        ftest.ghg_method = method
        ftest.run(progress=False)
        forcing_out = ftest.forcing.squeeze()
        np.testing.assert_allclose(forcing_out[1, ...], results)


def test_airborne_fraction():
    ftest = minimal_fair_run(stochastic_run=False, timestep=1)
    np.testing.assert_array_equal(
        ftest.airborne_fraction,
        ftest.airborne_emissions / ftest.cumulative_emissions,
    )
    assert ftest.airborne_fraction.dims == ftest.airborne_emissions.dims


def mixed_gas_box_run(input_mode, all_boxes=False):
    """Run with a four-box CO2 and one-box CH4 and N2O."""
    f = FAIR()
    f.define_time(2000, 2010, 1)
    f.define_scenarios(["a", "b"])
    f.define_configs(["c", "d"])
    species, properties = read_properties(species=["CO2", "CH4", "N2O"])
    for specie in species:
        properties[specie]["input_mode"] = input_mode
    f.define_species(species, properties)
    f.ch4_method = "leach2021"
    f.allocate()
    f.fill_species_configs()
    fill(f.climate_configs["ocean_heat_capacity"], [8, 14, 100])
    fill(f.climate_configs["ocean_heat_transfer"], [1.1, 1.6, 0.9])
    fill(f.climate_configs["deep_ocean_efficacy"], 1.1)
    baseline = f.species_configs["baseline_concentration"]
    if input_mode == "emissions":
        fill(f.emissions, 10)
    else:
        f.concentration[:] = baseline.data[None, None, ...] * 1.5
    initialise(f.concentration, baseline)
    initialise(f.forcing, 0)
    initialise(f.temperature, 0)
    initialise(f.cumulative_emissions, 0)
    initialise(f.airborne_emissions, 0)
    if all_boxes:
        f._gas_box_groups = lambda mask: [(np.flatnonzero(mask), 4)]
    f.run(progress=False)
    return f


@pytest.mark.parametrize("input_mode", ["emissions", "concentration"])
def test_one_box_path_matches_all_boxes(input_mode):
    fast = mixed_gas_box_run(input_mode)
    full = mixed_gas_box_run(input_mode, all_boxes=True)
    mask = np.ones(3, dtype=bool)
    assert [n_boxes for _, n_boxes in fast._gas_box_groups(mask)] == [1, 4]
    for variable in ["emissions", "concentration", "gas_partitions", "temperature"]:
        np.testing.assert_allclose(
            getattr(fast, variable), getattr(full, variable), rtol=1e-12
        )
    assert np.all(np.isfinite(fast.temperature))


def test_gas_box_groups_uses_all_boxes_if_extra_boxes_filled():
    f = mixed_gas_box_run("emissions")
    f.gas_partitions[..., 1] = 1
    groups = f._gas_box_groups(np.ones(3, dtype=bool))
    assert [n_boxes for _, n_boxes in groups] == [4]


def test_ghg_forcing_offset():
    EXPECTED_RESULTS = {
        "no_offset": np.array([2.1849852, 0.55574659, 0.18577101]),
        "offset": np.array([2.1849852, 1.7776573, 2.09247788]),
    }
    # test that providing the offset gives the same results as not providing it.
    ftest = minimal_fair_run()
    ftest.ghg_forcing_offset = meinshausen2020(
        np.array([277, 731, 270]).reshape((1, 1, 1, 3)),
        np.array([277, 731, 270]).reshape((1, 1, 1, 3)),
        np.array([1, 1, 1]).reshape((1, 1, 1, 3)),
        np.ones((1, 1, 1, 3)),
        0,
        1,
        2,
        [],
    )
    ftest.run(progress=False)
    forcing_out = ftest.forcing.squeeze()
    np.testing.assert_allclose(forcing_out[1, ...], EXPECTED_RESULTS["no_offset"])

    # now check the results differ if the user-specified offset is different.
    ftest = minimal_fair_run()
    ftest.ghg_forcing_offset = meinshausen2020(
        np.array([277, 0, 0]).reshape((1, 1, 1, 3)),
        np.array([277, 731, 270]).reshape((1, 1, 1, 3)),
        np.array([1, 1, 1]).reshape((1, 1, 1, 3)),
        np.ones((1, 1, 1, 3)),
        0,
        1,
        2,
        [],
    )
    ftest.run(progress=False)
    forcing_out = ftest.forcing.squeeze()
    np.testing.assert_allclose(forcing_out[1, ...], EXPECTED_RESULTS["offset"])


def test_ghg_forcing_offset_second_run():
    # a second run uses the configs as they are then, not as in the first run
    ftest = minimal_fair_run()
    ftest.run(progress=False)
    ftest.species_configs["baseline_concentration"][0, :] = [284, 731, 270]
    ftest.run(progress=False)

    expected = minimal_fair_run()
    expected.species_configs["baseline_concentration"][0, :] = [284, 731, 270]
    expected.run(progress=False)
    np.testing.assert_allclose(ftest.forcing, expected.forcing)

    # an offset provided between runs is kept
    offset = 2 * expected.ghg_forcing_offset
    ftest.ghg_forcing_offset = offset.copy()
    ftest.run(progress=False)
    np.testing.assert_array_equal(ftest.ghg_forcing_offset, offset)

    # and so is one changed in place
    expected.ghg_forcing_offset *= 2
    expected.run(progress=False)
    np.testing.assert_array_equal(expected.ghg_forcing_offset, offset)


def test_ghg_forcing_offset_second_run_with_non_ghgs():
    # the offset is NaN for species which are not greenhouse gases
    species, properties = read_properties()
    ftest = FAIR()
    ftest.define_time(1750, 1752, 1)
    ftest.define_scenarios(["test"])
    ftest.define_configs(["test"])
    ftest.define_species(species, properties)
    ftest.allocate()
    ftest.fill_species_configs()
    ftest.climate_configs["ocean_heat_capacity"][0, :] = [2.9, 11, 73]
    ftest.climate_configs["ocean_heat_transfer"][0, :] = [0.66, 2.6, 0.61]
    ftest.climate_configs["deep_ocean_efficacy"][0] = 1.13
    ftest.climate_configs["gamma_autocorrelation"][0] = 3.5
    ftest.climate_configs["sigma_xi"][0] = 0.1
    ftest.climate_configs["sigma_eta"][0] = 0.5
    ftest.climate_configs["forcing_4co2"][0] = 7.4
    ftest.climate_configs["stochastic_run"][0] = False
    ftest.emissions[:] = 0
    ftest.forcing[:] = 0
    ftest.temperature[0] = 0
    ftest.concentration[0] = ftest.species_configs["baseline_concentration"].values
    ftest.cumulative_emissions[0] = 0
    ftest.airborne_emissions[0] = 0
    ftest.run(progress=False, suppress_warnings=True)

    co2 = species.index("CO2")
    before = ftest.ghg_forcing_offset[..., co2].copy()
    ftest.species_configs["baseline_concentration"][0, co2] += 10
    ftest.run(progress=False, suppress_warnings=True)
    assert np.all(ftest.ghg_forcing_offset[..., co2] > before)


def test_calculate_iirf0():
    EXPECTED_RESULTS = np.array([52.35538747, 8.2499551, 65.44969575])
    ftest = minimal_fair_run()
    ftest.calculate_iirf0()
    np.testing.assert_allclose(
        np.squeeze(ftest.species_configs["iirf_0"]), EXPECTED_RESULTS
    )


def test_calculate_g():
    EXPECTED_RESULTS = {
        "g0": np.array([0.01017828826538349, 0.36785516988915923, 0.07675558835522626]),
        "g1": np.array([11.412622431258765, 8.24941081407049, 25.495288175200994]),
    }
    ftest = minimal_fair_run()
    ftest.calculate_g()
    for variable, results in EXPECTED_RESULTS.items():
        np.testing.assert_allclose(np.squeeze(ftest.species_configs[variable]), results)


def test__make_ebms_climate_configs_nan():
    ftest = minimal_fair_run()
    ftest.climate_configs["ocean_heat_transfer"][0, :] = np.nan
    with pytest.raises(ValueError):
        ftest._make_ebms()


def test__make_ebms_stochastic_climate_configs_nan():
    ftest = minimal_fair_run(stochastic_run=True)
    ftest.climate_configs["sigma_eta"][0] = np.nan
    with pytest.raises(ValueError):
        ftest._make_ebms()


def test__check_properties_raise_if_nan():
    for mode in ["emissions", "concentration", "forcing"]:
        ftest = minimal_empty_run(mode=mode)
        with pytest.raises(ValueError):
            ftest._check_properties()
    ftest = minimal_fair_run(temperature_prescribed=True)
    ftest.temperature[:] = np.nan
    with pytest.raises(ValueError):
        ftest._check_properties()


def test_run_runtime_warning():
    # a stochastic run at a long time step used to give a covariance matrix that
    # was not positive semi-definite. It should now run without warnings.
    ftest = minimal_fair_run(stochastic_run=True, timestep=27)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        ftest.run(suppress_warnings=False)
        ftest.run(suppress_warnings=True)
        ftest.run()


def test_to_netcdf():
    ftest = minimal_fair_run()
    with tempfile.TemporaryFile() as tf:
        ftest.to_netcdf(tf)


def test_fill_species_configs_aci_skips():
    f.define_time(2000, 2003, 1)
    f.define_configs(["high"])
    f.define_scenarios(["abrupt"])
    species_properties_filepath = os.path.join(
        HERE, "..", "test_data", "species_configs_properties_ch4.csv"
    )
    species, properties = read_properties(species_properties_filepath)
    f.define_species(species, properties)
    f.allocate()
    f.fill_species_configs(species_properties_filepath)


def test_fill_species_configs_ch4_skips():
    f.define_time(2000, 2003, 1)
    f.define_configs(["high"])
    f.define_scenarios(["abrupt"])
    species_properties_filepath = os.path.join(
        HERE, "..", "test_data", "species_configs_properties_aci.csv"
    )
    species, properties = read_properties(species_properties_filepath)
    f.define_species(species, properties)
    f.allocate()
    f.fill_species_configs(species_properties_filepath)


def test_ghg_method_raise():
    fair_obj = FAIR(ghg_method="Meinshausen2020")
    species = ["CO2 FFI", "CO2 AFOLU", "CO2", "CH4", "N2O"]
    species, properties = read_properties(species=species)
    fair_obj.define_species(species, properties)
    fair_obj.define_time(1750, 2020, 27)
    fair_obj.define_scenarios(["historical"])
    fair_obj.define_configs(["UKESM1-0-LL"])
    fair_obj.allocate()
    fair_obj.climate_configs["ocean_heat_capacity"][0, :] = np.array(
        [2.917300055, 11.28317472, 73.2487238]
    )
    fair_obj.climate_configs["ocean_heat_transfer"][0, :] = np.array(
        [0.65576633, 2.597877675, 0.612933889]
    )
    fair_obj.climate_configs["deep_ocean_efficacy"][0] = 1.133708775
    fair_obj.climate_configs["gamma_autocorrelation"][0] = 3.548407499
    fair_obj.climate_configs["sigma_xi"][0] = 0.439126403 / np.sqrt(27)
    fair_obj.climate_configs["sigma_eta"][0] = 0.497441140 / np.sqrt(27)
    fair_obj.climate_configs["forcing_4co2"][0] = 7.378788155
    fair_obj.climate_configs["stochastic_run"][0] = False
    fair_obj.climate_configs["use_seed"][0] = True
    fair_obj.climate_configs["seed"][0] = 0
    fair_obj.fill_species_configs()
    fair_obj.species_configs["baseline_concentration"][0, :] = [
        np.nan,
        np.nan,
        277,
        731,
        270,
    ]
    fair_obj.species_configs["forcing_reference_concentration"][:] = np.nan
    fair_obj.emissions[:, 0, 0, :] = 0
    fair_obj.forcing[0, 0, 0, :] = 0
    fair_obj.temperature[0, 0, 0, :] = 0
    fair_obj.cumulative_emissions[0, 0, 0, :] = 0
    fair_obj.airborne_emissions[0, 0, 0, :] = 0
    with pytest.raises(ValueError):
        fair_obj.run()


def test_co2_run_mode_incompatible_raise():
    fair_obj = FAIR()
    species = ["CO2"]
    species, properties = read_properties(species=species)
    fair_obj.define_species(species, properties)
    fair_obj.define_time(1750, 2020, 27)
    fair_obj.define_scenarios(["historical"])
    fair_obj.define_configs(["UKESM1-0-LL"])
    fair_obj.allocate()
    fair_obj.climate_configs["ocean_heat_capacity"][0, :] = np.array(
        [2.917300055, 11.28317472, 73.2487238]
    )
    fair_obj.climate_configs["ocean_heat_transfer"][0, :] = np.array(
        [0.65576633, 2.597877675, 0.612933889]
    )
    fair_obj.climate_configs["deep_ocean_efficacy"][0] = 1.133708775
    fair_obj.climate_configs["gamma_autocorrelation"][0] = 3.548407499
    fair_obj.climate_configs["sigma_xi"][0] = 0.439126403 / np.sqrt(27)
    fair_obj.climate_configs["sigma_eta"][0] = 0.497441140 / np.sqrt(27)
    fair_obj.climate_configs["forcing_4co2"][0] = 7.378788155
    fair_obj.climate_configs["stochastic_run"][0] = False
    fair_obj.climate_configs["use_seed"][0] = True
    fair_obj.climate_configs["seed"][0] = 0
    fair_obj.fill_species_configs()
    fair_obj.species_configs["baseline_concentration"][0, :] = [277]
    fair_obj.species_configs["forcing_reference_concentration"][0, :] = [277]
    fair_obj.emissions[:, 0, 0, :] = 0
    fair_obj.forcing[0, 0, 0, :] = 0
    fair_obj.temperature[0, 0, 0, :] = 0
    fair_obj.cumulative_emissions[0, 0, 0, :] = 0
    fair_obj.airborne_emissions[0, 0, 0, :] = 0
    with pytest.raises(ValueError):
        fair_obj.run()


def test_landuse_run_mode_incompatible_raise():
    fair_obj = FAIR()
    species = ["Land use albedo"]
    species, properties = read_properties(species=species)
    fair_obj.define_species(species, properties)
    fair_obj.define_time(1750, 2020, 27)
    fair_obj.define_scenarios(["historical"])
    fair_obj.define_configs(["UKESM1-0-LL"])
    fair_obj.allocate()
    fair_obj.climate_configs["ocean_heat_capacity"][0, :] = np.array(
        [2.917300055, 11.28317472, 73.2487238]
    )
    fair_obj.climate_configs["ocean_heat_transfer"][0, :] = np.array(
        [0.65576633, 2.597877675, 0.612933889]
    )
    fair_obj.climate_configs["deep_ocean_efficacy"][0] = 1.133708775
    fair_obj.climate_configs["gamma_autocorrelation"][0] = 3.548407499
    fair_obj.climate_configs["sigma_xi"][0] = 0.439126403 / np.sqrt(27)
    fair_obj.climate_configs["sigma_eta"][0] = 0.497441140 / np.sqrt(27)
    fair_obj.climate_configs["forcing_4co2"][0] = 7.378788155
    fair_obj.climate_configs["stochastic_run"][0] = False
    fair_obj.climate_configs["use_seed"][0] = True
    fair_obj.climate_configs["seed"][0] = 0
    fair_obj.fill_species_configs()
    fair_obj.forcing[0, 0, 0, :] = 0
    fair_obj.temperature[0, 0, 0, :] = 0
    with pytest.raises(ValueError):
        fair_obj.run()


def test_thornhill_raises():
    fair_obj = FAIR(ch4_method="thornhill2021")
    species = ["Equivalent effective stratospheric chlorine", "Ozone"]
    species, properties = read_properties(species=species)
    fair_obj.define_species(species, properties)
    fair_obj.define_time(1750, 2020, 27)
    fair_obj.define_scenarios(["historical"])
    fair_obj.define_configs(["UKESM1-0-LL"])
    fair_obj.allocate()
    fair_obj.climate_configs["ocean_heat_capacity"][0, :] = np.array(
        [2.917300055, 11.28317472, 73.2487238]
    )
    fair_obj.climate_configs["ocean_heat_transfer"][0, :] = np.array(
        [0.65576633, 2.597877675, 0.612933889]
    )
    fair_obj.climate_configs["deep_ocean_efficacy"][0] = 1.133708775
    fair_obj.climate_configs["gamma_autocorrelation"][0] = 3.548407499
    fair_obj.climate_configs["sigma_xi"][0] = 0.439126403 / np.sqrt(27)
    fair_obj.climate_configs["sigma_eta"][0] = 0.497441140 / np.sqrt(27)
    fair_obj.climate_configs["forcing_4co2"][0] = 7.378788155
    fair_obj.climate_configs["stochastic_run"][0] = False
    fair_obj.climate_configs["use_seed"][0] = True
    fair_obj.climate_configs["seed"][0] = 0
    fair_obj.fill_species_configs()
    fair_obj.species_configs["baseline_concentration"][0, :] = [277]
    fair_obj.species_configs["forcing_reference_concentration"][0, :] = [277]
    fair_obj.forcing[0, 0, 0, :] = 0
    fair_obj.temperature[0, 0, 0, :] = 0
    fair_obj.cumulative_emissions[0, 0, 0, :] = 0
    fair_obj.airborne_emissions[0, 0, 0, :] = 0
    with pytest.raises(ValueError):
        fair_obj.run()


def test_meinshausen_raises():
    fair_obj = FAIR(ghg_method="Meinshausen2020")
    species = ["CO2", "CH4", "N2O"]
    species, properties = read_properties(species=species)
    properties["CO2"]["input_mode"] = "forcing"
    fair_obj.define_species(species, properties)
    fair_obj.define_time(1750, 2020, 27)
    fair_obj.define_scenarios(["historical"])
    fair_obj.define_configs(["UKESM1-0-LL"])
    fair_obj.allocate()
    fair_obj.climate_configs["ocean_heat_capacity"][0, :] = np.array(
        [2.917300055, 11.28317472, 73.2487238]
    )
    fair_obj.climate_configs["ocean_heat_transfer"][0, :] = np.array(
        [0.65576633, 2.597877675, 0.612933889]
    )
    fair_obj.climate_configs["deep_ocean_efficacy"][0] = 1.133708775
    fair_obj.climate_configs["gamma_autocorrelation"][0] = 3.548407499
    fair_obj.climate_configs["sigma_xi"][0] = 0.439126403 / np.sqrt(27)
    fair_obj.climate_configs["sigma_eta"][0] = 0.497441140 / np.sqrt(27)
    fair_obj.climate_configs["forcing_4co2"][0] = 7.378788155
    fair_obj.climate_configs["stochastic_run"][0] = False
    fair_obj.climate_configs["use_seed"][0] = True
    fair_obj.climate_configs["seed"][0] = 0
    fair_obj.fill_species_configs()
    fair_obj.species_configs["baseline_concentration"][0, :] = [277, 731, 270]
    fair_obj.species_configs["forcing_reference_concentration"][0, :] = [277, 731, 270]
    fair_obj.emissions[:, 0, 0, :] = 0
    fair_obj.forcing[:, 0, 0, :] = 0
    fair_obj.temperature[0, 0, 0, :] = 0
    fair_obj.cumulative_emissions[0, 0, 0, :] = 0
    fair_obj.airborne_emissions[0, 0, 0, :] = 0
    with pytest.raises(ValueError):
        fair_obj.run()


def test_myhre_raises():
    fair_obj = FAIR(ghg_method="Myhre1998")
    species = ["CH4"]
    species, properties = read_properties(species=species)
    fair_obj.define_species(species, properties)
    fair_obj.define_time(1750, 2020, 27)
    fair_obj.define_scenarios(["historical"])
    fair_obj.define_configs(["UKESM1-0-LL"])
    fair_obj.allocate()
    fair_obj.climate_configs["ocean_heat_capacity"][0, :] = np.array(
        [2.917300055, 11.28317472, 73.2487238]
    )
    fair_obj.climate_configs["ocean_heat_transfer"][0, :] = np.array(
        [0.65576633, 2.597877675, 0.612933889]
    )
    fair_obj.climate_configs["deep_ocean_efficacy"][0] = 1.133708775
    fair_obj.climate_configs["gamma_autocorrelation"][0] = 3.548407499
    fair_obj.climate_configs["sigma_xi"][0] = 0.439126403 / np.sqrt(27)
    fair_obj.climate_configs["sigma_eta"][0] = 0.497441140 / np.sqrt(27)
    fair_obj.climate_configs["forcing_4co2"][0] = 7.378788155
    fair_obj.climate_configs["stochastic_run"][0] = False
    fair_obj.climate_configs["use_seed"][0] = True
    fair_obj.climate_configs["seed"][0] = 0
    fair_obj.fill_species_configs()
    fair_obj.species_configs["baseline_concentration"][0, :] = [731]
    fair_obj.species_configs["forcing_reference_concentration"][0, :] = [731]
    fair_obj.emissions[:, 0, 0, :] = 0
    fair_obj.forcing[:, 0, 0, :] = 0
    fair_obj.temperature[0, 0, 0, :] = 0
    fair_obj.cumulative_emissions[0, 0, 0, :] = 0
    fair_obj.airborne_emissions[0, 0, 0, :] = 0
    with pytest.raises(ValueError):
        fair_obj.run()


def test_run_forcing_driven():
    ftest = minimal_fair_run(mode="forcing")
    fill(ftest.forcing, 0)
    ftest.run()


def test_run_forcing_driven_warns_on_forcing_scale():
    ftest = minimal_fair_run(mode="forcing")
    fill(ftest.forcing, 0)
    ftest.species_configs["forcing_scale"].loc[dict(specie="CH4")] = 0.5
    with pytest.warns(UserWarning, match="forcing_scale for CH4"):
        ftest.run(progress=False)
    ftest.species_configs["forcing_scale"].loc[dict(specie="CH4")] = 1
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        ftest.run(progress=False)


def test_run_temperature_prescribed():
    ftest = minimal_fair_run(temperature_prescribed=True)
    fill(ftest.temperature, 0)
    ftest.run()


def test_forcing_scale_does_not_affect_erfari():
    """Regression test for #168.

    Scaling the direct forcing of an emitted species or greenhouse gas should not
    scale its contribution to aerosol-radiation interactions.
    """
    ari = "Aerosol-radiation interactions"

    def run(scale):
        # prescribed temperature removes climate feedbacks on gas lifetimes
        fair_obj = FAIR(temperature_prescribed=True, ghg_method="leach2021")
        species, properties = read_properties(species=["CH4", "Sulfur", ari])
        fair_obj.define_species(species, properties)
        fair_obj.define_time(2000, 2005, 1)
        fair_obj.define_scenarios(["test"])
        fair_obj.define_configs(["test"])
        fair_obj.allocate()
        fair_obj.fill_species_configs()
        for specie in ["CH4", "Sulfur"]:
            fair_obj.species_configs["forcing_scale"].loc[dict(specie=specie)] = scale
        fill(fair_obj.emissions, 500, specie="CH4")
        fill(fair_obj.emissions, 100, specie="Sulfur")
        fill(fair_obj.temperature, 0)
        fill(fair_obj.forcing, 0)
        fill(fair_obj.concentration, 729.2, specie="CH4")
        fill(fair_obj.cumulative_emissions, 0)
        fill(fair_obj.airborne_emissions, 0)
        fair_obj.run(progress=False)
        return fair_obj.forcing

    unscaled = run(1)
    scaled = run(1.5)

    # the scaling does apply to the direct forcing of the greenhouse gas
    np.testing.assert_allclose(
        scaled.sel(specie="CH4"), 1.5 * unscaled.sel(specie="CH4")
    )
    assert np.all(unscaled.sel(specie=ari)[1:] != 0)
    np.testing.assert_array_equal(scaled.sel(specie=ari), unscaled.sel(specie=ari))


@pytest.mark.parametrize("stochastic_run", [False, True])
def test_energy_is_conserved(stochastic_run):
    ftest = minimal_fair_run(stochastic_run=stochastic_run, timestep=1)
    ftest.species_configs["forcing_efficacy"][:] = 0.6
    initialise(ftest.ocean_heat_content_change, 1e22)
    ftest.run(progress=False)

    joules_per_wm2_yr = 4 * np.pi * earth_radius**2 * seconds_per_year
    heat_in_layers = (
        ftest.temperature.data * ftest.climate_configs["ocean_heat_capacity"].data
    ).sum(axis=-1) * joules_per_wm2_yr
    np.testing.assert_allclose(
        ftest.ocean_heat_content_change.data, 1e22 + heat_in_layers
    )
    np.testing.assert_allclose(
        1e22 + np.cumsum(ftest.toa_imbalance.data, axis=0) * joules_per_wm2_yr,
        ftest.ocean_heat_content_change.data,
    )


def test_imbalance_vanishes_at_equilibrium_with_efficacy():
    ftest = minimal_empty_run(mode="forcing", timestep=1)
    ftest.define_time(0, 3000, 1)
    ftest.allocate()
    ftest.climate_configs["ocean_heat_capacity"][0, :] = [3, 11, 73]
    ftest.climate_configs["ocean_heat_transfer"][0, :] = [1.2, 2.0, 0.7]
    ftest.climate_configs["deep_ocean_efficacy"][0] = 1.3
    ftest.climate_configs["gamma_autocorrelation"][0] = 2
    ftest.climate_configs["stochastic_run"][0] = False
    ftest.climate_configs["forcing_4co2"][0] = 7.4
    ftest.fill_species_configs()
    ftest.species_configs["forcing_efficacy"][:] = 0.6
    fill(ftest.forcing, 1)
    initialise(ftest.temperature, 0)
    ftest.run(progress=False)

    np.testing.assert_allclose(ftest.toa_imbalance[-1], 0, atol=1e-4)


def test_run_does_not_warn_on_solar_and_volcanic_forcing_scale():
    fair_obj = FAIR()
    species, properties = read_properties(species=["Solar", "Volcanic"])
    fair_obj.define_species(species, properties)
    fair_obj.define_time(1750, 1753, 1)
    fair_obj.define_scenarios(["test"])
    fair_obj.define_configs(["test"])
    fair_obj.allocate()
    fair_obj.fill_species_configs()
    fill(fair_obj.species_configs["forcing_scale"], 0.5)
    fill(fair_obj.climate_configs["ocean_heat_capacity"], [3, 11, 73], config="test")
    fill(fair_obj.climate_configs["ocean_heat_transfer"], [1.2, 2, 0.7], config="test")
    fill(fair_obj.climate_configs["deep_ocean_efficacy"], 1.1)
    fill(fair_obj.climate_configs["gamma_autocorrelation"], 2)
    fill(fair_obj.climate_configs["stochastic_run"], False)
    fill(fair_obj.climate_configs["forcing_4co2"], 7.4)
    fill(fair_obj.forcing, 0)
    fill(fair_obj.temperature, 0)

    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        fair_obj.run(progress=False)


def _land_use_fair(species, properties):
    f = FAIR()
    f.define_time(1750, 1760, 1)
    f.define_scenarios(["historical"])
    f.define_configs(["default"])
    f.define_species(species, properties)
    f.allocate()
    f.fill_species_configs()
    fill(f.climate_configs["ocean_heat_capacity"], [2.9, 11.3, 73.2])
    fill(f.climate_configs["ocean_heat_transfer"], [0.66, 2.6, 0.61])
    fill(f.climate_configs["deep_ocean_efficacy"], 1.1)
    fill(f.climate_configs["forcing_4co2"], 7.4)
    fill(f.climate_configs["stochastic_run"], False)
    return f


def test_multiple_land_use_species():
    species, properties = read_properties(
        species=["CO2 AFOLU", "Land use albedo", "Irrigation"]
    )
    f = _land_use_fair(species, properties)
    fill(f.emissions, 1, specie="CO2 AFOLU")
    fill(f.forcing, -0.05, specie="Irrigation")
    initialise(f.forcing, 0)
    initialise(f.temperature, 0)
    initialise(f.cumulative_emissions, 0)
    f.run(progress=False)

    coefficient = f.species_configs["land_use_cumulative_emissions_to_forcing"].sel(
        config="default", specie="CO2 AFOLU"
    )
    np.testing.assert_allclose(
        f.forcing.sel(specie="Land use albedo")[-1, 0, 0], 10 * coefficient
    )
    np.testing.assert_allclose(f.forcing.sel(specie="Irrigation")[1:], -0.05)
    np.testing.assert_allclose(f.forcing_sum[-1], 10 * coefficient - 0.05)


def test_multiple_calculated_land_use_raises():
    species, properties = read_properties(species=["Land use albedo", "Irrigation"])
    properties["Irrigation"]["input_mode"] = "calculated"
    with pytest.raises(ValueError):
        _land_use_fair(species, properties)


def test_calculated_co2_emissions_warns():
    species, properties = read_properties(species=["CO2 FFI", "CO2 AFOLU", "CO2"])
    f = FAIR(ghg_method="myhre1998")
    f.define_time(1750, 1760, 1)
    f.define_scenarios(["historical"])
    f.define_configs(["default"])
    f.define_species(species, properties)
    f.allocate()
    f.fill_species_configs()
    fill(f.climate_configs["ocean_heat_capacity"], [2.9, 11.3, 73.2])
    fill(f.climate_configs["ocean_heat_transfer"], [0.66, 2.6, 0.61])
    fill(f.climate_configs["deep_ocean_efficacy"], 1.1)
    fill(f.climate_configs["forcing_4co2"], 7.4)
    fill(f.climate_configs["stochastic_run"], False)
    fill(f.emissions, 10, specie="CO2 FFI")
    fill(f.emissions, 1, specie="CO2 AFOLU")
    initialise(f.concentration, 278.3)
    initialise(f.forcing, 0)
    initialise(f.temperature, 0)
    initialise(f.cumulative_emissions, 0)
    initialise(f.airborne_emissions, 0)

    # no warning on a first run, or when rerunning after changing the inputs
    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        f.run(progress=False)
        fill(f.emissions, 20, specie="CO2 FFI")
        f.run(progress=False)

    fill(f.emissions, 5, specie="CO2")
    with pytest.warns(UserWarning, match="emissions set for CO2 will be ignored"):
        f.run(progress=False)


def test_optional_species_configs_read_from_file(tmp_path):
    df = pd.read_csv(DEFAULT_SPECIES_CONFIG_FILE, index_col=0)
    df.loc["CH4", "ch4_soil_lifetime"] = 150
    path = tmp_path / "species_configs.csv"
    df.to_csv(path)
    species, properties = read_properties(species=["CH4", "N2O"])
    f = FAIR()
    f.define_time(1750, 1760, 1)
    f.define_scenarios(["historical"])
    f.define_configs(["default"])
    f.define_species(species, properties)
    f.allocate()
    f.fill_species_configs(path)

    lifetime = f.species_configs["ch4_soil_lifetime"].sel(config="default")
    assert lifetime.sel(specie="CH4") == 150
    # an empty cell keeps the default
    assert lifetime.sel(specie="N2O") == np.inf


def test_concentration_driven_co2_does_not_warn_on_emissions():
    species, properties = read_properties(species=["CO2 FFI", "CO2 AFOLU", "CO2"])
    properties["CO2"]["input_mode"] = "concentration"
    f = FAIR(ghg_method="myhre1998")
    f.define_time(1750, 1760, 1)
    f.define_scenarios(["historical"])
    f.define_configs(["default"])
    f.define_species(species, properties)
    f.allocate()
    f.fill_species_configs()
    fill(f.climate_configs["ocean_heat_capacity"], [2.9, 11.3, 73.2])
    fill(f.climate_configs["ocean_heat_transfer"], [0.66, 2.6, 0.61])
    fill(f.climate_configs["deep_ocean_efficacy"], 1.1)
    fill(f.climate_configs["forcing_4co2"], 7.4)
    fill(f.climate_configs["stochastic_run"], False)
    fill(f.emissions, 10, specie="CO2 FFI")
    fill(f.emissions, 1, specie="CO2 AFOLU")
    # these are diagnosed from concentrations, so there is nothing to warn about
    fill(f.emissions, 5, specie="CO2")
    fill(f.concentration, 300, specie="CO2")
    initialise(f.forcing, 0)
    initialise(f.temperature, 0)
    initialise(f.cumulative_emissions, 0)
    initialise(f.airborne_emissions, 0)

    with warnings.catch_warnings():
        warnings.simplefilter("error", UserWarning)
        f.run(progress=False)
