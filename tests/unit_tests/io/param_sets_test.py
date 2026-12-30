"""Module for testing fill_from functions."""

import os

import numpy as np
import pandas as pd
import pytest

from fair import FAIR
from fair.io import read_properties

EMISSIONS_PATH = os.path.join(
    os.path.dirname(os.path.realpath(__file__)), "..", "..", "test_data", "fill_from"
)
PARAMS_FILE = os.path.join(
    os.path.dirname(os.path.realpath(__file__)),
    "..",
    "..",
    "..",
    "examples",
    "data",
    "importing-data",
    "calibrated_constrained_parameters.csv",
)


def minimal_problem_def(configs=["one", "two", "three"]):
    fair_obj = FAIR()
    species, properties = read_properties(species=["CO2"])
    properties["CO2"]["input_mode"] = "emissions"
    fair_obj.define_species(species, properties)
    fair_obj.define_time(1750, 1753, 1)
    fair_obj.define_scenarios(["test"])
    fair_obj.define_configs(configs)
    fair_obj.allocate()
    return fair_obj


def test_override_defaults():
    f = minimal_problem_def()
    f.fill_from_csv(
        emissions_file=os.path.join(EMISSIONS_PATH, "minimal-emissions.csv")
    )
    f.fill_species_configs()
    f.override_defaults(PARAMS_FILE)

    # "four" is not in the configs file, so should raise an error
    f = minimal_problem_def(configs=["four"])
    f.fill_from_csv(
        emissions_file=os.path.join(EMISSIONS_PATH, "minimal-emissions.csv")
    )
    f.fill_species_configs()
    with pytest.raises(KeyError):
        f.override_defaults(PARAMS_FILE)


def test_override_defaults_values(tmp_path):
    # the file has configs in a different order to the model, and one extra
    filename = tmp_path / "params.csv"
    pd.DataFrame(
        {
            "deep_ocean_efficacy": [1.1, 1.2, 1.3],
            "ocean_heat_capacity[1]": [11, 12, 13],
            "stochastic_run": [True, False, True],
            "seed": [101, 102, 103],
            "forcing_scale[CO2]": [0.5, 0.6, 0.7],
            "forcing_scale[CH4]": [2, 3, 4],  # CH4 is not in this run
            "iirf_airborne[CO2]": [0.01, 0.02, 0.03],
            "forcing_efficacy": [0.8, 0.9, 1.0],  # no index: applies to all species
            "partition_fraction[CO2]": [0.1, 0.2, 0.25],  # applies to all gas boxes
        },
        index=pd.Index(["one", "two", "three"], name="config"),
    ).to_csv(filename)

    f = minimal_problem_def(configs=["three", "one"])
    f.fill_species_configs()
    f.override_defaults(filename)

    climate = f.climate_configs
    species = f.species_configs.sel(specie="CO2")
    np.testing.assert_array_equal(climate["deep_ocean_efficacy"], [1.3, 1.1])
    np.testing.assert_array_equal(climate["ocean_heat_capacity"].sel(layer=1), [13, 11])
    assert np.all(np.isnan(climate["ocean_heat_capacity"].sel(layer=[0, 2])))
    np.testing.assert_array_equal(climate["stochastic_run"], [True, True])
    np.testing.assert_array_equal(climate["seed"], [103, 101])
    np.testing.assert_array_equal(species["forcing_scale"], [0.7, 0.5])
    np.testing.assert_array_equal(species["iirf_airborne"], [0.03, 0.01])
    np.testing.assert_array_equal(species["forcing_efficacy"], [1.0, 0.8])
    np.testing.assert_array_equal(
        species["partition_fraction"], [[0.25] * 4, [0.1] * 4]
    )


@pytest.mark.parametrize(
    "column, error",
    [("not_a_parameter", KeyError), ("deep_ocean_efficacy[0]", ValueError)],
)
def test_override_defaults_bad_column(tmp_path, column, error):
    filename = tmp_path / "params.csv"
    pd.DataFrame({column: [1]}, index=pd.Index(["one"], name="config")).to_csv(filename)

    f = minimal_problem_def(configs=["one"])
    f.fill_species_configs()
    with pytest.raises(error):
        f.override_defaults(filename)
