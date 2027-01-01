"""Tests of the emissions_scaling species config."""

import numpy as np
import pandas as pd
import pytest

from fair import FAIR
from fair.interface import fill, initialise
from fair.io import read_properties

SPECIES = ["CO2 FFI", "CO2 AFOLU", "CO2", "CF4", "Sulfur"]
SCALING = {"CO2 FFI": 1.1, "CO2 AFOLU": 0.7, "CF4": 0.8, "Sulfur": 1.3}
NYEARS = 50


def setup(mode="emissions"):
    """Two configs, emissions rising from a non-zero baseline."""
    f = FAIR(ghg_method="leach2021", temperature_prescribed=True)
    f.define_time(1750, 1750 + NYEARS, 1)
    f.define_scenarios(["test"])
    f.define_configs(["a", "b"])
    species, properties = read_properties(species=SPECIES)
    if mode == "concentration":
        properties["CF4"]["input_mode"] = "concentration"
    f.define_species(species, properties)
    f.allocate()
    f.fill_species_configs()
    ramp = np.linspace(1, 10, NYEARS)[:, None, None]
    for specie in ["CO2 FFI", "CO2 AFOLU", "CF4", "Sulfur"]:
        fill(f.emissions, ramp * np.ones((NYEARS, 1, 2)), specie=specie)
        fill(f.species_configs["baseline_emissions"], 1, specie=specie)
    fill(f.temperature, 0)
    initialise(f.forcing, 0)
    initialise(f.cumulative_emissions, 0)
    initialise(f.airborne_emissions, 0)
    initialise(f.concentration, f.species_configs["baseline_concentration"])
    return f


def test_default_is_one():
    f = setup()
    np.testing.assert_array_equal(f.species_configs["emissions_scaling"], 1)


def test_same_as_scaling_the_inputs():
    scaled = setup()
    by_hand = setup()
    for specie, value in SCALING.items():
        # a different factor in each config
        factors = [value, 2 * value]
        scaled.species_configs["emissions_scaling"].loc[dict(specie=specie)] = factors
        for i, config in enumerate(["a", "b"]):
            by_hand.emissions.loc[dict(specie=specie, config=config)] *= factors[i]
            by_hand.species_configs["baseline_emissions"].loc[
                dict(specie=specie, config=config)
            ] *= factors[i]
    prescribed = scaled.emissions.loc[dict(specie="CF4")].values.copy()
    scaled.run(progress=False)
    by_hand.run(progress=False)
    for name in [
        "concentration",
        "forcing",
        "airborne_emissions",
        "cumulative_emissions",
    ]:
        np.testing.assert_allclose(getattr(scaled, name), getattr(by_hand, name))
    # the emissions provided are not changed
    np.testing.assert_array_equal(scaled.emissions.loc[dict(specie="CF4")], prescribed)


def test_running_twice_gives_the_same():
    f = setup()
    fill(f.species_configs["emissions_scaling"], 1.5, specie="CF4")
    f.run(progress=False)
    first = f.concentration.values.copy()
    # gas_partitions holds the end state of the last run
    f.gas_partitions[:] = 0
    f.run(progress=False)
    np.testing.assert_allclose(f.concentration, first)


def test_concentration_driven_diagnoses_unscaled_emissions():
    forward = setup()
    fill(forward.species_configs["emissions_scaling"], 0.8, specie="CF4")
    forward.run(progress=False)
    inverse = setup(mode="concentration")
    fill(inverse.species_configs["emissions_scaling"], 0.8, specie="CF4")
    inverse.concentration.loc[dict(specie="CF4")] = forward.concentration.loc[
        dict(specie="CF4")
    ]
    inverse.run(progress=False)
    np.testing.assert_allclose(
        inverse.emissions.loc[dict(specie="CF4")],
        forward.emissions.loc[dict(specie="CF4")],
    )


def test_read_from_override_file(tmp_path):
    f = setup()
    path = tmp_path / "configs.csv"
    pd.DataFrame({"emissions_scaling[CF4]": [0.8, 0.9]}, index=["a", "b"]).to_csv(path)
    f.override_defaults(path)
    np.testing.assert_allclose(
        f.species_configs["emissions_scaling"].loc[dict(specie="CF4")], [0.8, 0.9]
    )


def test_zero_scaling_of_concentration_driven_species_raises():
    f = setup(mode="concentration")
    fill(f.species_configs["emissions_scaling"], 0, specie="CF4")
    fill(f.concentration, 100, specie="CF4")
    with pytest.raises(ValueError, match="emissions_scaling must be non-zero"):
        f.run(progress=False)
