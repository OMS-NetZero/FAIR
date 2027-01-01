"""Tests of natural emissions, budgets from zero concentration and CH4 sinks."""

import numpy as np
import pytest

from fair import FAIR
from fair.interface import fill, initialise
from fair.io import read_properties

SPECIES = ["CH4", "N2O"]
C0 = np.array([729.2, 270.1])
NYEARS = 100


def run(budget=False, mode="emissions", ch4_method="leach2021", configs=None, **setup):
    """Run CH4 and N2O, as perturbations or (budget=True) from zero concentration.

    In a budget run, natural emissions default to those that hold C0 in a steady state.
    """
    # leach2021 forcing does not need CO2 to be present
    f = FAIR(ch4_method=ch4_method, ghg_method="leach2021", temperature_prescribed=True)
    f.define_time(1750, 1750 + NYEARS, 1)
    f.define_scenarios(["test"])
    f.define_configs(["a"])
    species, properties = read_properties(species=SPECIES)
    for specie in species:
        properties[specie]["input_mode"] = mode
    f.define_species(species, properties)
    f.allocate()
    f.fill_species_configs()
    fill(f.temperature, setup.get("temperature", 0))
    initialise(f.forcing, 0)
    initialise(f.cumulative_emissions, 0)
    for i, specie in enumerate(SPECIES):
        sc = f.species_configs
        fill(sc["baseline_concentration"], C0[i], specie=specie)
        fill(sc["forcing_reference_concentration"], C0[i], specie=specie)
        fill(sc["baseline_emissions"], 0, specie=specie)
        fill(sc["ch4_lifetime_chemical_sensitivity"], 0, specie=specie)
        # constant lifetime
        fill(sc["iirf_airborne"], 0, specie=specie)
    fill(f.species_configs["lifetime_temperature_sensitivity"], 0)
    f.concentration[:] = C0
    cpe = f.species_configs["concentration_per_emission"].data
    burden = 0
    if budget:
        burden = C0 / cpe
        lifetime = f.species_configs["unperturbed_lifetime"].data[0, :, 0]
        fill(f.species_configs["concentration_offset"], 0)
        for i, specie in enumerate(SPECIES):
            fill(
                f.species_configs["natural_emissions"],
                setup.get("natural", burden / lifetime)[i],
                specie=specie,
            )
    for name, (specie, value) in (configs or {}).items():
        fill(f.species_configs[name], value, specie=specie)
    f.airborne_emissions[0] = burden * np.ones((1, 1, 2))
    f.gas_partitions[:] = 0
    f.gas_partitions[..., 0] = burden * np.ones((1, 1, 2))
    if mode == "emissions":
        anthropogenic = setup.get("emissions", np.array([200.0, 5.0]))
        f.emissions[:] = anthropogenic * np.ones((NYEARS, 1, 1, 2))
    else:
        f.concentration[1:] = setup["concentration"]
    f.run(progress=False)
    return f


def test_budget_from_zero_matches_perturbation():
    perturbation = run()
    budget = run(budget=True)
    np.testing.assert_allclose(budget.concentration, perturbation.concentration)
    np.testing.assert_allclose(budget.forcing, perturbation.forcing, atol=1e-10)


def test_lifetime_feedback_uses_burden_above_baseline():
    # N2O's lifetime depends on its airborne burden, which must exclude the baseline:
    # with natural emissions only, nothing should change
    feedback = {"iirf_airborne": ("N2O", -0.0065)}
    budget = run(budget=True, configs=feedback, emissions=np.array([0.0, 0.0]))
    np.testing.assert_allclose(budget.alpha_lifetime[..., 1][:NYEARS], 1, rtol=1e-3)
    np.testing.assert_allclose(budget.concentration[..., 1], C0[1], rtol=1e-3)


@pytest.mark.parametrize(
    "ch4_method", ["leach2021", "thornhill2021", "thornhill2021-exp"]
)
def test_other_ch4_sinks_add_to_oh_loss(ch4_method):
    sinks = {
        "ch4_soil_lifetime": ("CH4", 160),
        "ch4_stratosphere_lifetime": ("CH4", 140),
        "ch4_chlorine_lifetime": ("CH4", 800),
    }
    without = run(ch4_method=ch4_method)
    with_sinks = run(ch4_method=ch4_method, configs=sinks)
    tau_oh = without.species_configs["unperturbed_lifetime"].data[0, 0, 0]
    alpha_oh = without.alpha_lifetime.data[0, 0, 0, 0]
    expected = 1 / (1 / (alpha_oh * tau_oh) + 1 / 160 + 1 / 140 + 1 / 800)
    np.testing.assert_allclose(
        with_sinks.alpha_lifetime.data[0, 0, 0, 0] * tau_oh, expected
    )
    assert np.all(
        with_sinks.concentration[-1, ..., 0] < without.concentration[-1, ..., 0]
    )


def test_natural_emissions_temperature_sensitivity():
    reference = run(budget=True, temperature=2.0)
    sensitive = run(
        budget=True,
        temperature=2.0,
        configs={"natural_emissions_temperature_sensitivity": ("CH4", 0.05)},
    )
    # 10% more natural CH4: the same as adding it to the anthropogenic emissions
    natural = reference.species_configs["natural_emissions"].data[0, 0]
    equivalent = run(
        budget=True,
        temperature=2.0,
        emissions=np.array([200.0 + 0.1 * natural, 5.0]),
    )
    np.testing.assert_allclose(sensitive.concentration, equivalent.concentration)


def test_natural_emissions_concentration_sensitivity():
    # natural CH4 responds to N2O, above baseline_concentration only
    reference = run(budget=True)
    sensitive = run(
        budget=True,
        configs={"ch4_natural_emissions_sensitivity": ("N2O", 0.001)},
    )
    np.testing.assert_allclose(
        sensitive.concentration[1, ..., 0], reference.concentration[1, ..., 0]
    )
    assert np.all(
        sensitive.concentration[-1, ..., 0] > reference.concentration[-1, ..., 0]
    )
    np.testing.assert_allclose(
        sensitive.concentration[..., 1], reference.concentration[..., 1]
    )


def test_concentration_driven_budget_gives_non_natural_emissions():
    forward = run(budget=True)
    inverse = run(
        budget=True, mode="concentration", concentration=forward.concentration[1:]
    )
    np.testing.assert_allclose(inverse.emissions, forward.emissions)


def test_initial_burden_must_match_offset():
    with pytest.raises(ValueError, match="concentration_offset"):
        f = run(budget=True)
        f.airborne_emissions[0] = 0
        f.run(progress=False)


def test_natural_emissions_do_not_fall_below_zero():
    # a scaling of 1 - 0.5 * 4 = -1 would turn the natural source into a sink
    clipped = run(
        budget=True,
        temperature=-4.0,
        configs={"natural_emissions_temperature_sensitivity": ("CH4", 0.5)},
    )
    # zero natural CH4: the same as taking all of it off the anthropogenic emissions
    natural = clipped.species_configs["natural_emissions"].data[0, 0]
    equivalent = run(
        budget=True, temperature=-4.0, emissions=np.array([200.0 - natural, 5.0])
    )
    np.testing.assert_allclose(clipped.concentration, equivalent.concentration)
