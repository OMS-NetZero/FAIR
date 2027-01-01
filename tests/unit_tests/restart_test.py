import numpy as np

from fair import FAIR
from fair.interface import initialise


def _run(forcing, temperature=0, stochastic_forcing=None):
    f = FAIR()
    f.define_time(0, len(forcing) - 1, 1)
    f.define_scenarios(["s"])
    f.define_configs(["c"])
    f.define_species(
        ["Volcanic"],
        {
            "Volcanic": {
                "type": "volcanic",
                "input_mode": "forcing",
                "greenhouse_gas": False,
                "aerosol_chemistry_from_emissions": False,
                "aerosol_chemistry_from_concentration": False,
            }
        },
    )
    f.allocate()
    f.fill_species_configs()
    f.forcing[:, 0, 0, 0] = forcing
    f.climate_configs["ocean_heat_capacity"][:] = [5, 20, 100]
    f.climate_configs["ocean_heat_transfer"][:] = [1.1, 1.6, 0.9]
    f.climate_configs["deep_ocean_efficacy"][:] = 1.1
    initialise(f.temperature, temperature)
    if stochastic_forcing is not None:
        initialise(f.stochastic_forcing, stochastic_forcing)
    f.run(progress=False)
    return f


def test_restart_continues_the_run():
    forcing = np.sin(np.arange(21) / 3) + 0.5
    full = _run(forcing)
    part = _run(
        forcing[10:],
        temperature=full.temperature[10, 0, 0, :].values,
        stochastic_forcing=full.stochastic_forcing[10, 0, 0].item(),
    )
    np.testing.assert_allclose(part.temperature, full.temperature[10:])
    np.testing.assert_allclose(part.stochastic_forcing, full.stochastic_forcing[10:])
