"""Methods for filling species and climate config parameters in."""

import pandas as pd
import xarray as xr

from ..interface import fill

energy_balance_parameters = [
    "gamma_autocorrelation",
    "ocean_heat_capacity",
    "ocean_heat_transfer",
    "deep_ocean_efficacy",
    "sigma_eta",
    "sigma_xi",
    "forcing_4co2",
    "seed",
    "use_seed",
    "stochastic_run",
]


def override_defaults(self, filename):
    """Fill climate and species for each config from a CSV file.

    This method is part of the `FAIR` class. It uses self.configs to look up
    the config to extract from the given files.

    This method would be used to read in output from the `fair-calibrate` package
    directly into `fair` for the calibrated, constrained parameter sets that are
    produced.

    The column headers are 'config' for the first column (under which appear the config
    names), then the name of the `climate_config` or `species_config` in `fair` (for
    example, 'deep_ocean_efficacy'). When a `climate_config` or `species_config` takes
    a second dimension (often `layer` or `specie`), this is passed inside a square
    bracket in the column header (e.g. 'ocean_heat_transfer[0]'). For `layer` indices,
    a zero-based convention is used.

    Parameters
    ----------
    filename : str
        file location of the configs file
    """
    # rows are selected in the order of self.configs, and a KeyError is raised if
    # any config is missing from the file
    df_configs = pd.read_csv(filename, index_col=0).loc[self.configs]

    # fill one column at a time for all configs, which is much faster than filling
    # one value at a time
    for col in df_configs.columns:
        # should really do some error checking here; hopefully python's default
        # errors will be obvious enough if a user made a mistake
        if len(col.split("[")) > 1:
            param_name = col.split("[")[0]
            param_index = col.split("[")[1][:-1]
        else:
            param_name = col
            param_index = None

        # labelling the values with their config lets xarray broadcast them over
        # any other dimensions of the variable
        values = xr.DataArray(
            df_configs[col].values, coords={"config": self.configs}, dims="config"
        )
        selection = {"config": self.configs}

        if param_name in energy_balance_parameters:
            # error checking required?
            if param_index is not None:
                selection["layer"] = int(param_index)
            fill(self.climate_configs[param_name], values, **selection)

        else:
            # error checking required?
            if param_index is not None:
                if param_index not in self.species:
                    continue
                selection["specie"] = param_index
            fill(self.species_configs[param_name], values, **selection)
