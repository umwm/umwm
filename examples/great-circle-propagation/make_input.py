"""Regenerate the steady wave partition of the great-circle-propagation case."""

from pathlib import Path

import numpy as np
from netCDF4 import Dataset

import umwm

LON, LAT = 71, -47       # Indian Ocean, degrees east and north
DIRECTION = -47.5        # degrees counterclockwise from east
PERIOD = 18              # seconds
SIGMA = 300              # standard deviation of wave variance, km
HEIGHT = 4               # peak significant wave height, m


def main():
    here = Path(__file__).resolve().parent
    config = umwm.Config.from_namelist(here / "main.nml")
    grid = config.grid
    lon, lat = np.meshgrid((grid.lon0 + grid.dlon * np.arange(config.domain.mm) + 180) % 360 - 180,
                           grid.lat0 + grid.dlat * np.arange(config.domain.nm))

    # Hs = 4 sqrt(variance). Measure distance along the sphere so that
    # the Gaussian is circular in physical space even at high latitude.
    a = (np.sin(np.deg2rad(lat - LAT) / 2)**2
         + np.cos(np.deg2rad(lat)) * np.cos(np.deg2rad(LAT)) * np.sin(np.deg2rad(lon - LON) / 2)**2)
    distance = 2 * 6371.009 * np.arcsin(np.sqrt(np.clip(a, 0, 1)))
    hs = HEIGHT * np.exp(-0.25 * (distance / SIGMA)**2)

    # Concentrate the partition at the first frequency and the center
    # of one 5-degree bin to within single precision. The model sets
    # the two diagnostic frequencies to zero in calm air.
    fields = {"phs0": (hs, "m"), "ptp0": (PERIOD, "s"),
              "pdir0": (np.deg2rad(DIRECTION), "rad"), "pspr0": (0.01, "rad"), "pgam0": (1e10, "1")}
    path = here / "input" / "umwmin.nc"
    path.parent.mkdir(exist_ok=True)
    with Dataset(path, "w") as nc:
        nc.description = "Gaussian swell packet in the southern Indian Ocean"
        nc.createDimension("time", 1)
        nc.createDimension("y", config.domain.nm)
        nc.createDimension("x", config.domain.mm)
        time = nc.createVariable("time", "f8", ("time",))
        time.units = f"seconds since {config.start_time}"
        time[:] = 0
        for name, values, units in (("lon", lon, "degrees_east"), ("lat", lat, "degrees_north")):
            field = nc.createVariable(name, "f4", ("y", "x"), zlib=True)
            field.units = units
            field[:] = values
        for name, (values, units) in fields.items():
            field = nc.createVariable(name, "f4", ("time", "y", "x"), zlib=True)
            field.units = units
            field[0] = values
    print(f"Wrote {path}")


if __name__ == "__main__":
    main()
