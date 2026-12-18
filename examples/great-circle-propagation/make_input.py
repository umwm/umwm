"""Regenerate the input of the great-circle-propagation case.

    python make_input.py                          # the swell: input/umwmin.nc
    python make_input.py ETOPO1_Ice_c_gmt4.grd    # and the ocean: input/umwm.gridtopo

The swell is a steady wave partition that the model reads once, as its
initial spectrum. The ocean is the land mask and the bathymetry of the
case, from ETOPO1, the 1 arc-minute global relief model of NOAA (Amante
and Eakins, 2009, doi:10.7289/V5C8276M), in the public domain. Its ice
surface, cell-registered netCDF file is about 400 MB:

    https://www.ngdc.noaa.gov/mgg/global/relief/ETOPO1/data/ice_surface/cell_registered/netcdf/ETOPO1_Ice_c_gmt4.grd.gz
"""

import sys
from pathlib import Path

import numpy as np
from netCDF4 import Dataset

import umwm

LON, LAT = 71, -47       # Indian Ocean, degrees east and north
DIRECTION = -47.5        # degrees counterclockwise from east
PERIOD = 18              # seconds
SIGMA = 300              # standard deviation of wave variance, km
HEIGHT = 4               # peak significant wave height, m
BLOCK = 0.1              # resolution that joins the seas to the ocean, degrees


def main(etopo=None):
    here = Path(__file__).resolve().parent
    config = umwm.Config.from_namelist(here / "main.nml")
    grid = config.grid
    lon, lat = np.meshgrid((grid.lon0 + grid.dlon * np.arange(config.domain.mm) + 180) % 360 - 180,
                           grid.lat0 + grid.dlat * np.arange(config.domain.nm))
    (here / "input").mkdir(exist_ok=True)
    if etopo is not None:
        write_ocean(here / "input" / "umwm.gridtopo", lon, lat, ocean_depth(etopo, lon, lat, grid.dlon, grid.dlat))
    write_swell(here / "input" / "umwmin.nc", lon, lat, config.start_time)


def ocean_depth(etopo, lon, lat, dlon, dlat):
    """Mean depth of the ocean of the ETOPO1 file in the cells of the grid, in
    meters, and zero in the land cells, those with less ocean than land.

    ETOPO1 has no water mask. The ocean is its relief below sea level that
    is joined to the launch point of the swell: the world ocean and its
    seas, through straits as narrow as the Bosphorus, but not the Caspian
    Sea, nor lakes and dry land below sea level, such as the Qattara
    Depression. The ice shelves of Antarctica are land.
    """
    # The number of ETOPO1 cells below sea level and the sum of their
    # depths, in blocks of BLOCK degrees, read in bands of latitude.
    with Dataset(etopo) as nc:
        nc.set_auto_mask(False)
        ny, nx = nc["z"].shape
        size = round(BLOCK * nx / 360)
        if nx % size or ny % size or nc["y"][0] > nc["y"][-1]:
            raise ValueError(f"{etopo} is not the cell-registered ETOPO1, from south to north")
        block_lon = nc["x"][:].reshape(-1, size).mean(axis=1)
        block_lat = nc["y"][:].reshape(-1, size).mean(axis=1)
        wet = np.empty((ny // size, nx // size))
        depth = np.empty_like(wet)
        band = 100
        for j in range(0, ny // size, band):
            z = nc["z"][j * size:(j + band) * size].reshape(-1, size, nx // size, size)
            wet[j:j + band] = (z < 0).sum(axis=(1, 3))
            depth[j:j + band] = -np.where(z < 0, z, 0).sum(axis=(1, 3))

    launch = np.abs(block_lat - LAT).argmin(), np.abs((block_lon - LON + 180) % 360 - 180).argmin()
    if not wet[launch]:
        raise ValueError(f"the launch point of the swell is on the land of {etopo}")
    ocean = joined(wet > 0, launch)

    # The blocks of each cell of the grid, weighted by their area.
    row = np.floor((block_lat - (lat[0, 0] - dlat / 2)) / dlat).astype(int)
    col = np.floor(((block_lon - (lon[0, 0] - dlon / 2)) % 360) / dlon).astype(int)
    inside = ((row >= 0) & (row < lat.shape[0]))[:, None] & (col < lon.shape[1])[None, :]
    cell = (row[:, None] * lon.shape[1] + col[None, :])[inside]
    weight = np.broadcast_to(np.cos(np.deg2rad(block_lat))[:, None], wet.shape)

    def total(values):
        return np.bincount(cell, (weight * values)[inside], lon.size).reshape(lon.shape)

    ocean_area = total(wet * ocean)
    sea = ocean_area >= 0.5 * total(np.full(wet.shape, size**2))
    return np.where(sea, total(depth * ocean) / np.maximum(ocean_area, 1e-30), 0)


def joined(passable, start):
    """The passable cells that are joined to the cell of indices start
    through the faces of the cells, around the globe in longitude."""
    ny, nx = passable.shape
    found = np.zeros(passable.shape, bool)
    found[start] = True
    front = np.array([start[0] * nx + start[1]])
    while front.size:
        y, x = np.divmod(front, nx)
        y = np.concatenate((y, y, y - 1, y + 1))
        x = np.concatenate((x - 1, x + 1, x, x)) % nx
        inside = (y >= 0) & (y < ny)
        y, x = y[inside], x[inside]
        new = passable[y, x] & ~found[y, x]
        front = np.unique(y[new] * nx + x[new])
        found.flat[front] = True
    return found


def write_ocean(path, lon, lat, depth):
    with Dataset(path, "w") as nc:
        nc.description = ("Land mask and bathymetry of the world ocean from ETOPO1 "
                          "(NOAA; Amante and Eakins, 2009, doi:10.7289/V5C8276M)")
        nc.createDimension("y", lon.shape[0])
        nc.createDimension("x", lon.shape[1])
        for name, values, long_name, units in (
                ("lon", lon, "longitude", "degrees_east"), ("lat", lat, "latitude", "degrees_north"),
                ("z", np.where(depth > 0, -depth, 0.), "bottom elevation (negative below sea level, zero on land)",
                 "m")):
            field = nc.createVariable(name, "f4", ("y", "x"), zlib=True)
            field.long_name = long_name
            field.units = units
            field[:] = values
    print(f"Wrote {path}: {np.count_nonzero(depth)} sea cells of {depth.size}, "
          f"to {depth.max():.0f} m depth")


def write_swell(path, lon, lat, start_time):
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
    with Dataset(path, "w") as nc:
        nc.description = "Gaussian swell packet in the southern Indian Ocean"
        nc.createDimension("time", 1)
        nc.createDimension("y", lon.shape[0])
        nc.createDimension("x", lon.shape[1])
        time = nc.createVariable("time", "f8", ("time",))
        time.units = f"seconds since {start_time}"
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
    main(*sys.argv[1:2])
