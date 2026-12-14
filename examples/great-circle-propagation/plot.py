"""Plot the packet and compare its spherical energy centroid to a great circle.

Run with python plot.py OUTPUT_DIR after running great-circle-propagation.
Natural Earth land outlines are downloaded once for geographic context.
"""

import argparse
import json
import warnings
from pathlib import Path
from urllib.request import urlopen

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from netCDF4 import Dataset

R = 6371.009  # km
SPEED = 9.80665 * 18 / (4 * np.pi)  # deep-water group velocity, m/s
LAND = "https://raw.githubusercontent.com/nvkelso/natural-earth-vector/master/geojson/ne_110m_land.geojson"
INK, BLUE, ORANGE, TEAL = "#152f43", "#134c86", "#ce4d12", "#087d7a"


def xyz(lon, lat):
    lon, lat = np.deg2rad([lon, lat])
    return np.array([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)])


def coordinates(vectors):
    x, y, z = vectors.T
    return np.rad2deg(np.arctan2(y, x)) % 360, np.rad2deg(np.arctan2(z, np.hypot(x, y)))


def ray(days):
    """Rotate the launch position in the plane of its initial tangent."""
    origin = xyz(71., -47.)
    east = xyz(71. + 90, 0.)
    north = np.cross(origin, east)
    theta = np.deg2rad(-47.5)
    tangent = east * np.cos(theta) + north * np.sin(theta)
    angle = np.asarray(days)[:, None] * 86.4 * SPEED / R
    return origin * np.cos(angle) + tangent * np.sin(angle)


def read_run(directory):
    with Dataset(directory / "umwmout.grid") as grid:
        lon = grid["lon"][:].filled().astype(float) % 360
        lat = grid["lat"][:].filled().astype(float)
        area = grid["area"][:].filled().astype(float)
        sea = grid["seamask"][:] == 1
    vectors = xyz(lon, lat)
    times, heights, centers, totals = [], [], [], []
    for path in sorted(directory.glob("umwmout_*.nc")):
        with Dataset(path) as ds:
            times.append(float(ds["time"][0]))
            hs = np.where(sea, ds["swh"][0].filled(np.nan), 0.).astype(float)
        if not np.isfinite(hs).all() or hs.max() <= 0:
            raise ValueError(f"Invalid wave height in {path}")
        heights.append(hs)
        # At one frequency in constant depth, action is proportional to Hs².
        weight = area * hs**2
        totals.append(weight.sum())
        center = (vectors * weight).sum(axis=(1, 2))
        centers.append(center / np.linalg.norm(center))
    if not times:
        raise ValueError(f"No gridded output in {directory}")
    days = (np.array(times) - times[0]) / 86400
    return lon, lat, days, np.array(heights), np.array(centers), np.array(totals) / totals[0]


def background(ax, path):
    ax.set(xlim=(44, 295), ylim=(-78, 70), facecolor="#f2f8fc")
    try:
        if not path.exists():
            with urlopen(LAND, timeout=30) as response:
                path.write_bytes(response.read())
        land = json.loads(path.read_text())["features"]
    except (OSError, ValueError, KeyError) as exc:
        warnings.warn(f"Drawing without Natural Earth coastlines ({exc})")
        land = []
    for feature in land:
        x, y = np.asarray(feature["geometry"]["coordinates"][0]).T
        for offset in (0, 360):
            ax.fill(x + offset, y, fc="#dce2d9", ec="none")
            ax.plot(x + offset, y, color="#94a299", lw=.5, zorder=2.5)
    if land:
        for x, y, name in [(134, -25, "AUSTRALIA"), (163, -37, "New Zealand"),
                           (260, 48, "NORTH\nAMERICA"), (80, -23, "Indian Ocean"),
                           (169, 13, "Pacific Ocean")]:
            ax.text(x, y, name, color="#50646a", ha="center", va="center", fontsize=10, zorder=2.2)
    ax.set_xticks(range(60, 271, 30), ["60°E", "90°E", "120°E", "150°E", "180°", "150°W", "120°W", "90°W"])
    ax.set_yticks(range(-60, 61, 20), ["60°S", "40°S", "20°S", "0°", "20°N", "40°N", "60°N"])
    ax.set_axisbelow(True)
    ax.grid(color="#d3e3ec", lw=.7)
    ax.tick_params(length=0, pad=7, labelsize=10)


def route(directory, lon, lat, days, hs, centers):
    fig, ax = plt.subplots(figsize=(13, 8.6))
    fig.subplots_adjust(left=.065, right=.975, bottom=.105, top=.82)
    fig.text(.065, .942, "An Indian Ocean swell heads toward California", weight="bold", fontsize=22)
    fig.text(.065, .899, "18 s period   /   1° global grid   /   Initial heading 47.5° south of east", fontsize=12)
    background(ax, directory / "ne_110m_land.geojson")
    x, y = coordinates(centers)
    rx, ry = coordinates(ray(days))
    idx = np.where(np.isclose(days % 3, 0))[0]
    for i in idx:
        # Normalize each snapshot separately so the spread remains visible.
        ax.contourf(lon, lat, (hs[i] / hs[i].max())**2, [.1, .5, 1.01],
                    colors=["#aae4db", "#54c3b5"], alpha=.84, zorder=2)
    ax.plot(x, y, color=BLUE, lw=2.5, zorder=3)
    ax.plot(rx, ry, color=ORANGE, lw=2.1, ls=(0, (4, 2)), zorder=4)
    ax.scatter(rx[idx], ry[idx], s=60, facecolor="white", edgecolor=ORANGE, lw=2, zorder=5)
    ax.scatter(x[idx], y[idx], s=46, facecolor=BLUE, edgecolor="white", lw=1, zorder=6)
    offsets = [(0, 22), (0, 28), (35, -18), (47, -6), (-48, 7), (-45, 8)]
    for i, offset in zip(idx, offsets):
        ax.annotate(f"Day {days[i]:.0f}", (x[i], y[i]), xytext=offset, textcoords="offset points",
                    ha="center", va="center", color=INK, weight="bold", fontsize=10, zorder=7,
                    bbox=dict(fc="white", ec="none", pad=2, alpha=.9),
                    arrowprops=dict(arrowstyle="-", color=INK, lw=.7, shrinkB=5))
    ax.legend(handles=[Line2D([], [], color=BLUE, marker="o", label="UMWM energy center"),
                       Line2D([], [], color=ORANGE, ls="--", marker="o", mfc="white", label="Great-circle ray"),
                       Patch(color="#aae4db", label="10–50% of peak variance"),
                       Patch(color="#54c3b5", label="50–100%")],
              ncol=4, loc="lower left", bbox_to_anchor=(0, 1.01), frameon=False, fontsize=11,
              borderaxespad=0, borderpad=.2)
    fig.text(.065, .027, "Shading is relative to each day's peak. Natural Earth coastlines are for reference only.",
             color="#4b6778", fontsize=10)
    fig.savefig(directory / "route.png", dpi=160)
    plt.close(fig)


def verification(directory, days, hs, centers, action):
    reference = ray(days)
    lon, lat = coordinates(centers)
    rlon, rlat = coordinates(reference)
    miss = 2 * R * np.arcsin(np.linalg.norm(reference - centers, axis=1) / 2)
    peak = hs.max(axis=(1, 2))
    np.savetxt(directory / "track.csv", np.column_stack((days, lon, lat, rlon, rlat, miss, peak, action)),
               delimiter=",", fmt="%.9g", comments="",
               header="day,model_lon_e,model_lat_n,ray_lon_e,ray_lat_n,separation_km,peak_hs_m,action_fraction")
    fig, axes = plt.subplots(2, 2, figsize=(12, 6.9), sharex=True)
    fig.subplots_adjust(left=.08, right=.965, bottom=.13, top=.79, hspace=.4, wspace=.22)
    fig.text(.08, .91, "How closely does the packet follow the ray?", fontsize=20, weight="bold")
    fig.text(.08, .85, f"Deep-water group speed {SPEED:.2f} m/s     /     "
             f"Ray distance {days[-1] * 86.4 * SPEED:,.0f} km     /     Final separation {miss[-1]:,.0f} km", fontsize=12)
    for ax, title in zip(axes.flat, ["Latitude (°N)", "Longitude (°E)", "Center-to-ray separation (km)",
                                     "Peak significant wave height (m)"]):
        ax.set_title(title, loc="left", weight="bold", fontsize=12, pad=9)
        ax.set_xticks(np.arange(0, days[-1] + .1, 3))
        ax.set_xlim(0, days[-1])
        ax.grid(color="#dde7ed", lw=.7)
        ax.tick_params(length=0, pad=7)
        ax.spines[["top", "right", "left", "bottom"]].set_visible(False)
    for ax, model, theory in zip(axes[0], [lat, lon], [rlat, rlon]):
        ax.plot(days, model, lw=2.5, color=BLUE, label="UMWM")
        ax.plot(days, theory, lw=2, ls="--", color=ORANGE, label="Great circle")
    axes[0, 0].legend(frameon=False, loc="upper left", ncol=2)
    for ax, values in zip(axes[1], [miss, peak]):
        ax.plot(days, values, color=TEAL, lw=2.4)
        ax.fill_between(days, values, color=TEAL, alpha=.09)
        ax.set_ylim(bottom=0)
        ax.set_xlabel("Days since launch", labelpad=7)
    fig.savefig(directory / "verification.png", dpi=160)
    plt.close(fig)
    print(f"Day {days[-1]:g} — center ({lon[-1]:.2f}, {lat[-1]:.2f}), "
          f"ray ({rlon[-1]:.2f}, {rlat[-1]:.2f}) in degrees east and north, "
          f"separation {miss[-1]:.1f} km, action retained {action[-1]:.3%}")


def movie(directory, lon, lat, days, hs, centers):
    """Plot all six-hourly fields with a common, logarithmic height scale."""
    from matplotlib.animation import FFMpegWriter
    from matplotlib.colors import LogNorm

    fig = plt.figure(figsize=(12.8, 8))
    ax = fig.add_axes([.065, .11, .825, .715])
    background(ax, directory / "ne_110m_land.geojson")
    fig.text(.065, .925, "Great-circle propagation of an 18 s swell", fontsize=21, weight="bold")
    status = fig.text(.065, .867, "", fontsize=13)
    fig.text(.065, .026, "UMWM   /   1° grid   /   No wind or currents   /   Natural Earth coastlines for reference",
             color="#4b6778", fontsize=10)
    field = ax.pcolormesh(lon, lat, hs[0], shading="nearest", cmap="viridis",
                          norm=LogNorm(.05, 4), zorder=2.3)
    cbar = fig.colorbar(field, cax=fig.add_axes([.913, .11, .017, .715]))
    cbar.set_ticks([.05, .1, .2, .5, 1, 2, 4], labels=["0.05", "0.1", "0.2", "0.5", "1", "2", "4"])
    cbar.ax.set_title("Hs (m)", pad=12)
    x, y = coordinates(centers)
    rx, ry = coordinates(ray(days))
    ax.plot(rx, ry, color=ORANGE, ls="--", lw=1.8, zorder=3)
    track, = ax.plot([], [], color=BLUE, lw=2, zorder=4)
    theory, = ax.plot([], [], "o", mec=ORANGE, mfc="white", mew=2, ms=10, label="Great-circle ray", zorder=5)
    model, = ax.plot([], [], "o", mec="white", mfc=BLUE, ms=7, label="UMWM energy center", zorder=6)
    ax.legend(handles=[model, theory], loc="lower right", bbox_to_anchor=(1, 1.023),
              ncol=2, frameon=False, fontsize=11)
    writer = FFMpegWriter(fps=5, codec="h264", extra_args=["-pix_fmt", "yuv420p", "-crf", "16"])
    with writer.saving(fig, directory / "propagation.mp4", dpi=100):
        for i, day in enumerate(days):
            status.set_text(f"Day {day:.2f}     /     Peak significant wave height {hs[i].max():.2f} m")
            field.set_array(np.ma.masked_less(hs[i], .05))
            track.set_data(x[:i+1], y[:i+1])
            theory.set_data([rx[i]], [ry[i]])
            model.set_data([x[i]], [y[i]])
            writer.grab_frame()
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--movie", action="store_true", help="Also write propagation.mp4 (requires ffmpeg)")
    args = parser.parse_args()
    directory = args.output
    plt.rcParams.update({"text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": "#c4d2da",
                         "xtick.color": INK, "ytick.color": INK})
    lon, lat, days, hs, centers, action = read_run(directory)
    route(directory, lon, lat, days, hs, centers)
    verification(directory, days, hs, centers, action)
    if args.movie:
        movie(directory, lon, lat, days, hs, centers)
