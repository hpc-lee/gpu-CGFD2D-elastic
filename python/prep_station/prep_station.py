"""Port of example/prep_station/prep_station.m: write a station.list file."""
from __future__ import annotations


def prep_station(station_file="station.list", nx=41, is_coord=1,
                 is_depth=1, depth=0.0, dh=100.0):
    with open(station_file, "w") as fid:
        fid.write(f"{nx:6d}\n")
        for i in range(1, nx + 1):
            sta_name = f"recv{i}_x_z"
            x = dh * (i - 1)
            fid.write(
                f"{sta_name} {is_coord} {is_depth}  {x:12.2f}  {depth:12.2f}\n"
            )
    return station_file


if __name__ == "__main__":
    print(f"wrote {prep_station()}")
