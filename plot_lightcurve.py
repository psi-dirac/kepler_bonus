# Kepler Bonus student project: open one light curve FITS file and plot it.
#
# Command line:
#   python plot_lightcurve.py                     plots the first file in lightcurves/
#   python plot_lightcurve.py --file lightcurves/<name>.fits
# Interactive: edit FILE below and run the cells.

# %% Imports
import argparse
import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits

# %% Functions


def read_lightcurve(path):
    # A FITS file is a list of parts ("extensions"). Each has a header and, usually, data.
    with fits.open(path) as hdul:
        hdul.info()                                  # print the list of extensions
        header = hdul[0].header                      # extension 0: information about the star
        table = hdul["LIGHTCURVE_STITCHED"].data     # extension 1: the light curve, all quarters joined
        print("Columns:", table.names)
        time_days = np.array(table["TIME"])          # days (BJD - 2454833)
        psf_flux = np.array(table["FLUX"])           # PSF photometry, electrons per second
        sap_flux = np.array(table["SAP_FLUX"])       # aperture photometry, electrons per second
    return header, time_days, psf_flux, sap_flux


def plot_lightcurve(time_days, psf_flux, sap_flux, title):
    # Two panels sharing the time axis
    fig, axes = plt.subplots(2, 1, figsize=(12, 7), sharex=True)
    axes[0].plot(time_days, psf_flux, ".", ms=1, color="k")
    axes[0].set_ylabel("PSF flux [e-/s]")
    axes[0].set_title(title)
    axes[1].plot(time_days, sap_flux, ".", ms=1, color="k")
    axes[1].set_ylabel("Aperture flux [e-/s]")
    axes[1].set_xlabel("Time [BJD - 2454833]")
    fig.tight_layout()
    plt.savefig("lightcurve.png", dpi=150)
    plt.show(block=False)


# %% Settings
HERE = Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()
LC_DIR = HERE / "lightcurves"

FILE = None          # path to a light curve file; None = first file in lightcurves/

# Command-line option overrides the setting above
parser = argparse.ArgumentParser(description="Plot one Kepler Bonus light curve.", allow_abbrev=False)
parser.add_argument("--file", default=FILE)
args, _ = parser.parse_known_args()

# %% Main
t0 = time.time()

# Pick the file
path = Path(args.file) if args.file else sorted(LC_DIR.glob("*.fits"))[0]
print(f"Reading {path.name}")

# Read it and show a few header values
header, time_days, psf_flux, sap_flux = read_lightcurve(path)
print(f"Star: {header['OBJECT']}   {header['GAIAID']}   G = {header['GMAG']:.2f}")
print(f"Points: {len(time_days):,}   with PSF flux: {np.isfinite(psf_flux).sum():,}")

# Plot
plot_lightcurve(time_days, psf_flux, sap_flux, title=f"{header['OBJECT']}  ({header['GAIAID']})")

print(f"Run time: {time.time() - t0:.1f} s")

# %%
