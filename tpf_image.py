# Show the Kepler pixel image around one Kepler Bonus source.
#
# Marks three things on the image:
#   red cross     the Kepler Bonus source you asked for
#   orange star   the primary Kepler target (the star this cutout was saved for)
#   cyan crosses  every other Kepler Bonus catalogue source on the image
#                 (all of them are Gaia sources)
#
# Words used below:
#   TPF  = target pixel file: the small cutout of pixels Kepler saved around one target star
#   KIC  = Kepler Input Catalog: the catalogue that gives Kepler target stars their numbers
#   WCS  = world coordinate system: the recipe that converts a sky position
#          (RA, Dec) into a position on the image (x, y)
#   G    = brightness in the Gaia G band, in magnitudes (smaller = brighter)
#
# Run the cells in order. Cell 3 is slow (it reads a 140 MB file) but only needs to run once.

# %% [1] IMPORTS
import shutil
import time
import warnings
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from astropy.table import Table
from astropy.utils.data import download_file
from astropy.wcs import WCS


# %% [2] FUNCTIONS

def download_if_missing(url, path):
    """Download the file at `url` and save it as `path`, unless `path` is already there."""
    path = Path(path)
    if path.exists():
        print(f"  already have {path.name}")
        return path
    print(f"  downloading  {path.name}")
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary_file = download_file(url, cache=False)
    shutil.move(temporary_file, path)
    return path


def load_catalog(path):
    """Read the Kepler Bonus source catalogue: a table with one row per source."""
    catalog = Table.read(path, hdu=1, unit_parse_strict="silent")
    # The names are padded with spaces in the file. Remove the spaces so they can be compared.
    catalog["fname"] = np.char.strip(np.asarray(catalog["fname"], dtype=str))
    return catalog


def find_source(catalog, lc_id):
    """Return the catalogue row of the source called `lc_id`.

    `lc_id` is the Kepler Bonus name: 'kic-004543190' or 'gaia-dr3-2079042386372227456'.
    """
    matches = np.flatnonzero(catalog["fname"] == lc_id.lower())
    if len(matches) == 0:
        raise ValueError(f"'{lc_id}' is not in the Kepler Bonus catalogue")
    return catalog[matches[0]]


def tpf_url(kic, quarter, tpf_archive):
    """Web address of the pixel file for Kepler target number `kic` in one quarter."""
    # Each quarter's files carry a fixed time stamp in their name. One per quarter, 0 to 17.
    stamps = ["2009131105131", "2009166043257", "2009259160929", "2009350155506",
              "2010078095331", "2010174085026", "2010265121752", "2010355172524",
              "2011073133259", "2011177032512", "2011271113734", "2012004120508",
              "2012088054726", "2012179063303", "2012277125453", "2013011073258",
              "2013098041711", "2013131215648"]
    # The archive writes the KIC number with 9 digits, padded with zeros: 4543171 -> 004543171
    name = f"{kic:09d}"
    folder = name[:4]
    return f"{tpf_archive}/{folder}/{name}/kplr{name}-{stamps[quarter]}_lpd-targ.fits.gz"


def read_tpf(path):
    """Read a pixel file. Returns (image, wcs, primary_ra, primary_dec).

    image        one picture of the cutout: the median over time of every exposure [e-/s]
    wcs          converts sky position (RA, Dec) to position on the image (x, y)
    primary_ra,
    primary_dec  sky position of the primary Kepler target [degrees]
    """
    with fits.open(path) as hdul:
        # Extension 1 is a table with one row per exposure. Its FLUX column holds one small
        # image per exposure, so `cube` has shape (number of exposures, rows, columns).
        cube = np.array(hdul[1].data["FLUX"], dtype=float)
        # Extension 2 has the header that says where the cutout is on the sky.
        header = hdul[2].header
    # Median over time (axis 0). nanmedian skips exposures with no data.
    # Corner pixels that were never saved have no data at all and come out as NaN
    # (not a number). numpy warns about that; the warning is expected, so silence it here.
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        image = np.nanmedian(cube, axis=0)
    wcs = WCS(header)
    return image, wcs, header["RA_OBJ"], header["DEC_OBJ"]


def sources_on_image(catalog, wcs, image_shape):
    """Find the catalogue sources that fall on the image (or within 1 pixel of its edge).

    Returns (rows, x, y): the catalogue rows and their positions on the image.
    x and y count pixels from the centre of the bottom-left pixel.
    """
    number_of_rows, number_of_columns = image_shape
    # Convert the sky position of every source in the catalogue to a position on this image.
    x, y = wcs.all_world2pix(catalog["ra"], catalog["dec"], 0)
    # Keep the ones inside the image. Pixel centres run from 0 to (size - 1),
    # so the image edges are at -0.5 and (size - 0.5). Allow 1 pixel more.
    on_image = ((x > -1.5) & (x < number_of_columns + 0.5) &
                (y > -1.5) & (y < number_of_rows + 0.5))
    return catalog[on_image], x[on_image], y[on_image]


def plot_tpf_image(image, selected, primary, others):
    """Show the image with the sources marked.

    selected   (x, y, G) of the Kepler Bonus source you asked for
    primary    (x, y) of the primary Kepler target
    others     list of (x, y, G) for the other catalogue sources on the image
    """
    fig, ax = plt.subplots(figsize=(10, 5))

    # The image, on a log scale so faint stars show up next to bright ones.
    # Pixels below 1 e-/s are set to 1 first, because the log of zero or less is not defined.
    log_image = np.log10(np.clip(image, 1.0, None))
    picture = ax.imshow(log_image, origin="lower", cmap="gray")
    # Grey background: pixels outside the cutout, which Kepler did not save.
    ax.set_facecolor("0.35")

    # The source you asked for
    x, y, g_mag = selected
    ax.plot(x, y, "+", color="tab:red", markersize=12, markeredgewidth=2, label="Selected source")
    ax.annotate(f"{g_mag:.1f}", (x, y), xytext=(4, 4), textcoords="offset points", color="tab:red")

    # The primary Kepler target
    x, y = primary
    ax.plot(x, y, "*", color="orange", markersize=16, markeredgecolor="black",
            linestyle="none", label="Primary Kepler target")

    # Every other source
    for number, (x, y, g_mag) in enumerate(others):
        # Give only the first one a legend entry, so the legend lists "Other sources" once.
        label = "Other sources" if number == 0 else None
        ax.plot(x, y, "+", color="cyan", markersize=10, markeredgewidth=2, label=label)
        ax.annotate(f"{g_mag:.1f}", (x, y), xytext=(4, 4), textcoords="offset points", color="cyan")

    # Show the whole image plus a 1 pixel border, so sources just off the edge are visible.
    number_of_rows, number_of_columns = image.shape
    ax.set_xlim(-1.5, number_of_columns + 0.5)
    ax.set_ylim(-1.5, number_of_rows + 0.5)
    ax.set_xlabel("Column [pixels]")
    ax.set_ylabel("Row [pixels]")

    # Colour bar, the same height as the image, with whole-number ticks
    colorbar_axis = ax.inset_axes([1.03, 0.0, 0.05, 1.0])
    colorbar = fig.colorbar(picture, cax=colorbar_axis, label="log flux [e-/s]")
    lowest, highest = picture.get_clim()
    colorbar.set_ticks(np.arange(np.ceil(lowest), np.floor(highest) + 1))

    # Legend to the right of the colour bar, so it never covers the image
    ax.legend(loc="upper left", bbox_to_anchor=(1.3, 1.0), framealpha=1)
    fig.tight_layout()
    plt.show()
    return fig


# %% [3] LOAD THE CATALOGUE (slow; run once)

# ---- User inputs ----
DATA_DIR = Path("./data")
CATALOG_URL = ("https://archive.stsci.edu/hlsps/kbonus-bkg/catalogs/"
               "hlsp_kbonus-bkg_kepler_kepler_source-catalog_kepler_v1.0_cat.fits")
# ---------------------

start_time = time.time()

catalog_path = DATA_DIR / "hlsp_kbonus-bkg_kepler_kepler_source-catalog_kepler_v1.0_cat.fits"
download_if_missing(CATALOG_URL, catalog_path)
catalog = load_catalog(catalog_path)
print(f"Catalogue: {len(catalog):,} sources")

print(f"Catalogue cell run time: {time.time() - start_time:.1f} s")


# %% [4] MAKE THE IMAGE

# ---- User inputs ----
LC_ID = "kic-004543190"      # Kepler Bonus name: 'kic-#########' or 'gaia-dr3-###################'
QUARTER = 4                  # which of Kepler's 18 observing quarters to show, 0 to 17
TPF_ARCHIVE = "https://archive.stsci.edu/missions/kepler/target_pixel_files"
# ---------------------

start_time = time.time()

# Step 1: look up the source in the catalogue.
source = find_source(catalog, LC_ID)
# 'tpforg' is the KIC number of the primary target: the star whose cutout this source sits on.
primary_kic = int(source["tpforg"])
print(f"Source:  {LC_ID}   RA {source['ra']:.5f}, Dec {source['dec']:.5f} deg   G = {source['phot_g_mean_mag']:.2f}")
print(f"Primary: KIC {primary_kic}")

# Step 2: check the source was observed in this quarter.
# 'psf_fraction_flag' has one character per quarter. '0' means not observed.
quarter_flags = str(source["psf_fraction_flag"])
print(f"Flag per quarter (0 to 17): {quarter_flags}")
if quarter_flags[QUARTER] == "0":
    raise ValueError(f"{LC_ID} was not observed in quarter {QUARTER}. Pick a quarter whose flag is not 0.")

# Step 3: download the primary's pixel file for this quarter and read it.
url = tpf_url(primary_kic, QUARTER, TPF_ARCHIVE)
tpf_path = DATA_DIR / "tpfs" / url.split("/")[-1]
download_if_missing(url, tpf_path)
image, wcs, primary_ra, primary_dec = read_tpf(tpf_path)
print(f"Image: {image.shape[0]} rows x {image.shape[1]} columns")

# Step 4: convert sky positions to image positions.
selected_x, selected_y = wcs.all_world2pix(source["ra"], source["dec"], 0)
primary_x, primary_y = wcs.all_world2pix(primary_ra, primary_dec, 0)
on_image, x, y = sources_on_image(catalog, wcs, image.shape)

# Step 5: list the other sources. The selected source and the primary are in the
# catalogue too, so skip them here: they get their own markers.
others = []
for row, source_x, source_y in zip(on_image, x, y):
    is_selected = row["fname"] == source["fname"]
    is_primary = np.hypot(source_x - primary_x, source_y - primary_y) < 0.5
    if is_selected or is_primary:
        continue
    others.append((source_x, source_y, row["phot_g_mean_mag"]))
    print(f"  other source: {row['fname']:<30} G = {row['phot_g_mean_mag']:.2f}")

# Step 6: plot.
selected = (selected_x, selected_y, source["phot_g_mean_mag"])
primary = (primary_x, primary_y)
fig = plot_tpf_image(image, selected, primary, others)

print(f"Image cell run time: {time.time() - start_time:.1f} s")
