# Kepler Bonus student project: list and download your group's light curves.
#
# Command line:
#   python get_lightcurves.py --group 1                        list your sources
#   python get_lightcurves.py --group 1 --download             download all of them (~20 GB)
#   python get_lightcurves.py --group 1 --download --first 1 --last 20
# Interactive: edit the settings below and run the cells.

# %% Imports
import argparse
import csv
import time
import urllib.request
from pathlib import Path

# %% Functions


def read_catalog(path, group):
    # Rows of the student catalogue for one group: the common set plus the group's own set
    with open(path, newline="") as f:
        return [row for row in csv.DictReader(f) if row["group"] in ("common", f"group{group}")]


def lightcurve_url(bonus_id, archive):
    # Public address of one light curve file (no login needed)
    number = bonus_id.split("-")[-1]
    return (f"{archive}/lcs/{number[:4]}/{number}/"
            f"hlsp_kbonus-bkg_kepler_kepler_{bonus_id}_kepler_v1.0_lc.fits")


def download(url, folder):
    # Download one file unless it is already there. Returns (path, True if newly downloaded).
    path = folder / url.split("/")[-1]
    if path.exists():
        return path, False
    part = path.with_suffix(".part")
    urllib.request.urlretrieve(url, part)
    part.rename(path)
    return path, True


# %% Settings
HERE = Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()
CATALOG = HERE / "student_catalog.csv"
LC_DIR = HERE / "lightcurves"
ARCHIVE = "https://archive.stsci.edu/hlsps/kbonus-bkg"

GROUP = 1            # your group number: 1, 2 or 3
DOWNLOAD = False     # False = just list your sources; True = download them
FIRST = None         # first and last source to download, counting from 1
LAST = None          # None = from the start / to the end

# Command-line options override the settings above
parser = argparse.ArgumentParser(description="List and download Kepler Bonus light curves.", allow_abbrev=False)
parser.add_argument("--group", type=int, default=GROUP)
parser.add_argument("--download", action="store_true", default=DOWNLOAD)
parser.add_argument("--first", type=int, default=FIRST)
parser.add_argument("--last", type=int, default=LAST)
args, _ = parser.parse_known_args()

# %% Main
t0 = time.time()

# Your sources: 1000 common to all groups + 1000 of your own
sources = read_catalog(CATALOG, args.group)
print(f"Group {args.group}: {len(sources):,} light curves")
print("  number  index  kepler_bonus_id                gaia_id")
for n, row in enumerate(sources, start=1):
    print(f"  {n:6d}  {row['index']:>5}  {row['kepler_bonus_id']:<29}  {row['gaia_id']}")

# Download the chosen range, skipping files already present
if args.download:
    first = args.first or 1
    last = args.last or len(sources)
    LC_DIR.mkdir(exist_ok=True)
    print(f"Downloading sources {first} to {last} into {LC_DIR}")
    for n, row in enumerate(sources, start=1):
        if not first <= n <= last:
            continue
        url = lightcurve_url(row["kepler_bonus_id"], ARCHIVE)
        try:
            path, new = download(url, LC_DIR)
            status = "downloaded" if new else "already here"
            print(f"  [{n:4d}/{last}] {status:<12} {path.name}  ({path.stat().st_size / 1e6:.1f} MB)")
        except Exception as err:
            print(f"  [{n:4d}/{last}] FAILED       {row['kepler_bonus_id']}  ({err})")
else:
    print("Nothing downloaded. Use --download (or set DOWNLOAD = True) to get the files.")

print(f"Run time: {time.time() - t0:.1f} s")
