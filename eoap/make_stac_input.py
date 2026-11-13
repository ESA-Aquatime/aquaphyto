"""
make_stac_input.py
==================
Wrap spectra files in a minimal static STAC catalogue so that they can be passed to the
EOAP notebook (aquaphyto_detect.ipynb) as its "EOInput".

    <OUT_DIR>/catalog.json
    ├── <item_id>/<item_id>.json   one STAC Item per file (asset key "spectra"); short ids
    │                              (<SITE>_<time>_<azimuth> or <SITE>_<sensor>_<n>) to stay
    │                              below the 260-character path limit of Windows
    └── data/<file>                the spectra file, copied next to the catalogue

Sensors and file formats
------------------------
    panthyr   PANTHYR  *QA_data.csv  (one file per spectrum; a folder is searched recursively)
    hypstar   Hypstar CSV            (column 'Date' + one column per wavelength)
    wisp      WISPcloud workbook     (.xlsx)
    chime     AQUATIME CHIME-simulated CSV (column 'date' + one column per band)

Examples
--------
    python make_stac_input.py ../data/raw/RT1_2024 input/rt1_2024_panthyr --sensor panthyr --site RT1 \
        --start 2024-03-25 --end 2024-05-01 --hours 9 15
    python make_stac_input.py ../data/raw/vortsjarv/Hypstar_radiometric_23-24.csv input/vortsjarv_hypstar \
        --sensor hypstar --site VORTSJARV

Sites are taken from SITES below, or given explicitly with --lon/--lat. Item times are read
from the file names (PANTHYR) or from the data (other sensors, via aquaphyto_eoap.read_spectra).
"""

import argparse
import re
import shutil
from datetime import datetime, timezone
from pathlib import Path

import pystac

ASSET_KEY = "spectra"

# lon, lat [°] — Belgian stations as in phytospec.config.STATIONS;
# lake sites are APPROXIMATE (lake / station area): replace with the exact instrument positions.
SITES = {
    "RT1":       dict(lon=2.9193,  lat=51.2464, name="RT1 (Belgian coast)"),
    "CPOWER":    dict(lon=2.9566,  lat=51.2970, name="C-Power (Belgian coast)"),
    "MOW1":      dict(lon=2.8050,  lat=51.3633, name="MOW1 (Belgian coast)"),
    "VORTSJARV": dict(lon=26.02,   lat=58.29,   name="L. Võrtsjärv"),
    "SODRA":     dict(lon=14.81,   lat=56.86,   name="Södra Bergundasjön"),
    "DALARO":    dict(lon=18.41,   lat=59.13,   name="Dalarö"),
    "GORVALN":   dict(lon=17.77,   lat=59.42,   name="Mälaren-Görväln"),
}
MEDIA = {".csv": "text/csv",
         ".xlsx": "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"}
_PANTHYR = re.compile(r"L2A_REF_(\d{8}T\d{6})_(\d+)_")


def _item(item_id, path, lon, lat, props, t=None, t0=None, t1=None):
    item = pystac.Item(id=item_id, geometry={"type": "Point", "coordinates": [lon, lat]},
                       bbox=[lon, lat, lon, lat], datetime=t,
                       start_datetime=t0, end_datetime=t1, properties=dict(props))
    item.add_asset(ASSET_KEY, pystac.Asset(href=str(path.resolve()), roles=["data"],
                                           media_type=MEDIA.get(path.suffix.lower()),
                                           title=f"{props['sensor']} spectra"))
    return item


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("src", type=Path, help="spectra file, or folder of PANTHYR *QA_data.csv files")
    ap.add_argument("out", type=Path, help="output folder for the STAC catalogue")
    ap.add_argument("--sensor", required=True, choices=["panthyr", "hypstar", "wisp", "chime"])
    ap.add_argument("--site", required=True, help=f"site code ({', '.join(SITES)}) or any name with --lon/--lat")
    ap.add_argument("--lon", type=float)
    ap.add_argument("--lat", type=float)
    ap.add_argument("--start", help="PANTHYR only: first date (YYYY-MM-DD, inclusive)")
    ap.add_argument("--end", help="PANTHYR only: last date (YYYY-MM-DD, inclusive)")
    ap.add_argument("--hours", nargs=2, type=int, metavar=("H0", "H1"),
                    help="PANTHYR only: keep acquisitions with UTC hour in [H0, H1)")
    a = ap.parse_args()

    site = SITES.get(a.site.upper(), {})
    lon = a.lon if a.lon is not None else site.get("lon")
    lat = a.lat if a.lat is not None else site.get("lat")
    if lon is None or lat is None:
        raise SystemExit(f"unknown site '{a.site}': give --lon and --lat")
    props = {"site": a.site.upper(), "site_name": site.get("name", a.site), "sensor": a.sensor}

    data_dir = a.out / "data"
    data_dir.mkdir(parents=True, exist_ok=True)
    cat = pystac.Catalog(id=f"aquaphyto-{a.sensor}-{a.site.lower()}",
                         description=f"{a.sensor} water reflectance spectra, site {props['site_name']}")

    if a.sensor == "panthyr":
        d0 = datetime.fromisoformat(a.start).date() if a.start else None
        d1 = datetime.fromisoformat(a.end).date() if a.end else None
        files = sorted(a.src.rglob("*QA_data.csv")) if a.src.is_dir() else [a.src]
        for f in files:
            m = _PANTHYR.search(f.name)
            if not m:
                continue
            t = datetime.strptime(m.group(1), "%Y%m%dT%H%M%S").replace(tzinfo=timezone.utc)
            if (d0 and t.date() < d0) or (d1 and t.date() > d1):
                continue
            if a.hours and not (a.hours[0] <= t.hour < a.hours[1]):
                continue
            shutil.copy2(f, data_dir / f.name)
            # short item id (Windows 260-character path limit): <SITE>_<time>_<azimuth>
            cat.add_item(_item(f"{props['site']}_{m.group(1)}_{m.group(2)}", data_dir / f.name, lon, lat,
                               {**props, "azimuth": int(m.group(2))}, t=t))
    else:
        from aquaphyto_eoap import read_spectra     # only needed to read the time range
        files = sorted(p for p in a.src.iterdir() if p.is_file()) if a.src.is_dir() else [a.src]
        for k, f in enumerate(files, 1):
            sp = read_spectra(f, a.sensor)
            t0 = sp["times"].min().to_pydatetime().replace(tzinfo=timezone.utc)
            t1 = sp["times"].max().to_pydatetime().replace(tzinfo=timezone.utc)
            shutil.copy2(f, data_dir / f.name)
            cat.add_item(_item(f"{props['site']}_{a.sensor}_{k}", data_dir / f.name, lon, lat,
                               {**props, "file": f.name, "n_spectra": len(sp["times"])}, t0=t0, t1=t1))

    n = len(list(cat.get_items()))
    if n == 0:
        raise SystemExit("no matching files")
    cat.normalize_hrefs(str(a.out))
    cat.make_all_asset_hrefs_relative()
    cat.save(catalog_type=pystac.CatalogType.SELF_CONTAINED)
    print(f"STAC catalogue with {n} item(s) written to {a.out / 'catalog.json'}")


if __name__ == "__main__":
    main()
