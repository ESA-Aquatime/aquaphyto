# AQUAPHYTO

**Phytoplankton detection from water-reflectance spectra — ESA AQUATIME**

Royal Belgian Institute of Natural Sciences (RBINS), Remote Sensing and Ecosystem Modelling (REMSEM)

AQUAPHYTO provides algorithms to detect phytoplankton groups from hyperspectral water-reflectance time series
acquired by autonomous radiometers (PANTHYR, Hypstar, WISP) or simulated for the CHIME mission. The algorithms are
delivered as an OGC Earth Observation Application Package (EOAP), built with
[xcengine](https://github.com/xcube-dev/xcengine).

## Products

| Product | Target | Sensors | Main output |
|---|---|---|---|
| `phaeocystis` | *Phaeocystis globosa* vs. diatoms | PANTHYR | `MALH`, `P_LUB`, `CHL` |
| `cyano` | Cyanobacteria | Hypstar, WISP, CHIME (simulated), PANTHYR | `CY_CLASS`: `Cy+` / `Cy-` / `undetermined` |

Both products deliver one record per day. Full descriptions of inputs, outputs and processing are given in
[`eoap/README.md`](eoap/README.md) and in the notebook header.

## Repository structure

| Path | Content |
|---|---|
| `phytospec/` | Python package for spectral processing: quality control, chlorophyll-a, MALH, second-derivative analysis |
| `eoap/` | Application Package: notebook, helper package, container environment, CWL workflow, example inputs |
| `pyproject.toml` | Installation of `phytospec` |

## Installation

```bash
python -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate
pip install -e . -e eoap/helpers ipykernel pystac openpyxl
```

## Quick start

Open `eoap/aquaphyto_detect.ipynb` in Jupyter or VS Code and run all cells. The default parameters process the
included Hypstar example (Lake Võrtsjärv). To run the Application Package with the
[CWL](https://www.commonwl.org/) workflow, see [`eoap/README.md`](eoap/README.md).

## References

- Lavigne, H., et al. (2022). *Remote Sensing of Environment*, 282, 113270.
- Lubac, B., et al. (2008). *Journal of Geophysical Research: Oceans*, 113.
- Ruddick, K., et al. (2001). *Applied Optics*, 40.

