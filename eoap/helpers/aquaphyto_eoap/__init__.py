"""
aquaphyto_eoap — helpers for the AQUAPHYTO-DETECT Application Package
=====================================================================
Uses phytospec WITHOUT modifying it:

* lakes.py : readers (Hypstar, WISP, CHIME), QC and daily cyanobacteria detection
             (code of notebook 05 v2, outside the package).
* Buiteveld table: phytospec.algorithms loads data/raw/buiteveld_coeffs.csv at import
  time, relative to the repository root. That file does not exist when phytospec is
  pip-installed (e.g. in the EOAP container); in that case the copy shipped here is used.
  In a normal repository checkout nothing changes.

Import aquaphyto_eoap BEFORE phytospec.
"""

import importlib.util
import sys
from pathlib import Path

_BUITEVELD = Path(__file__).parent / "data" / "buiteveld_coeffs.csv"


def _prepare_phytospec():
    if "phytospec" in sys.modules:                       # already imported: nothing to do
        return
    spec = importlib.util.find_spec("phytospec")
    if spec is None or spec.origin is None:
        raise ImportError("phytospec is not installed")
    # load phytospec.config on its own (it only defines constants and paths) …
    cspec = importlib.util.spec_from_file_location("phytospec.config",
                                                   Path(spec.origin).parent / "config.py")
    cfg = importlib.util.module_from_spec(cspec)
    sys.modules["phytospec.config"] = cfg
    cspec.loader.exec_module(cfg)
    # … and point it to the bundled Buiteveld table if the repository copy is missing
    if not Path(cfg.BUITEVELD_COEFFS).exists():
        cfg.BUITEVELD_COEFFS = _BUITEVELD
    import phytospec                                     # noqa: E402  (now imports cleanly)
    phytospec.config = cfg


_prepare_phytospec()

from aquaphyto_eoap.lakes import (SENSORS, QC, RULES, read_spectra, read_hypstar_csv,  # noqa: E402
                                  read_wisp_xlsx, read_chime_csv, qc_spectra,
                                  make_cyano_dataset)

__all__ = ["SENSORS", "QC", "RULES", "read_spectra", "read_hypstar_csv", "read_wisp_xlsx",
           "read_chime_csv", "qc_spectra", "make_cyano_dataset"]
