"""
aquaphyto_eoap/lakes.py
=======================
Cyanobacteria product for any sensor (Hypstar, WISP, CHIME-simulated, PANTHYR):
readers, quality control and daily detection.

Same code as notebook 05_cyano_normalization_sensitivity_v2 (§2 loaders, §3.2 QC,
detection rule D²(620) > 0), kept OUTSIDE phytospec. The spectral computations
themselves come from phytospec.cyano (unchanged).
"""

import re
from pathlib import Path
from typing import Union

import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d, median_filter

from phytospec import cyano as cy

# ── sensors ────────────────────────────────────────────────────────────────────
#   refl         'rhow' (dimensionless) or 'Rrs' [sr-1]
#   native_fwhm  instrument resolution [nm] (None → sampling interval)
#   tz           time zone of timestamps that carry no zone
#   simulated    noise-free simulated spectra → no smoothing
SENSORS = {
    "panthyr": dict(refl="rhow", native_fwhm=None, tz="UTC", simulated=False),
    "hypstar": dict(refl="rhow", native_fwhm=3.0,  tz=None,  simulated=False),
    "wisp":    dict(refl="Rrs",  native_fwhm=5.0,  tz="UTC", simulated=False),
    "chime":   dict(refl="Rrs",  native_fwhm=None, tz="UTC", simulated=True),
}

# ── QC thresholds (notebook 05 v2 §3.2) ───────────────────────────────────────
QC = dict(
    rho_max_rhow=0.10,    # open-water upper bound for ρw (ice/snow test); Rrs: /π
    flat_ratio=1.5,       # R(560)/R(440) below this = spectrally flat (white surface)
    nan_max_frac=0.05,    # max NaN fraction in 400–700 nm
    max_gap=2,            # max consecutive NaN bands in 400–700 nm
    glint_ratio=0.5,      # reject if median R(840–860) ≥ 0.5 · max R(540–590)
    time_window=(8, 14),  # UTC hours kept when timestamps carry a time; None = all
    ed_min_frac=0.5,      # keep Ed(550) ≥ 50 % of the daily maximum (when Ed is available)
    spike_z=8.0,          # spectral spike: robust z-score …
    spike_min=0.02,       # … and minimum relative size
)


# ── readers ──────────────────────────────────────────────────────────────────
# Same loaders as notebook 05_cyano_normalization_sensitivity_v2 §2, moved here so that the
# notebooks and the EOAP share one implementation. All return a dict
#   times (DatetimeIndex, UTC, tz-naive), wl (n_wl,), R (n, n_wl), Ed (n, n_wl) or None

_WL_RE = re.compile(r"(\d{3,4}(?:\.\d+)?)")


def read_hypstar_csv(path: Union[str, Path]) -> dict:
    """Hypstar export: column 'Date' (YYYYMMDD) + one column per wavelength (ρw)."""
    df = pd.read_csv(path)
    t = pd.to_datetime(df["Date"].astype(str), format="%Y%m%d")
    wl = df.columns[1:].astype(float).values
    return dict(times=pd.DatetimeIndex(t), wl=wl, R=df.iloc[:, 1:].to_numpy(float), Ed=None)


def read_wisp_xlsx(path: Union[str, Path], block: str = "level2.reflectance") -> dict:
    """WISPcloud workbook: one sheet per period, blocks 'level2.reflectance' (Rrs) and 'ed.irradiance'."""
    xl = pd.ExcelFile(path)
    T, RR, EE = [], [], []
    wl_ = None
    for sh in xl.sheet_names:
        df = pd.read_excel(xl, sh, header=None)
        hr = df.index[df.iloc[:, 0].astype(str).str.strip() == "ID"][0]
        starts = {str(v).split(" (")[0].strip().replace(",", "."): i
                  for i, v in df.iloc[hr - 1].items() if pd.notna(v) and i >= 4}
        body = df.iloc[hr + 1:].reset_index(drop=True)

        def blk(name):
            i0 = starts[name]
            hdr = pd.to_numeric(df.iloc[hr, i0:i0 + 600], errors="coerce").values
            n = int(np.argmax(np.diff(hdr) <= 0) + 1) if np.any(np.diff(hdr) <= 0) else len(hdr)
            return hdr[:n].astype(float), body.iloc[:, i0:i0 + n].apply(pd.to_numeric, errors="coerce").to_numpy(float)

        wl_, R_ = blk(block)
        _, E_ = blk("ed.irradiance")
        T.append(pd.to_datetime(body[2].astype(str).str[:10] + " " + body[3].astype(str), format="mixed"))
        RR.append(R_)
        EE.append(E_)
    return dict(times=pd.DatetimeIndex(pd.concat(T).values), wl=wl_, R=np.vstack(RR), Ed=np.vstack(EE))


def read_chime_csv(path: Union[str, Path]) -> dict:
    """AQUATIME CHIME-simulated / convolved CSV: a time column + one column per band centre (Rrs)."""
    df = pd.read_csv(path)
    cand = {}
    for c in df.columns:
        m = _WL_RE.search(str(c))
        if m and 350 <= float(m.group(1)) <= 1000 and pd.api.types.is_numeric_dtype(df[c]):
            cand[c] = (_WL_RE.sub("", str(c)), float(m.group(1)))
    prefix = pd.Series([p for p, _ in cand.values()]).mode()[0]
    cols = [c for c, (p, _) in cand.items() if p == prefix]
    other = [c for c in df.columns if c not in cols]
    tcol = next((c for c in other if any(k in str(c).lower() for k in ("date", "time"))), other[0])
    wl_ = np.array([cand[c][1] for c in cols])
    o = np.argsort(wl_)
    return dict(times=pd.DatetimeIndex(pd.to_datetime(df[tcol])), wl=wl_[o],
                R=df[cols].to_numpy(float)[:, o], Ed=None)


_READERS = {"hypstar": read_hypstar_csv, "wisp": read_wisp_xlsx, "chime": read_chime_csv}


def read_spectra(paths, sensor: str, tz: str = None) -> dict:
    """
    Read one or several files of the same sensor, convert times to UTC (tz-naive),
    sort them and drop duplicated timestamps (first kept).

    sensor : 'hypstar' | 'wisp' | 'chime'
    tz     : time zone of timestamps that carry a time of day and no zone (None = leave as is)
    """
    if sensor not in _READERS:
        raise ValueError(f"unknown sensor '{sensor}'; options: {sorted(_READERS)}")
    parts = [_READERS[sensor](p) for p in ([paths] if isinstance(paths, (str, Path)) else paths)]
    wl = parts[0]["wl"]
    for p in parts[1:]:
        if not np.allclose(p["wl"], wl):
            raise ValueError("files have different wavelength grids")
    t = pd.DatetimeIndex(np.concatenate([p["times"].values for p in parts]))
    if parts[0]["times"].tz is not None:
        t = pd.DatetimeIndex(pd.concat([p["times"].to_series() for p in parts]).dt.tz_convert("UTC")).tz_localize(None)
    elif tz and (t.hour != 0).any():
        t = t.tz_localize(tz).tz_convert("UTC").tz_localize(None)
    R = np.vstack([p["R"] for p in parts])
    Ed = np.vstack([p["Ed"] for p in parts]) if all(p["Ed"] is not None for p in parts) else None
    o = np.argsort(t.values, kind="stable")
    t, R = t[o], R[o]
    Ed = Ed[o] if Ed is not None else None
    keep = ~t.duplicated(keep="first")
    n_dup = int((~keep).sum())
    print(f"[lakes] {sensor}: {int(keep.sum())} spectra ({n_dup} duplicated timestamps removed), "
          f"{len(wl)} bands {wl[0]:.1f}-{wl[-1]:.1f} nm")
    return dict(times=t[keep], wl=np.asarray(wl, float), R=R[keep],
                Ed=Ed[keep] if Ed is not None else None, n_duplicates=n_dup)


# ── quality control ───────────────────────────────────────────────────────────

def qc_spectra(times: pd.DatetimeIndex,
               wl:    np.ndarray,
               R:     np.ndarray,
               Ed:    np.ndarray = None,
               refl:  str = "Rrs",
               time_window = QC["time_window"]) -> tuple[np.ndarray, dict]:
    """
    QC for the cyanobacteria product, any sensor (same tests as notebook 05 v2 §3.2;
    thresholds in aquaphyto_eoap.QC).

    Tests (a spectrum is rejected if it fails any of them)
    -----
    empty       no valid value in 400–700 nm
    too_bright  visible maximum ≥ RHO_MAX and spectrally flat R(560)/R(440) < FLAT_RATIO (ice/snow)
    negative    any negative value in 400–700 nm
    nan         NaN fraction > NAN_MAX_FRAC or a NaN gap > MAX_GAP bands in 400–700 nm
    glint       median R(840–860) ≥ GLINT_RATIO · max R(540–590)   (only if the grid reaches 860 nm)
    time        outside time_window (UTC hours), only when timestamps carry a time of day
    irradiance  Ed(550) < ED_MIN_FRAC · daily maximum              (only if Ed is given)
    spike       spectral spike in 450–720 nm                         (only for Δλ ≤ 5 nm)

    Returns
    -------
    keep : bool array (True = spectrum passes)
    log  : dict with counts per test
    """
    wl = np.asarray(wl, float); R = np.asarray(R, float)
    N = len(R)
    vis = (wl >= 400) & (wl <= 700)
    Rv = R[:, vis]
    rho_max = QC["rho_max_rhow"] if refl == "rhow" else QC["rho_max_rhow"] / np.pi
    tests = {}

    def longest_nan_run(row):
        best = run = 0
        for isn in np.isnan(row):
            run = run + 1 if isn else 0
            best = max(best, run)
        return best

    with np.errstate(invalid="ignore", divide="ignore"):
        tests["empty"] = ~np.isfinite(Rv).any(axis=1)
        vis_max = np.nan_to_num(np.nanmax(np.where(np.isfinite(Rv), Rv, -np.inf), axis=1), neginf=0)
        r440 = np.nanmean(R[:, (wl >= 430) & (wl <= 450)], axis=1)
        r560 = np.nanmean(R[:, (wl >= 550) & (wl <= 570)], axis=1)
        tests["too_bright"] = (vis_max >= rho_max) & ((r560 / r440) < QC["flat_ratio"])
        tests["negative"] = (np.nan_to_num(Rv, nan=0.0) < 0).any(axis=1)
        tests["nan"] = (np.isnan(Rv).mean(axis=1) > QC["nan_max_frac"]) | \
                       (np.array([longest_nan_run(r) for r in Rv]) > QC["max_gap"])
        if wl[-1] >= 860:
            nir = np.nanmedian(R[:, (wl >= 840) & (wl <= 860)], axis=1)
            grn = np.nanmax(R[:, (wl >= 540) & (wl <= 590)], axis=1)
            tests["glint"] = np.nan_to_num(nir / grn, nan=0.0) >= QC["glint_ratio"]
    has_time = bool((times.hour != 0).any())
    tests["time"] = (~times.hour.isin(range(*time_window))) if (has_time and time_window) \
        else np.zeros(N, bool)
    if Ed is not None:
        e = pd.Series(np.asarray(Ed, float)[:, np.argmin(np.abs(wl - 550))])
        tests["irradiance"] = (e / e.groupby(times.normalize().values).transform("max")).values < QC["ed_min_frac"]
    if float(np.median(np.diff(wl))) <= 5.0:
        sp = (wl >= 450) & (wl <= 720)
        Rs = np.nan_to_num(R[:, sp])
        mf = median_filter(Rs, size=(1, 3), mode="nearest")
        with np.errstate(invalid="ignore", divide="ignore"):
            score = np.nanmax(np.abs(Rs - mf) / np.abs(mf), axis=1)
        med = np.nanmedian(score)
        mad = 1.4826 * np.nanmedian(np.abs(score - med))
        z = (score - med) / mad if mad > 0 else np.zeros_like(score)
        tests["spike"] = (np.nan_to_num(z) > QC["spike_z"]) & (score > QC["spike_min"])

    keep = np.ones(N, dtype=bool)
    log = {}
    for k, v in tests.items():
        v = np.asarray(v, bool)
        keep &= ~v
        log[f"{k}_removed"] = int(v.sum())
    log["total_input"] = N
    log["total_kept"] = int(keep.sum())
    print("\n[qc] Spectra QC (cyano)")
    for k, v in log.items():
        print(f"     {k:25s}: {v}")
    return keep, log


# ── daily detection ───────────────────────────────────────────────────────────

# Decision rules: feature → (threshold, direction); Cy+ if direction·(value − threshold) > 0
RULES = {"D2_620": (0.0, +1), "D2_552": (0.0, -1)}
SNR_MIN = 1.0      # |value − threshold| / noise below this → "undetermined"
N_MC = 100         # Monte-Carlo realisations (one spectrum per day)
RNG_SEED = 42


def make_cyano_dataset(times: pd.DatetimeIndex,
                       wl: np.ndarray,
                       R: np.ndarray,
                       smooth_fwhm: float = None,
                       native_fwhm: float = None,
                       use_snr: bool = True,
                       snr_min: float = SNR_MIN,
                       n_mc: int = N_MC,
                       seed: int = RNG_SEED) -> pd.DataFrame:
    """
    Daily cyanobacteria detection with three classes: Cy+ / Cy- / undetermined
    (same processing as notebook 05 v2 §3.2 gap filling, §5.1 features, §6 daily values,
    noise and classification).

    1. interior NaN gaps along wavelength are filled by linear interpolation
       (only short gaps survive qc_spectra);
    2. D²(620) and D²(552.5) per spectrum with phytospec.cyano.cyano_features
       (smoothing in nm, explicit 3-point second derivative, no normalisation);
    3. daily median per calendar day (UTC);
    4. noise of the daily value (only if use_snr; False for noise-free simulated spectra):
         * several spectra per day (> 50 % of days with ≥ 3 spectra, e.g. WISP):
           within-day inter-quartile range (days with < 3 spectra: unknown noise);
         * otherwise (one spectrum per day, e.g. Hypstar): Monte-Carlo — Gaussian noise with
           the std of the high-frequency residual (750–800 nm, or 400–700 nm) added to the
           first spectrum of the day, propagated through the full chain, divided by √n;
    5. class: Cy+ / Cy- by the rule (D²(620) > 0; D²(552.5) < 0), "undetermined" when
       |value| / noise < snr_min, when the noise is unknown, or when the value is NaN.

    Returns
    -------
    pd.DataFrame: date, n_spectra, D2_620, D2_620_noise, CY_CLASS, D2_552, D2_552_noise, D2_552_CLASS
                  attrs["noise_method"] describes the noise model used.
    """
    R = np.array(R, float, copy=True)
    wl = np.asarray(wl, float)
    for i, r in enumerate(R):
        f = np.isfinite(r)
        if f.any() and not f.all():
            R[i] = np.interp(wl, wl[f], r[f])

    feats, info = cy.cyano_features(R, wl, smooth_fwhm=smooth_fwhm, native_fwhm=native_fwhm)
    dates = pd.DatetimeIndex(times).normalize()
    spec = pd.DataFrame({"date": dates, **{f: np.asarray(feats[f], float) for f in RULES}})
    g = spec.groupby("date")
    day = pd.DataFrame({"n_spectra": g.size()})
    for f in RULES:
        day[f] = g[f].median()
        day[f + "_iqr"] = g[f].quantile(0.75) - g[f].quantile(0.25)
    multi = (day.n_spectra >= 3).mean() > 0.5

    if not use_snr:
        method = "none (simulated spectra - rule only)"
        for f in RULES:
            day[f + "_noise"] = np.nan
    elif multi:
        method = "within-day IQR"
        for f in RULES:
            day[f + "_noise"] = day[f + "_iqr"].where(day.n_spectra >= 3)
    else:
        method = f"Monte-Carlo ({n_mc} realisations)"
        rng = np.random.default_rng(seed)
        step = cy.check_grid(wl)
        nirw = (wl >= 750) & (wl <= 800) if wl[-1] >= 800 else (wl >= 400) & (wl <= 700)

        def mc_noise(r):
            resid = r[nirw] - gaussian_filter1d(r, max(1.0, 5.0 / step), mode="nearest")[nirw]
            sims = r[None, :] + rng.normal(0, np.std(resid), (n_mc, r.size))
            fs, _ = cy.cyano_features(sims, wl, smooth_fwhm=smooth_fwhm, native_fwhm=native_fwhm)
            return {f: np.nanstd(fs[f]) for f in RULES}

        first = spec.drop_duplicates("date").index
        nz = pd.DataFrame([mc_noise(R[i]) for i in first],
                          index=pd.DatetimeIndex(spec.loc[first, "date"].values))
        for f in RULES:
            day[f + "_noise"] = nz[f] / np.sqrt(day.n_spectra)

    for f, (thr, sgn) in RULES.items():
        v, nse = day[f].values, day[f + "_noise"].values
        cls = np.where(sgn * (v - thr) > 0, "Cy+", "Cy-").astype(object)
        with np.errstate(divide="ignore", invalid="ignore"):
            snr = np.abs(v - thr) / nse
        if use_snr:
            cls[~(snr >= snr_min)] = "undetermined"          # also when the noise is unknown
        cls[~np.isfinite(v)] = "undetermined"
        day["CY_CLASS" if f == "D2_620" else f + "_CLASS"] = cls

    day = day.reset_index()[["date", "n_spectra", "D2_620", "D2_620_noise", "CY_CLASS",
                             "D2_552", "D2_552_noise", "D2_552_CLASS"]]
    day.attrs["noise_method"] = method
    c = day.CY_CLASS.value_counts()
    print(f"[lakes] Cyano: {len(spec)} spectra -> {len(day)} days | grid {info['step']:.2f} nm, "
          f"effective resolution {info['effective_resolution']:.1f} nm | noise: {method}")
    print(f"        D2(620): Cy+ {c.get('Cy+', 0)} | Cy- {c.get('Cy-', 0)} | "
          f"undetermined {c.get('undetermined', 0)} days")
    return day
