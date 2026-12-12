"""PROJECT UNKNOWN WORLD - recherche de transits (BLS) + tests de faux positifs.
Reprend la ou il s'est arrete (statut dans research.db). Aucune donnee inventee :
tout vient des courbes TESS SPOC / TESS-SPOC telechargees depuis MAST."""
import sqlite3, sys, time, warnings, traceback, numpy as np, lightkurve as lk
from astropy.timeseries import BoxLeastSquares
warnings.filterwarnings("ignore")
import os; DB = os.path.join(os.path.dirname(os.path.abspath(__file__)), "research.db")
RSUN_RE, G = 109.1, 2.959e-4  # G en AU^3/(Msun j^2)

def lightcurve(tic):
    r = lk.search_lightcurve(f"TIC {tic}", mission="TESS", author=["SPOC", "TESS-SPOC"])
    if len(r) == 0: return None, 0
    df = r.table.to_pandas(); df["k"] = df["mission"]
    keep = df.sort_values("exptime").drop_duplicates("k").index  # 1 produit/secteur (plus court)
    lcs = r[list(keep)].download_all(quality_bitmask="hard")
    out = []
    for l in lcs:
        l = l.remove_nans().normalize()
        l = l.flatten(window_length=int(0.75 / np.nanmedian(np.diff(l.time.value))) | 1)  # fenetre ~18 h
        out.append(l.bin(time_bin_size=10 / 1440))
    lc = lk.LightCurveCollection(out).stitch().remove_nans().remove_outliers(sigma_upper=3, sigma_lower=20)
    return lc, len(keep)

def depth_at(t, f, mask):
    return (1 - np.mean(f[mask])), np.std(f[mask]) / np.sqrt(max(mask.sum(), 1)) if mask.sum() > 1 else np.inf

def analyse(tic, star, lc, it):
    t, f = lc.time.value, lc.flux.value
    base = t.max() - t.min()
    pmax = min(40, base / 3)
    periods = np.exp(np.linspace(np.log(0.5), np.log(pmax), 60000))
    bls = BoxLeastSquares(t, f)
    res = bls.power(periods, [1 / 24, 2 / 24, 3 / 24, 4.5 / 24], objective="snr")
    p = res.power; i = np.argmax(p)
    sde = (p[i] - np.mean(p)) / np.std(p)
    P, t0, D = res.period[i], res.transit_time[i], res.duration[i]
    ph = ((t - t0 + 0.5 * P) % P) - 0.5 * P
    intr = np.abs(ph) < D / 2
    ep = np.round((t - t0) / P).astype(int)
    ntr = len(np.unique(ep[intr]))
    d, ed = depth_at(t, f, intr)
    noise = np.std(f[~intr]); snr = d / noise * np.sqrt(intr.sum())
    do, eo = depth_at(t, f, intr & (ep % 2 == 1)); de, ee = depth_at(t, f, intr & (ep % 2 == 0))
    oe = abs(do - de) / np.hypot(eo, ee)
    ph2 = ((t - t0) % P) - 0.5 * P  # phase 0.5
    sec = np.abs(ph2) < D / 2
    sd, se = depth_at(t, f, sec); secs = sd / se if np.isfinite(se) else 0
    R, M, T = star["rad"] or np.nan, star["mass"] or np.nan, star["teff"]
    a = (G * M * P**2 / (4 * np.pi**2)) ** (1 / 3)
    dexp = P / np.pi * np.arcsin(min(1, R * 0.00465 / a))  # duree attendue b=0
    ratio = D / dexp if dexp > 0 else np.nan
    rp = np.sqrt(max(d, 0)) * R * RSUN_RE
    S = R**2 * (T / 5772) ** 4 / a**2
    hz = int(0.2 <= S <= 1.5); rocky = int(rp < 1.8)
    flags = []
    if sde < 9: flags.append("SDE<9")
    if snr < 7.1: flags.append("SNR<7.1")
    if ntr < 3: flags.append("<3 transits")
    if oe > 3: flags.append("pair/impair differents (binaire?)")
    if secs > 3: flags.append("eclipse secondaire (binaire?)")
    if not (0.25 < ratio < 3): flags.append("duree incompatible avec l'etoile")
    if rp > 20: flags.append("trop grand pour une planete")
    if (star["contratio"] or 0) > 0.2: flags.append("contamination >20%")
    if any(abs(P - k * 13.7) < 0.1 for k in (0.5, 1, 2)): flags.append("alias orbite TESS")
    if any(abs(P - k) < 0.02 for k in (1, 2)): flags.append("alias jour")
    conf = "rejete" if flags else "candidat a verifier (non confirme)"
    hyp = ("Signal periodique compatible avec un transit; necessite verification independante "
           "(centroides, imagerie haute resolution, vitesses radiales)") if not flags else "Probable bruit/systematique ou binaire"
    row = (tic, it, P, t0, D * 24, d * 1e6, snr, sde, ntr, oe, secs, ratio, rp, S, hz, rocky, "; ".join(flags), conf, hyp)
    return row, intr, not flags

def alert(tic, s, row):
    """Seul moment ou on sollicite Claude : un signal passe TOUS les tests."""
    import subprocess, os
    msg = (f"TIC {tic} | P={row[2]:.4f} j | prof={float(row[5]):.0f} ppm | SNR={float(row[6]):.1f} | SDE={row[7]:.1f} | "
           f"{row[8]} transits | Rp~{float(row[12]):.2f} Re | S={row[13]:.2f} Terre | ZH={row[14]} | rocheuse={row[15]}")
    with open(os.path.join(os.path.dirname(DB), "ALERTES_pour_Claude.txt"), "a") as f:
        f.write(f"Claude, verifie ce signal TESS (PROJECT UNKNOWN WORLD), non confirme : {msg}\n")
    try: subprocess.run(["termux-notification", "-t", "PUW : signal a verifier", "-c", msg], timeout=10)
    except Exception: pass

def run(limit_s):
    c = sqlite3.connect(DB); c.row_factory = sqlite3.Row; t_end = time.time() + limit_s
    # priorite : etoiles les plus proches/brillantes
    while time.time() < t_end:
        s = c.execute("select * from targets where status='todo' order by tic limit 1").fetchone()
        if not s: break
        tic = s["tic"]
        try:
            if s["teff"] is None:
                from astroquery.mast import Catalogs
                q = Catalogs.query_object(f"TIC {tic}", catalog="Tic", radius=0.001).to_pandas()
                q = q[q.ID.astype(int) == tic].iloc[0]
                v = lambda k: None if q[k] != q[k] else float(q[k])
                c.execute("update targets set ra=?,dec=?,eclat=?,teff=?,rad=?,mass=?,dist=?,tmag=?,contratio=? where tic=?",
                          (v("ra"), v("dec"), v("eclat"), v("Teff"), v("rad"), v("mass"), v("d"), v("Tmag"), v("contratio"), tic))
                ok_m = 2500 < (v("Teff") or 0) < 7500 and (v("rad") or 99) < 2.5  # toutes etoiles naines (planetes de tous types)
                if not ok_m:
                    c.execute("update targets set status='skip_geante_ou_chaude' where tic=?", (tic,)); c.commit(); print(tic, "ignoree (geante/trop chaude)", flush=True); continue
                s = c.execute("select * from targets where tic=?", (tic,)).fetchone()
            lc, ns = lightcurve(tic)
            if lc is None or len(lc) < 500:
                c.execute("update targets set status='no_data',searched_at=datetime() where tic=?", (tic,)); c.commit(); continue
            for it in (1, 2):  # 2 passes : masque le 1er signal puis cherche un 2e
                row, intr, ok = analyse(tic, s, lc, it)
                c.execute("insert into signals(tic,iter,period,t0,dur_h,depth_ppm,snr,sde,ntransits,odd_even_sigma,secondary_sigma,dur_ratio,rp_re,insol_earth,hz,rocky,flags,confidence,hypothesis) values(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)", row)
                if not ok: break
                alert(tic, s, row)
                lc = lc[~intr]
            c.execute("update targets set status='done',nsectors=?,searched_at=datetime() where tic=?", (ns, tic))
        except Exception as e:
            c.execute("update targets set status='error',note=?,searched_at=datetime() where tic=?", (str(e)[:200], tic))
        c.commit(); print(tic, "ok", flush=True)
    c.execute("insert into runs(msg) values(?)", ("batch fini",)); c.commit()

if __name__ == "__main__":
    run(float(sys.argv[1]) if len(sys.argv) > 1 else 3600)
