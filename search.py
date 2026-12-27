"""PROJECT UNKNOWN WORLD - recherche de transits (BLS) + tests de faux positifs.
Reprend la ou il s'est arrete (statut dans research.db). Aucune donnee inventee :
tout vient des courbes TESS SPOC / TESS-SPOC telechargees depuis MAST."""
import sqlite3, sys, time, warnings, traceback, numpy as np, lightkurve as lk
from astropy.timeseries import BoxLeastSquares
from origine import origine
warnings.filterwarnings("ignore")
import os; DB = os.path.join(os.path.dirname(os.path.abspath(__file__)), "research.db")
RSUN_RE, G = 109.1, 2.959e-4  # G en AU^3/(Msun j^2)

def lightcurve(tic):
    r = lk.search_lightcurve(f"TIC {tic}", mission="TESS", author=["SPOC", "TESS-SPOC"])
    if len(r) == 0: return None, 0
    df = r.table.to_pandas(); df["k"] = df["mission"]
    keep = df.sort_values("exptime").drop_duplicates("k").index  # 1 produit/secteur (plus court)
    lcs = r[list(keep)].download_all(quality_bitmask="hard")
    out, raw = [], []
    for l in lcs:
        l = l.remove_nans().normalize()
        raw.append(l.bin(time_bin_size=10 / 1440))
        l = l.flatten(window_length=int(0.75 / np.nanmedian(np.diff(l.time.value))) | 1)  # fenetre ~18 h
        out.append(l.bin(time_bin_size=10 / 1440))
    lc = lk.LightCurveCollection(out).stitch().remove_nans().remove_outliers(sigma_upper=3, sigma_lower=20)
    rw = lk.LightCurveCollection(raw).stitch().remove_nans().remove_outliers(sigma=5)
    return lc, rw, len(keep)

def variable(tic, star, lc):
    """Etoile variable ? Lomb-Scargle sur la courbe NON aplatie, puis verif. catalogues VSX + Gaia."""
    from astropy.timeseries import LombScargle
    t, f = lc.time.value, lc.flux.value
    ls = LombScargle(t, f)
    fr, pw = ls.autopower(minimum_frequency=1 / 13, maximum_frequency=24, samples_per_peak=5)
    i = np.argmax(pw); P = 1 / fr[i]; fap = ls.false_alarm_probability(pw[i])
    ph = (t / P) % 1; b = np.floor(ph * 50).astype(int)
    prof = np.array([np.median(f[b == k]) for k in range(50) if (b == k).sum() > 3])
    amp = np.percentile(prof, 97) - np.percentile(prof, 3)
    noise = np.std(np.diff(f)) / np.sqrt(2) / np.sqrt(len(f) / 50)
    flags = []
    if fap > 1e-10 or pw[i] < 0.1: flags.append("signal faible")
    if amp < 10 * noise or amp < 1e-3: flags.append("amplitude trop faible")
    if any(abs(P - k * 13.7) < 0.3 for k in (0.5, 1)): flags.append("alias orbite TESS")  # pas d'alias jour/nuit dans l'espace
    if (star["contratio"] or 0) > 0.2: flags.append("contamination >20%")
    known = ""
    if not flags:
        import astropy.units as u; from astropy.coordinates import SkyCoord
        from astroquery.vizier import Vizier
        for srv in ("vizier.cds.unistra.fr", "vizier.cfa.harvard.edu"):  # miroir de secours si le CDS repond mal
            try: Vizier(row_limit=1, vizier_server=srv).query_region(SkyCoord(0, 0, unit="deg"), radius=1 * u.arcsec, catalog="B/vsx/vsx"); break
            except Exception: continue
        co = SkyCoord(star["ra"], star["dec"], unit="deg")
        v = Vizier(columns=["Name", "Type", "Period"], vizier_server=srv).query_region(co, radius=2 * u.arcmin, catalog="B/vsx/vsx")
        if len(v): flags.append("variable connue a <2' (VSX): " + ", ".join(map(str, v[0]["Name"][:3])))
        g = Vizier(vizier_server=srv).query_region(co, radius=20 * u.arcsec, catalog="I/358/vclassre")
        if len(g): known = "deja classee par Gaia DR3 (pas dans VSX)"
    conf = "rejete" if flags else "nouvelle variable a verifier (non confirmee)"
    if not flags:  # dossier pret a copier dans le formulaire VSX (envoi manuel par Mouns apres verif de Claude)
        k = [kk for kk in range(50) if (b == kk).sum() > 3][int(np.argmin(prof))]
        ep = P * (k + 0.5) / 50 + np.floor(t.min() / P) * P + 2457000
        dm = 1.0857 * amp; tm = star["tmag"] or float("nan")
        d = os.path.join(os.path.dirname(DB), "dossiers"); os.makedirs(d, exist_ok=True)
        open(os.path.join(d, f"VSX_TIC_{tic}.txt"), "w").write(
            f"DOSSIER VSX (a verifier par Claude avant envoi)\nNom : TIC {tic}\nRA/Dec (J2000, deg) : {star['ra']:.6f} {star['dec']:.6f}\n"
            f"Type : a classer (EA/EW/ROT/DSCT... selon la forme)\nPeriode : {P:.6f} j\nEpoque (min, BJD) : {ep:.4f}\n"
            f"Magnitudes (bande TESS) : max {tm - dm / 2:.3f} / min {tm + dm / 2:.3f} (amplitude {dm:.3f} mag)\n"
            f"Decouvreur : Mounir Ouali\nDonnees : TESS SPOC / TESS-SPOC (MAST), analyse Lomb-Scargle\n"
            f"Catalogues verifies : VSX (rien a <2'), Gaia DR3 : {known or 'non classee'}\n")
    return (tic, float(P), float(amp) * 1e3, float(pw[i]), float(fap), "; ".join(flags), known, conf), not flags

def depth_at(t, f, mask, base=1.0):
    return (base - np.mean(f[mask])), np.std(f[mask]) / np.sqrt(max(mask.sum(), 1)) if mask.sum() > 1 else np.inf

def analyse(tic, star, lc, it, prev_P=None, raw=None):
    t, f = lc.time.value, lc.flux.value
    base = t.max() - t.min()
    pmax = min(40, base / 3)
    periods = np.exp(np.linspace(np.log(0.5), np.log(pmax), 60000))
    bls = BoxLeastSquares(t, f)
    res = bls.power(periods, [0.5 / 24, 0.75 / 24, 1 / 24, 1.5 / 24, 2 / 24, 3 / 24, 4.5 / 24], objective="snr")
    p = res.power; i = np.argmax(p)
    sde = (p[i] - np.mean(p)) / np.std(p)
    P, t0, D = res.period[i], res.transit_time[i], res.duration[i]
    for _ in range(2):  # si la "secondaire" a la meme profondeur que le transit, la vraie periode est P/2
        ph = ((t - t0 + 0.5 * P) % P) - 0.5 * P
        intr = np.abs(ph) < D / 2
        ep = np.round((t - t0) / P).astype(int)
        ntr = len(np.unique(ep[intr]))
        ph2 = ((t - t0) % P) - 0.5 * P  # phase 0.5
        sec = np.abs(ph2) < D / 2
        far = (np.abs(ph) > 1.5 * D) & ~sec  # fond loin du transit et de la secondaire
        f0 = np.median(f[far]) if far.sum() > 10 else 1.0
        d, ed = depth_at(t, f, intr, f0)
        noise = np.std(f[~intr]); snr = d / noise * np.sqrt(intr.sum())
        do, eo = depth_at(t, f, intr & (ep % 2 == 1), f0); de, ee = depth_at(t, f, intr & (ep % 2 == 0), f0)
        oe = abs(do - de) / np.hypot(eo, ee)
        sd, se = depth_at(t, f, sec, f0); secs = sd / se if np.isfinite(se) else 0
        if secs > 3 and abs(sd - d) < 3 * np.hypot(se, ed): P /= 2; continue
        break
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
    if raw is not None:  # courbe NON aplatie repliee a P : si l'etoile varie bien plus fort que la "baisse", c'est un reste de variabilite
        tr, fr = raw.time.value, raw.flux.value; k = np.floor(((tr - t0) / P % 1) * 40).astype(int)
        pr = np.array([np.median(fr[k == j]) for j in range(40) if (k == j).sum() > 3])
        if len(pr) > 20 and d > 0 and (np.percentile(pr, 97) - np.percentile(pr, 3)) > 3 * d: flags.append("l'etoile varie fortement a cette periode (pas un transit)")
    if prev_P and any(abs(P / prev_P - k) < 0.01 for k in (0.5, 1, 2)): flags.append("meme periode que le signal precedent (reste du 1er)")
    if not (0.25 < ratio < 1.3): flags.append("duree incompatible avec l'etoile")  # dexp = duree MAX (b=0) : plus long = pas une planete
    if secs < -3: flags.append("eclaircissement a la phase 0.5 (modulation, pas un transit)")
    # ondulation reguliere ? une sinusoide (P et P/2) explique-t-elle aussi bien la courbe que le transit en creneau ?
    phs = 2 * np.pi * ((t - t0) / P % 1)
    X = np.vstack([np.ones_like(t), np.sin(phs), np.cos(phs), np.sin(2 * phs), np.cos(2 * phs)]).T
    rs = f - X @ np.linalg.lstsq(X, f, rcond=None)[0]
    rb = f - np.where(intr, f0 - d, f0)
    if np.sum(rs**2) <= np.sum(rb**2): flags.append("une ondulation reguliere explique aussi bien le signal (variabilite)")
    if rp > 20: flags.append("trop grand pour une planete")
    if (star["contratio"] or 0) > 0.2: flags.append("contamination >20%")
    if any(abs(P - k * 13.7) < 0.1 for k in (0.5, 1, 2)): flags.append("alias orbite TESS")
    if any(abs(P - k) < 0.02 for k in (1, 2)): flags.append("alias jour")
    conf = "rejete" if flags else "candidat a verifier (non confirme)"
    hyp = ("Signal periodique compatible avec un transit; necessite verification independante "
           "(centroides, imagerie haute resolution, vitesses radiales)") if not flags else "Probable bruit/systematique ou binaire"
    row = (tic, it, P, t0, D * 24, d * 1e6, snr, sde, ntr, oe, secs, ratio, rp, S, hz, rocky, "; ".join(flags), conf, hyp)
    return row, intr, not flags

def alert(tic, s, row, note=""):
    """Seul moment ou on sollicite Claude : un signal passe TOUS les tests."""
    import subprocess, os
    msg = (f"TIC {tic} | P={row[2]:.4f} j | prof={float(row[5]):.0f} ppm | SNR={float(row[6]):.1f} | SDE={row[7]:.1f} | "
           f"{row[8]} transits | Rp~{float(row[12]):.2f} Re | S={row[13]:.2f} Terre | ZH={row[14]} | rocheuse={row[15]} | {note}")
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
            lc, rw, ns = lightcurve(tic)
            if lc is None or len(lc) < 500:
                c.execute("update targets set status='no_data',searched_at=datetime() where tic=?", (tic,)); c.commit(); continue
            try:
                vr, vok = variable(tic, s, rw)
                c.execute("create table if not exists variables(tic int, period real, amp_ppt real, power real, fap real, flags text, gaia text, confidence text, created_at text default current_timestamp)")
                c.execute("insert into variables(tic,period,amp_ppt,power,fap,flags,gaia,confidence) values(?,?,?,?,?,?,?,?)", vr)
                if vok:
                    with open(os.path.join(os.path.dirname(DB), "ALERTES_pour_Claude.txt"), "a") as fh:
                        fh.write(f"Claude, verifie cette ETOILE VARIABLE peut-etre nouvelle (pas dans VSX) : TIC {tic} | P={vr[1]:.4f} j | amplitude={vr[2]:.1f} ppt | {vr[6]}\n")
            except Exception as e: print(tic, "variable: erreur", e, flush=True)
            prev_P = None
            for it in (1, 2):  # 2 passes : masque le 1er signal puis cherche un 2e
                row, intr, ok = analyse(tic, s, lc, it, prev_P, rw)
                rejet, note = origine(tic, s, row[2], row[3], row[4] / 24) if ok else ("", "")
                if rejet: row = row[:16] + (rejet, "rejete", "Signal provenant d'une etoile voisine")
                c.execute("insert into signals(tic,iter,period,t0,dur_h,depth_ppm,snr,sde,ntransits,odd_even_sigma,secondary_sigma,dur_ratio,rp_re,insol_earth,hz,rocky,flags,confidence,hypothesis) values(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)", row)
                if not ok: break
                if not rejet: alert(tic, s, row, note)  # signal voisin : pas d'alerte, mais on le masque et on cherche le 2e
                P1, t01, D1 = row[2], row[3], row[4] / 24; prev_P = P1
                tt = lc.time.value; lc = lc[~(np.abs(((tt - t01 + 0.5 * P1) % P1) - 0.5 * P1) < D1)]  # masque 2x la duree
            c.execute("update targets set status='done',nsectors=?,searched_at=datetime() where tic=?", (ns, tic))
        except Exception as e:
            c.execute("update targets set status='error',note=?,searched_at=datetime() where tic=?", (str(e)[:200], tic))
        c.commit(); print(tic, "ok", flush=True)
    c.execute("insert into runs(msg) values(?)", ("batch fini",)); c.commit()

if __name__ == "__main__":
    run(float(sys.argv[1]) if len(sys.argv) > 1 else 3600)
