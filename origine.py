"""Le signal vient-il bien de la cible ? 1) rapports NASA (SPOC DV) 2) images pixel par pixel."""
import os, tempfile, warnings, numpy as np, lightkurve as lk
import xml.etree.ElementTree as ET
warnings.filterwarnings("ignore")

def rapport_nasa(tic, P, tmp):
    """Decalage de la source mesure par SPOC, pour le rapport couvrant le plus de secteurs."""
    from astroquery.mast import Observations
    obs = Observations.query_criteria(obs_collection="TESS", target_name=str(tic))
    if len(obs) == 0: return None
    noms = [str(r["productFilename"]) for r in Observations.get_product_list(obs) if str(r["productFilename"]).endswith("_dvr.xml")]
    def etendue(n):
        s = n.split("-"); return int(s[2][1:]) - int(s[1][1:])
    for n in sorted(set(noms), key=etendue, reverse=True)[:3]:
        path = os.path.join(tmp, n)
        Observations.download_file("mast:TESS/product/" + n, local_path=path, verbose=False)
        for pr in ET.parse(path).getroot().iter():
            if not pr.tag.endswith("planetResults"): continue
            per = next((float(e.get("value")) for e in pr.iter() if e.get("name") == "orbitalPeriodDays"), None)
            if not per or min(abs(per / P - k) for k in (0.5, 1, 2)) > 0.003: continue
            for e in pr.iter():
                if e.tag.endswith("msTicCentroidOffsets"):
                    for v in e:
                        if v.tag.endswith("meanSkyOffset") and float(v.get("uncertainty")) > 0:
                            return float(v.get("value")), float(v.get("uncertainty"))
    return None

def pixels(tic, ra, dec, P, t0, D, tmp, nmax=10):
    """Une etoile voisine explique-t-elle mieux l'image (hors transit - en transit) que la cible ?"""
    from astroquery.mast import Catalogs
    voisines = Catalogs.query_region(f"{ra} {dec}", radius=2 / 60, catalog="TIC")
    etoiles = [("cible", ra, dec)] + [(str(v["ID"]), v["ra"], v["dec"]) for v in voisines if str(v["ID"]) != str(tic) and float(v["Tmag"]) < 18]
    res = lk.search_targetpixelfile(f"TIC {tic}", mission="TESS", author=["SPOC", "TESS-SPOC"])
    if len(res) == 0: return None
    chi, n = np.zeros(len(etoiles)), 0
    for i in np.unique(np.linspace(0, len(res) - 1, min(nmax, len(res))).astype(int)):
        tpf = res[int(i)].download(quality_bitmask="default", download_dir=tmp)
        t, F = np.asarray(tpf.time.value, float), np.asarray(tpf.flux.value, float)
        ph = ((t - t0 + P / 2) % P) - P / 2; ep = np.round((t - t0) / P)
        d = []
        for k in np.unique(ep[np.abs(ph) < 0.4 * D]):
            dedans = (ep == k) & (np.abs(ph) < 0.4 * D); dehors = (ep == k) & (np.abs(ph) > 0.75 * D) & (np.abs(ph) < 2 * D)
            if dedans.sum() >= 3 and dehors.sum() >= 6: d.append(np.nanmean(F[dehors], 0) - np.nanmean(F[dedans], 0))
        if not d: continue
        diff = np.nanmean(d, 0)
        err = np.nanstd(d, 0) / np.sqrt(len(d)) if len(d) > 2 else np.full(diff.shape, np.nanstd(diff))
        yy, xx = np.mgrid[0:diff.shape[0], 0:diff.shape[1]]
        x0, y0 = tpf.wcs.all_world2pix(ra, dec, 0)
        m = np.isfinite(diff) & (err > 0) & (np.hypot(xx - x0, yy - y0) < 5)
        if m.sum() < 8: continue
        for j, (_, a, b) in enumerate(etoiles):
            x, y = tpf.wcs.all_world2pix(a, b, 0)
            G = np.exp(-((xx - x) ** 2 + (yy - y) ** 2) / (2 * 0.75 ** 2))
            A = np.c_[G[m], np.ones(m.sum())] / err[m][:, None]; v = diff[m] / err[m]
            c = np.linalg.lstsq(A, v, rcond=None)[0]
            if c[0] < 0: c = np.array([0, np.average(diff[m], weights=err[m] ** -2)])
            chi[j] += np.sum((v - A @ c) ** 2)
        n += 1
    if n == 0: return None
    j = int(np.argmin(chi))
    return etoiles[j][0], float(chi[0] - chi[j])

def origine(tic, star, P, t0, D):
    """Renvoie (rejet, note). rejet non vide = la source n'est pas la cible."""
    try:
        with tempfile.TemporaryDirectory() as tmp:
            r = rapport_nasa(tic, P, tmp)
            if r and r[0] > 10 and r[0] > 3 * r[1]:
                return f'source a {r[0]:.0f}" de la cible (rapport NASA)', ""
            p = pixels(tic, star["ra"], star["dec"], P, t0, D, tmp)
            if p is None: return "", "origine non verifiee (pas de pixels)"
            if p[0] != "cible" and p[1] > 9:
                return f"les pixels designent l'etoile voisine TIC {p[0]}", ""
            return "", "origine compatible avec la cible"
    except Exception as e:
        return "", f"origine non verifiee (erreur : {str(e)[:80]})"
