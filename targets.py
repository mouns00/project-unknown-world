"""PROJECT UNKNOWN WORLD - selection des cibles.
Cibles : naines M proches (rocheuses + zone habitable faciles a detecter),
pres des poles ecliptiques (beaucoup de secteurs TESS => periodes longues),
en EXCLUANT toutes les TOI et tous les hotes de planetes connues."""
import sqlite3, io, urllib.request, urllib.parse, pandas as pd
from astroquery.mast import Catalogs

import os; DB = os.path.join(os.path.dirname(os.path.abspath(__file__)), "research.db")
TAP = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?format=csv&query="

def tap(q):
    return pd.read_csv(io.BytesIO(urllib.request.urlopen(TAP + urllib.parse.quote(q), timeout=120).read()))

def init():
    c = sqlite3.connect(DB)
    c.executescript("""
    create table if not exists targets(tic integer primary key, ra real, dec real, eclat real,
      teff real, rad real, mass real, dist real, tmag real, contratio real,
      status text default 'todo', nsectors int, searched_at text, note text);
    create table if not exists signals(id integer primary key, tic int, iter int, period real, t0 real,
      dur_h real, depth_ppm real, snr real, sde real, ntransits int, odd_even_sigma real,
      secondary_sigma real, dur_ratio real, rp_re real, insol_earth real, hz int, rocky int,
      flags text, confidence text, hypothesis text, created_at text default current_timestamp);
    create table if not exists runs(id integer primary key, at text default current_timestamp, msg text);
    create table if not exists excluded(tic integer primary key, why text);""")
    return c

if __name__ == "__main__":
    c = init()
    toi = tap("select distinct tid from toi")
    ps = tap("select distinct tic_id from pscomppars where tic_id is not null")
    ex = set(toi.tid.astype(int)) | {int(str(s).split()[-1]) for s in ps.tic_id}
    c.executemany("insert or ignore into excluded values(?,?)", [(t, "TOI/planete connue") for t in ex])
    from astroquery.mast import Observations
    import numpy as np
    obs = pd.concat([Observations.query_criteria(obs_collection="TESS", dataproduct_type="timeseries",
          provenance_name="SPOC", s_ra=ra, s_dec=de).to_pandas() for ra, de in (([240, 300], [55, 78]), ([60, 120], [-78, -55]), ([0, 360], [78, 90]), ([0, 360], [-90, -78]))])
    cnt = obs.groupby("target_name").size()
    ids = [int(x) for x in cnt[cnt >= 6].index if str(x).isdigit() and int(x) not in ex]
    rows = [(i,) for i in ids]
    c.executemany("insert or ignore into targets(tic) values(?)", rows)
    c.execute("insert into runs(msg) values(?)", (f"targets: {len(rows)} cibles, {len(ex)} exclues (TOI+hotes connus)",))
    c.commit(); print(len(rows), "cibles;", len(ex), "exclues")
