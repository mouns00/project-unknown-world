import sqlite3; c=sqlite3.connect("research.db")
print("Etoiles :", dict(c.execute("select status,count(*) from targets group by status").fetchall()))
print("Candidats a verifier (NON confirmes) :")
for r in c.execute("select tic,period,depth_ppm,snr,rp_re,insol_earth,hz from signals where confidence like 'candidat%'"): print(r)
try:
    print("Etoiles variables analysees :", c.execute("select count(*) from variables").fetchone()[0])
    print("Nouvelles variables a verifier (NON confirmees) :")
    for r in c.execute("select tic,period,amp_ppt,gaia from variables where confidence like 'nouvelle%'"): print(r)
except Exception: pass
