import sqlite3; c=sqlite3.connect("research.db")
print("Etoiles :", dict(c.execute("select status,count(*) from targets group by status").fetchall()))
print("Candidats a verifier (NON confirmes) :")
for r in c.execute("select tic,period,depth_ppm,snr,rp_re,insol_earth,hz from signals where confidence like 'candidat%'"): print(r)
