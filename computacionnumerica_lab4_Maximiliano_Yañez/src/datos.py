#Lectura de los CSV de data/ (sin pandas, solo csv).


import csv, os
BASE = os.path.join(os.path.dirname(__file__), "..", "data")

def lluvia():
    d = {}
    with open(os.path.join(BASE, "lluvia_talca.csv"), encoding="utf-8") as f:
        for r in csv.DictReader(f):
            if r["P_mm"].strip():
                d[int(r["t_h"])] = float(r["P_mm"])
    return d  # {t [h]: P [mm]}, sin t=48

def caudal():
    d = {}
    with open(os.path.join(BASE, "caudal_maule.csv"), encoding="utf-8") as f:
        for r in csv.DictReader(f):
            d[int(r["t_dias"])] = float(r["Q_m3s"])
    return d  # {t [dias]: Q [m3/s]}
