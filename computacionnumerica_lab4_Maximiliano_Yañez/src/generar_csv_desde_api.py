#Regenera lluvia_talca.csv y caudal_maule.csv desde los JSON originales de Open-Meteo (data/raw/) y los compara con los CSV de data/. Escribe en results/ para no pisar los datos de entrada.

#Regla clave: en Open-Meteo el valor de 'precipitation' en la hora T es la lluvia de la hora ANTERIOR, asi que P(t) = suma de los valores horarios desde 22-jun 01:00 hasta 22-jun 00:00 + t horas.

import json, os, csv
RAIZ = os.path.join(os.path.dirname(__file__), "..")
RAW = os.path.join(RAIZ, "data", "raw")
OUT = os.path.join(RAIZ, "results")

def lluvia_desde_api():
    h = json.load(open(os.path.join(RAW, "open_meteo_historica_talca.json"), encoding="utf-8"))["hourly"]
    i0 = h["time"].index("2023-06-22T00:00")
    acum = {0: 0.0}; s = 0.0
    for k in range(1, 97):
        s += h["precipitation"][i0 + k]
        acum[k] = round(s, 1)
    return acum  # {t_h: P_mm}

def caudal_desde_api():
    d = json.load(open(os.path.join(RAW, "open_meteo_crecidas_maule.json"), encoding="utf-8"))["daily"]
    # 2023-06-22 es el indice 7 -> t = 0
    return {i - 7: q for i, q in enumerate(d["river_discharge"])}

if __name__ == "__main__":

    from datos import lluvia, caudal
    P = lluvia_desde_api(); Q = caudal_desde_api()
    os.makedirs(OUT, exist_ok=True)

    with open(os.path.join(OUT, "lluvia_talca_desde_api.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["t_h", "P_mm"])
        for t in list(range(0, 97, 3)) + [77, 79]:
            w.writerow([t, P[t]])

    with open(os.path.join(OUT, "caudal_maule_desde_api.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["t_dias", "Q_m3s"])
        for t, q in sorted(Q.items()): w.writerow([t, q])
    P0 = lluvia(); Q0 = caudal()
    
    difs = [t for t in P0 if abs(P0[t] - P[t]) > 1e-9]
    print("Lluvia: puntos de data/lluvia_talca.csv:", len(P0), "| que difieren de la API:", difs)
    print("Caudal: puntos:", len(Q0), "| que difieren de la API:", [t for t in Q0 if abs(Q0[t]-Q[t]) > 1e-9])
    print("P(48) segun la API (dato de respaldo) =", P[48], "mm")
