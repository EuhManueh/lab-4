#P5 - Volumenes llovidos sobre Talca y analisis.
from datos import lluvia

AREA_M2 = 232e6      # 232 km2
PISCINA = 2500.0     # m3

if __name__ == "__main__":
    P = lluvia()
    print("=== P5.1 Volumen total ===")
    V = P[96] / 1000 * AREA_M2
    print(f"V = {P[96]}/1000 m * {AREA_M2:.0f} m2 = {V:,.2f} m3 = {V/1e6:.4f} Mm3 = {V/PISCINA:,.2f} piscinas")

    print("\n=== P5.2 Lluvia del 23 y 24 de junio ===")
    est = 82.91; real = 82.4
    for nombre, p48 in (("estimado", est), ("real", real)):
        d23 = p48 - P[24]; d24 = P[72] - p48
        print(f"{nombre:9s}: P(48)={p48} -> 23 jun = {p48}-{P[24]} = {d23:.4f} mm ; 24 jun = {P[72]}-{p48} = {d24:.4f} mm")
    print(f"Cambio 23 jun: {(est-P[24])-(real-P[24]):+.4f} mm ; cambio 24 jun: {(P[72]-est)-(P[72]-real):+.4f} mm")

    print("\n=== P5.3 Comprobacion numerica: integral de i(t) = P(96)-P(0) ===")
    ts = sorted(P)
    # i(t) como diferencias hacia adelante en cada intervalo (mm/h) integradas con rectangulos
    tot = sum((P[ts[k+1]] - P[ts[k]]) / (ts[k+1]-ts[k]) * (ts[k+1]-ts[k]) for k in range(len(ts)-1))
    print(f"Suma de i*dt (intervalos disponibles, sin t=48 en la lista) = {tot:.4f} mm ; P(96)-P(0) = {P[96]-P[0]:.4f} mm")
