#P3 - Tasas de variacion: formula central de 3 puntos.
from datos import lluvia, caudal

def central3(f, x, h):
    #f'(x) ~ [f(x+h) - f(x-h)] / (2h)   (error O(h^2))
    return (f(x + h) - f(x - h)) / (2 * h)

if __name__ == "__main__":
    
    P = lluvia(); P[77] = 141.5; P[79] = 148.7  # ya estan en el CSV
    fP = lambda t: P[t]
    print("=== P3.1 P'(t) con h = 3 h ===")
    tabla = {}

    for t in (6, 18, 30, 54, 78):
        tabla[t] = central3(fP, t, 3)

        print(f"P'({t}) = [P({t+3}) - P({t-3})]/6 = ({P[t+3]} - {P[t-3]})/6 = {tabla[t]:.4f} mm/h")
    tmax = max(tabla, key=tabla.get)
    print("Mayor intensidad en la tabla: t =", tmax, "h ->", f"{tabla[tmax]:.4f} mm/h")
    print("Barrido completo (central h=3, solo t con t-3, t+3 disponibles):")
    todos = {t: central3(fP, t, 3) for t in range(3, 94, 3) if (t-3) in P and (t+3) in P}
    for t, v in sorted(todos.items(), key=lambda kv: -kv[1])[:4]:
        print(f"   t={t}: {v:.4f} mm/h")

    print("\n=== P3.2 P'(78) con h = 1 h ===")
    p1 = central3(fP, 78, 1)
    print(f"P'(78) h=1 = ({P[79]} - {P[77]})/2 = {p1:.4f} mm/h")
    print(f"P'(78) h=3 = {tabla[78]:.4f} mm/h ; diferencia = {tabla[78]-p1:.4f} mm/h")

    print("\n=== P3.3 Volumen horario sobre Talca ===")
    A = 232e6  # m2
    vol = tabla[tmax] / 1000 * A
    print(f"{tabla[tmax]:.4f} mm/h = {tabla[tmax]/1000:.6f} m/h ; x {A:.0f} m2 = {vol:,.2f} m3/h = {vol/3600:,.2f} m3/s")
    print(f"Con h=1: {p1/1000*A:,.2f} m3/h")

    print("\n=== P3.4 Q'(t) con h = 1 dia ===")
    Q = caudal(); fQ = lambda t: Q[t]
    dQ = {}

    for t in range(1, 8):
        dQ[t] = central3(fQ, t, 1)
        print(f"Q'({t}) = ({Q[t+1]} - {Q[t-1]})/2 = {dQ[t]:.4f} (m3/s)/dia")
    print("Sube mas rapido: t =", max(dQ, key=dQ.get), f"({max(dQ.values()):.4f})")
    print("Baja mas rapido: t =", min(dQ, key=dQ.get), f"({min(dQ.values()):.4f})")

    for t in range(1, 7):
        if dQ[t] > 0 > dQ[t+1]: print(f"Cambio de signo entre t={t} y t={t+1}")
    print("Q'(0) (extra) =", f"{central3(fQ, 0, 1):.4f}")
