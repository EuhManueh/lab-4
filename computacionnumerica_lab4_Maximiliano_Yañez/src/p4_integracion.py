#P4 - Volumen evacuado por el Maule: Newton-Cotes compuestas por bloques.
from datos import caudal

H = 86400.0  # s por dia

def trapecio(f, h):
    #sum h/2 (f_i + f_{i+1}) en cada tramo
    return sum(h/2*(f[i] + f[i+1]) for i in range(len(f)-1))

def simpson13(f, h):
    #bloques de 2 tramos: h/3 (f0 + 4 f1 + f2)
    return sum(h/3*(f[i] + 4*f[i+1] + f[i+2]) for i in range(0, len(f)-1, 2))

def simpson38(f, h):
    #bloques de 3 tramos: 3h/8 (f0 + 3 f1 + 3 f2 + f3)
    return sum(3*h/8*(f[i] + 3*f[i+1] + 3*f[i+2] + f[i+3]) for i in range(0, len(f)-1, 3))

def boole(f, h):
    #bloques de 4 tramos: 2h/45 (7 f0 + 32 f1 + 12 f2 + 32 f3 + 7 f4)
    return sum(2*h/45*(7*f[i] + 32*f[i+1] + 12*f[i+2] + 32*f[i+3] + 7*f[i+4]) for i in range(0, len(f)-1, 4))

if __name__ == "__main__":
    Q = caudal()
    f = [Q[t] for t in range(0, 13)]
    print("nodos:", len(f))
    res = {}
    print("=== Bloques ===")
    for nombre, fn, b in (("Trapecio", trapecio, 1), ("Simpson 1/3", simpson13, 2),
                          ("Simpson 3/8", simpson38, 3), ("Boole n=4", boole, 4)):
        V = fn(f, H); res[nombre] = V
        print(f"{nombre:12s}: V = {V:,.2f} m3 = {V/1e6:,.4f} Mm3  (en m3/s*dia: {V/H:,.4f})")
    print("\nDetalle por bloque (Mm3):")


    for i in range(0, 12, 2):
        print(f"  Simpson [{i},{i+2}] =", f"{simpson13(f[i:i+3], H)/1e6:.4f}")
    for i in range(0, 12, 3):
        print(f"  Simpson3/8 [{i},{i+3}] =", f"{simpson38(f[i:i+4], H)/1e6:.4f}")
    for i in range(0, 12, 4):
        print(f"  Boole [{i},{i+4}] =", f"{boole(f[i:i+5], H)/1e6:.4f}")
    print("\n=== P4.5 Exceso ===")
    base = 268.15 * 12 * H
    exceso = res["Simpson 1/3"] - base
    print(f"Volumen base = 268.15*12*86400 = {base:,.2f} m3 = {base/1e6:.4f} Mm3")
    print(f"Exceso = {exceso/1e6:.4f} Mm3 ; % de Colbun (1544 Mm3) = {exceso/1e6/1544*100:.4f} %")
    print("\nDiferencias respecto a Simpson 1/3 (%):")
    for k, v in res.items(): print(f"  {k}: {(v-res['Simpson 1/3'])/res['Simpson 1/3']*100:.4f} %")
