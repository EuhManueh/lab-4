#P1 - Recuperar P(48) con interpolacion de Newton (diferencias divididas).
from datos import lluvia

def tabla_dd(x, y):
    #Tabla de diferencias divididas: T[k][i] = f[x_i,...,x_{i+k}].
    n = len(x)
    T = [list(y)]

    for k in range(1, n):
        T.append([(T[k-1][i+1] - T[k-1][i]) / (x[i+k] - x[i]) for i in range(n-k)])
    return T

def newton_prog(x, T, t):
    #N(t) = f[x0] + f[x0,x1](t-x0) + f[x0,x1,x2](t-x0)(t-x1) + ...
    s, prod = 0.0, 1.0

    for k in range(len(x)):
        s += T[k][0] * prod
        prod *= (t - x[k])
    return s

def newton_regr(x, T, t):
    #N(t) = f[xn] + f[xn-1,xn](t-xn) + f[xn-2,xn-1,xn](t-xn)(t-xn-1) + ...
    n = len(x)
    s, prod = 0.0, 1.0
    for k in range(n):
        s += T[k][n-1-k] * prod
        prod *= (t - x[n-1-k])
    return s

if __name__ == "__main__":
    P = lluvia()
    S = [39, 42, 45, 51, 54]
    y = [P[s] for s in S]
    T = tabla_dd(S, y)
    print("=== P1.1 Tabla de diferencias divididas (orden 0 a 4) ===")

    for i in range(5):
        fila = [f"{T[k][i-k]:.4f}" if i-k >= 0 and i-k < len(T[k]) else "" for k in range(5)]
        print(f"x={S[i]:>3}  " + "  ".join(f"{c:>10}" for c in fila))

    # La tabla anterior alinea f[x_{i-k},...,x_i]; para la progresiva se usa la primera de cada columna
    print("Progresiva (diagonal superior):", [round(T[k][0], 4) for k in range(5)])
    print("Regresiva  (diagonal inferior):", [round(T[k][4-k], 4) for k in range(5)])

    t = 48
    print("\n=== P1.2 ===")
    print("|48-x0| =", abs(t-S[0]), " |48-x4| =", abs(t-S[4]))
    Np = newton_prog(S, T, t); Nr = newton_regr(S, T, t)
    print(f"N_progresiva(48) = {Np:.4f} mm ; N_regresiva(48) = {Nr:.4f} mm")

    print("\n=== P1.3 Error estimado con nodo t=57 ===")
    S6 = S + [57]; y6 = [P[s] for s in S6]
    T6 = tabla_dd(S6, y6)
    f5 = T6[5][0]
    prod = 1.0

    for s in S: prod *= (t - s)
    print("f[x0..x5] =", f"{f5:.8f}")
    print("prod (t-xi) i=0..4 =", prod)
    Eest = f5 * prod
    print(f"Error estimado = {Eest:.4f} mm")
    print(f"N5(48) con el nodo extra = {newton_prog(S6, T6, t):.4f} mm")

    print("\n=== P1.4 ===")
    real = 82.4
    err_abs = abs(real - Np)
    print(f"Error real (real - estimado) = {real-Np:.4f} mm ; absoluto = {err_abs:.4f} mm ; relativo = {err_abs/real*100:.4f} %")
    print(f"Error estimado (P - N)~ = {Eest:.4f} mm")
