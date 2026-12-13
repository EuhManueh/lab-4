#P2 - Peak de la crecida: Vandermonde, Lagrange y optimizacion de P3(t).
import math
from datetime import datetime, timedelta
from datos import caudal

def resolver(A, B):
    #Eliminacion gaussiana con pivoteo parcial (implementacion propia).
    n = len(A)
    M = [A[i][:] + [B[i]] for i in range(n)]

    for k in range(n):
        p = max(range(k, n), key=lambda i: abs(M[i][k]))
        M[k], M[p] = M[p], M[k]
        for i in range(k+1, n):
            m = M[i][k] / M[k][k]
            for j in range(k, n+1):
                M[i][j] -= m * M[k][j]
    x = [0.0]*n

    for i in range(n-1, -1, -1):
        x[i] = (M[i][n] - sum(M[i][j]*x[j] for j in range(i+1, n))) / M[i][i]
    return x

def vandermonde(xs):
    n = len(xs)
    return [[x**(n-1-j) for j in range(n)] for x in xs]  # columnas x^(n-1) ... x^0

def horner(coef, t):  # coef de mayor a menor grado
    s = 0.0

    for c in coef: s = s*t + c
    return s

def lagrange(xs, ys, t):
    s = 0.0

    for i in range(len(xs)):
        L = 1.0

        for j in range(len(xs)):
            if j != i: L *= (t - xs[j]) / (xs[i] - xs[j])
        s += ys[i]*L
    return s

def fecha(t_dias):
    base = datetime(2023, 6, 22, 0, 0)
    return base + timedelta(days=t_dias)

if __name__ == "__main__":
    Q = caudal()
    xs = [0, 1, 2, 3]; ys = [Q[x] for x in xs]
    print("=== P2.1 Sistema de Vandermonde AX=B (X=[a3,a2,a1,a0]) ===")
    A = vandermonde(xs)

    for f, b in zip(A, ys): print(f, "|", b)
    a = resolver(A, ys)
    print("a3,a2,a1,a0 =", [round(c, 4) for c in a])

    print("\n=== P2.2 Lagrange vs Vandermonde en t=2.5 ===")
    print(f"Vandermonde P3(2.5) = {horner(a, 2.5):.4f} m3/s")
    print(f"Lagrange    P3(2.5) = {lagrange(xs, ys, 2.5):.4f} m3/s") 
    
    for i in range(4):
        den = 1.0
        for j in range(4):
            if j != i: den *= (xs[i]-xs[j])
        print(f"L{i}: denominador = {den}, coef = {ys[i]/den:.4f}")

    print("\n=== P2.3 Peak con P3 ===")
    a3, a2, a1, a0 = a
    A2, B1, C0 = 3*a3, 2*a2, a1
    disc = B1**2 - 4*A2*C0
    r1 = (-B1 + math.sqrt(disc)) / (2*A2); r2 = (-B1 - math.sqrt(disc)) / (2*A2)
    print(f"P3'(t) = {A2:.4f} t^2 + {B1:.4f} t + {C0:.4f}; disc = {disc:.4f}")
    print(f"raices: {r1:.4f}, {r2:.4f}")

    for r in (r1, r2):
        print(f"  t={r:.4f}: P3''= {6*a3*r+2*a2:.4f}, P3 = {horner(a, r):.4f} m3/s")
    tp = r1 if 6*a3*r1+2*a2 < 0 else r2
    print(f"t* = {tp:.4f} dias -> {fecha(tp)} ; Qmax = {horner(a, tp):.4f} m3/s")
    print(f"  horas desde 24 jun 00:00: {(tp-2)*24:.2f} h")

    print("\n=== P2.4 Grado 2 con S={1,2,3} ===")
    x2 = [1, 2, 3]; y2 = [Q[x] for x in x2]
    A_2 = vandermonde(x2); b = resolver(A_2, y2)
    print("b2,b1,b0 =", [round(c, 4) for c in b])
    t2 = -b[1] / (2*b[0])
    print(f"t* = {t2:.4f} dias -> {fecha(t2)} ; Qmax = {horner(b, t2):.4f} m3/s")
    print(f"Diferencia de t*: {t2-tp:.4f} dias = {(t2-tp)*24:.2f} h ; diferencia de Qmax: {horner(b,t2)-horner(a,tp):.4f}")
