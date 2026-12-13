#Verificacion cruzada con NumPy (NO reemplaza los metodos propios).
import numpy as np
from datos import lluvia, caudal
from p1_newton import tabla_dd, newton_prog
from p2_vandermonde_lagrange import vandermonde, resolver
from p4_integracion import trapecio, simpson13, simpson38, boole

P = lluvia(); Q = caudal()
S = [39, 42, 45, 51, 54]
print("P1  propio:", round(newton_prog(S, tabla_dd(S, [P[s] for s in S]), 48), 4),
      " numpy polyfit:", round(float(np.polyval(np.polyfit(S, [P[s] for s in S], 4), 48)), 4))
x = [0, 1, 2, 3]; y = [Q[t] for t in x]
print("P2  propio:", [round(c, 4) for c in resolver(vandermonde(x), y)],
      " numpy:", [round(float(c), 4) for c in np.polyfit(x, y, 3)])
q = np.array([Q[t] for t in range(13)])
print("P3  np.gradient Q'(1..7):", np.round(np.gradient(q, 1.0)[1:8], 4))
f = [Q[t] for t in range(13)]
print("P4  trapecio propio/numpy (Mm3):", round(trapecio(f, 86400)/1e6, 4), round(float(np.sum((q[:-1]+q[1:])/2)*86400)/1e6, 4))
print("P4  Simpson propio (Mm3):", round(simpson13(f, 86400)/1e6, 4))
