# Laboratorio 4 

**Estudiante:** [Maximiliano Yañez] · **Sección:** [S2]

## 1. Descripción
Se aplican interpolación (Tema 4) y diferenciación/integración numérica (Tema 5) a dos registros del sistema frontal del 22 al 26 de junio de 2023:

- `data/lluvia_talca.csv`: lluvia acumulada P(t) [mm] en Talca cada 3 h (más dos lecturas horarias, t = 77 y 79). Falta P(48): falló el sensor.

- `data/caudal_maule.csv`: caudal medio diario Q(t) [m³/s] del río Maule cerca de Constitución (t = −7 … 23 días desde el 22 de junio).

Los métodos (diferencias divididas, Vandermonde, Lagrange, fórmulas de 3 puntos, Newton-Cotes) están implementados a mano.



## Fuentes de los datos

- **Lluvia (Tabla 1):** reanálisis ERA5 del punto más cercano a Talca (−35,40; −71,68), API histórica de Open-Meteo (`data/raw/open_meteo_historica_talca.json`, hora de Santiago, UTC−3). Es una estimación de modelo, no una estación DMC. P(t) se acumula desde el 22-jun 00:00 sumando los valores horarios desde las 01:00, porque Open-Meteo informa en cada hora la lluvia de la hora anterior.

- **Caudal (Tabla 2):** caudal medio diario modelado por GloFAS cerca de Constitución (−35,375; −72,325), API de crecidas de Open-Meteo (`data/raw/open_meteo_crecidas_maule.json`, GMT).

- Superficie de Talca (232 km²): Reporte Comunal BCN. Capacidad de Colbún (1.544 Mm³): Boletín hidrometeorológico DGA.

- Los CSV de `data/` se verificaron contra los JSON con `src/generar_csv_desde_api.py`: 0 diferencias. P(48) = 82,4 mm sale del mismo JSON y es el dato de respaldo de P1.4.

## 2. Estructura

computacionnumerica_lab4_NOMBRE/
├── README.md, informe.md, requirements.txt, .gitignore
|
├── data/      lluvia_talca.csv, caudal_maule.csv
|   |
│   └── raw/   JSON originales de Open-Meteo (historica_talca, crecidas_maule)
|
├── src/       datos.py (lector CSV), p1_newton.py, p2_vandermonde_lagrange.py,
│              p3_derivacion.py, p4_integracion.py, p5_volumenes.py,
│              verificacion_numpy.py (contraste con NumPy),
│              generar_csv_desde_api.py (regenera los CSV desde data/raw/)
|
└── results/   salida de cada script (*_salida.txt)


## 3. Cómo ejecutar
Python 3.10 o superior.
```bash
pip install -r requirements.txt     # solo necesario para verificacion_numpy.py
cd src
python p1_newton.py
python p2_vandermonde_lagrange.py
python p3_derivacion.py
python p4_integracion.py
python p5_volumenes.py
python verificacion_numpy.py
python generar_csv_desde_api.py   # comprueba que los CSV coinciden con los JSON originales
# para regenerar results/:  python p1_newton.py > ../results/p1_newton_salida.txt
``` 