# mesh-propagation-planner

Planificador de nodos troncales -- Mesh de emergencia Tarragonès (868MHz)
===

## Qué hace

1. Carga un DEM (modelo de elevaciones) del territorio.
2. Detecta candidatos a nodo troncal = máximos locales del terreno (crestas/picos),
que es donde tiene sentido poner un repetidor de largo alcance.
3. Calcula line-of-sight real entre cada candidato y una rejilla de puntos que
cubre todo el territorio, aplicando:

   * curvatura terrestre (k=4/3, refracción atmosférica estándar)
   * despeje de la 1a zona de Fresnel al 60% (regla estándar de enlaces radio,
no basta con "verse", el haz necesita espacio alrededor de la línea recta)
4. Selecciona con un algoritmo greedy el número mínimo de nodos que:

   * cubre el 95% del territorio objetivo
   * da a cada nodo seleccionado ≥3 vecinos visibles entre sí (redundancia real,
no solo cobertura -- para que la caída de 1-2 nodos no fragmente la red)
5. Exporta CSV + JSON con coordenadas lat/lon y un mapa PNG.

## Importante: esto usa terreno SINTÉTICO por defecto

No tengo acceso de red desde este entorno a los servidores de ICGC ni
OpenTopography (el sandbox solo tiene salida hacia GitHub/PyPI/npm). El
`--synthetic` que trae por defecto es una aproximación muy burda del relieve
del Tarragonès (gradiente + picos de juguete) SOLO para validar que el
pipeline corre de punta a punta sin errores. **No la uses para decidir
ubicaciones reales.**

## Cómo obtener el DEM real (hazlo tú, desde tu máquina)

**Opción recomendada -- ICGC (Institut Cartogràfic i Geològic de Catalunya):**

* https://www.icgc.cat/Administracio-i-empresa/Descarregues/Elevacions
* Busca "Model d'elevacions del terreny" (MET), resolución 2m o 5m --
muchísimo mejor que SRTM (30m) para modelar barrancos y obstrucciones reales
del Tarragonès.
* Formato GeoTIFF, gratuito, licencia CC-BY 4.0.
* Recorta al bounding box de la comarca antes de usarlo aquí:

```bash
  gdalwarp -te <xmin> <ymin> <xmax> <ymax> -t\\\_srs EPSG:25831 met\\\_catalunya.tif tarragones.tif
  ```

**Alternativa global si el ICGC falla:** Copernicus GLO-30 vía OpenTopography
(https://opentopography.org), 30m de resolución.

## Uso

```bash
pip install -r requirements.txt

# validación del pipeline (terreno de juguete):
python3 plan\\\_mesh\\\_tarragones.py --synthetic

# uso real, una vez tengas el GeoTIFF del ICGC:
python3 plan\\\_mesh\\\_tarragones.py --dem /ruta/a/tarragones\\\_met2m.tif
```

## Parámetros que probablemente quieras tocar (arriba del todo de `plan\\\_mesh\\\_tarragones.py`)

|Parámetro|Qué es|Valor por defecto|
|-|-|-|
|`MAST\\\_HEIGHT\\\_TRUNK`|Altura de antena en nodo troncal (mástil)|15 m|
|`RX\\\_HEIGHT\\\_TEST`|Altura de referencia del receptor edge|3 m|
|`FRESNEL\\\_CLEARANCE`|Fracción de Fresnel que debe quedar despejada|0.6|
|`MAX\\\_RANGE\\\_M`|Alcance máximo de enlace a comprobar|15000 m|
|`MIN\\\_NEIGHBORS`|Redundancia objetivo (vecinos visibles por nodo)|3|
|`TARGET\\\_COVERAGE`|% de territorio a cubrir|0.95|

Si tus mástiles reales son de otra altura, o quieres ser más conservador con
el despeje de Fresnel (0.6 es el mínimo aceptado, 1.0 es "despeje total"),
cambia estos valores antes de correr con el DEM real.

## Limitaciones que debes conocer

* El modelo NO incluye vegetación (el DEM es terreno desnudo). Un bosque de
pinos de 15m en medio del enlace puede tumbar un enlace que el script marca
como "claro". Para eso necesitarías un DSM (Digital Surface Model, incluye
vegetación/edificios) en vez de un DEM puro -- el ICGC también lo ofrece.
* Los candidatos se generan solo por máximos locales de elevación. Si tienes
ya localizaciones fijas obligadas (una azotea municipal concreta, un
repetidor de Protecció Civil existente), añádelas a mano a la lista de
`candidates` en vez de depender solo de la detección automática.
* El coste computacional escala con (nº candidatos) × (nº puntos de rejilla).
Con un DEM de 2m de resolución sobre 320 km² tendrás que subsamplear
(`spacing\\\_px` en `build\\\_coverage\\\_grid`) o recortar a sub-zonas, si no el
cálculo de line-of-sight punto a punto se vuelve lento.



