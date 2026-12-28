# Fase 1 real — Segmentación de agua con Sentinel-2

## Resultado principal

- **AOI:** Laguna de Tota, Boyacá, Colombia.
- **BBox WGS84:** `[-72.992, 5.485, -72.835, 5.595]`.
- **Escena:** `S2B_18NYM_20261225_1_L2A`, Sentinel-2B Level-2A.
- **Fecha/hora UTC:** 2026-12-25 15:21:30.814.
- **Tesela:** MGRS-18NYM; nubosidad de tesela 18,84 %.
- **Fuente gratuita sin cuenta:** Earth Search STAC; lectura por ventana de COG, sin descargar la escena completa.
- **Área de agua MNDWI > 0:** **53,71 km²**, contada solo sobre píxeles válidos.
- **Píxeles válidos:** 86,65 % del AOI; inválidos por nube/sombra/otros SCL: 13,35 %.
- **Control de cordura, no validación independiente:** SCL clase 6 (agua) suma 53,92 km². La diferencia frente a MNDWI es 0,21 km² (0,4 % aprox.).

![Mapa Laguna de Tota](laguna_de_tota_mndwi_phase1.png)

## Método

1. Recorte COG de B03 (verde, 10 m), B11 (SWIR, 20 m) y SCL (20 m).
2. B11 remuestreada a 10 m con interpolación bilineal; SCL con vecino más cercano.
3. Reflectancia: Earth Search indica `earthsearch:boa_offset_applied=true`; por tanto `reflectancia = DN × 0,0001`. No se restó otra vez el offset BOA.
4. Píxeles inválidos SCL: 0, 1, 3, 8, 9, 10 y 11.
5. `MNDWI = (B03 - B11) / (B03 + B11)`; agua si `MNDWI > 0` y el píxel es válido.
6. Área: píxeles de agua × 100 m², en EPSG:32618.

## Regla geoespacial de Paula

- **Dimensiones y dtype:** B03 entrada `(1224, 1746)` `uint16`; B11/SCL nativos `(612, 873)` `uint16`/`uint8`, remuestreados a `(1224, 1746)`. Reflectancias y MNDWI salida `(1224, 1746)` `float32`; máscaras `(1224, 1746)` `bool`.
- **Complejidad:** operaciones vectorizadas NumPy, sin bucles Python por píxel; tiempo y memoria `O(N)` con `N = 1224 × 1746 = 2.137.104` píxeles.
- **Prueba sintética 5×5:** matrices conocidas de verde/SWIR; MNDWI comparado contra fracciones exactas, error máximo 0,0 en float64; con umbral `> 0` hay exactamente **5** píxeles de agua.

## Limitaciones

- Remuestrear B11 de 20 m a 10 m no crea detalle real de 10 m.
- El 13,35 % inválido está principalmente sobre tierra al este/sureste en el mapa; esos píxeles son no observados, no “no agua”.
- Todavía no hay validación independiente con etiquetas manuales; SCL es solo control de cordura porque proviene del mismo producto Sentinel-2.
- El área es una estimación del método para esta fecha, no una medición oficial del lago.

## Archivos locales

- `../../scripts/run_phase1.py`: pipeline reproducible.
- `laguna_de_tota_mndwi_phase1.png`: mapa antes/índice/máscara.
- `metadata.json`: metadatos y métricas completas.
- Los GeoTIFF derivados se regeneran localmente con el script; no se suben escenas completas ni recortes ráster al repo.
