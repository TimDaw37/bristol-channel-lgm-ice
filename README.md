# Bristol Channel LGM ice limits

Interactive map of published reconstructions of the last British–Irish Ice Sheet in the Celtic Sea and Bristol Channel, 31–15 ka, measured against the modern north coast of Cornwall, Devon and Somerset.

Live page: https://timdaw37.github.io/bristol-channel-lgm-ice/

## Contents

- `index.html` – the map, chart, tables, method and sources in one self-contained page
- `intro.mp4`, `poster.jpg` – animation of the BRITICE-CHRONO model reconstruction on its palaeotopography
- `blog/` – Blogger-ready HTML for the accompanying sarsen.org post
- `maps/` – detailed maps of the Bristol Channel and Celtic Sea at 26 ka, flat and red–cyan 3D (1650 and 3300 px)
- `scripts/` – scripts for the maps

## Maps: ice in the Bristol Channel and Celtic Sea

| Version | 1650 px | 3300 px (100 m) |
|---|---|---|
| Red–cyan 3D | [JPG](maps/bristol-channel-ice-26ka-red-cyan-1650px.jpg) · [PNG](maps/bristol-channel-ice-26ka-red-cyan-1650px.png) | [JPG](maps/bristol-channel-ice-26ka-red-cyan-3300px.jpg) · [PNG](maps/bristol-channel-ice-26ka-red-cyan-3300px.png) |
| Flat | [JPG](maps/bristol-channel-ice-26ka-1650px.jpg) · [PNG](maps/bristol-channel-ice-26ka-1650px.png) | [JPG](maps/bristol-channel-ice-26ka-3300px.jpg) · [PNG](maps/bristol-channel-ice-26ka-3300px.png) |

**Last glaciation.** The BRITICE-CHRONO reconstruction at 26 ka, when its optimum limit in this sector is furthest south: the modelled ice (2.5 km grid) with its surface contoured every 200 m, the empirical optimum limit at 26 ka (solid) and maximum (dashed), and the optimum limits at 27, 25 and 24 ka. The ground is the GB Relief 100 m grid (LiDAR and GEM-15 land, EMODnet sea floor), shifted to the sea level and isostasy of 26 ka by the difference between the BRITICE-CHRONO 26 ka and 1 ka palaeotopographies, smoothed over about 3 km. Land exposed at 26 ka, including the floor of the Bristol Channel, is tinted sand.

**Older glaciations.** No limit is drawn, because no older limit in this area rests on open, mapped linework, and the evidence is contested. Published views range from ice reaching the north Devon and Cornish coasts, traditionally assigned to the Wolstonian (Mitchell 1960; Stephens 1966; summarised in Campbell et al. 1998, Geological Conservation Review 14), to no widespread evidence for it (Lee & Roberson 2025, *Proc. Geol. Assoc.* 136, 101087, who reconstruct a tentative limit of preserved evidence only around the mapped till at Fremington, of Anglian or younger age). The maps show instead the till and glacial sand and gravel of the BGS 1:625 000 superficial map (all ages), and six sites where the glacial reading is disputed: the Isles of Scilly, Lundy, Fremington, Croyde–Saunton, Paviland and Kenn–Clevedon, each with a one-line note in the caption.

**Red–cyan 3D.** Red lens over the left eye. The height of the surface seen (the modelled ice surface where there is ice, otherwise the ground) sets the depth, with the sea level of 26 ka at the screen; heights are compressed with tanh. Method as in LiDAR Lens, colour matrices of Dubois (2001).

Glacial deposits: BGS Geology 625k (superficial), contains British Geological Survey materials © UKRI 2026. Ground: see [GB Relief](https://github.com/TimDaw37/gb-relief). `scripts/render_region.py WIDTH` reads the PANGAEA Data S3, S4 and S5 files, the GB Relief grids (rebuilt by `from_sheets.py`) and the BGS 625k superficial layer from the BGS OGC API.

## Data sources

| Layer | Source | Data |
|---|---|---|
| BRITICE-CHRONO empirical and model reconstructions, palaeotopography | Clark et al. 2022, *Boreas* 51(4), 699–758, doi:10.1111/bor.12594 | doi:10.1594/PANGAEA.945729 (CC BY 4.0) |
| DATED-1 | Hughes et al. 2016, *Boreas* 45(1), 1–45, doi:10.1111/bor.12142 | doi:10.1594/PANGAEA.848117 (CC BY 3.0) |
| LGM best estimate | Batchelor et al. 2019, *Nature Communications* 10, 3713, doi:10.1038/s41467-019-11601-2 | https://osf.io/7jen3/ |
| PaleoMIST 1.0 | Gowan et al. 2021, *Nature Communications* 12, 1199, doi:10.1038/s41467-021-21469-w | doi:10.1594/PANGAEA.905800 (CC BY 4.0) |
| Relief (map) | EMODnet Digital Bathymetry DTM 2024, doi:10.12770/cf51df64-56f9-4a99-b1aa-36b8d7b743a1 | CC BY 4.0, not for navigation |
| Relief (intro animation) | NOAA NCEI ETOPO 2022 | |
| Coast | GSHHG 2.3.7 (Wessel & Smith 1996) | |

Margins are reproduced from the cited datasets and remain the work of their authors.

## Method in brief

Polygons were reprojected to a transverse Mercator projection on WGS84 (origin 51°N 5°W) and clipped to the map area. The coast was followed for 316 km from Land's End to Brean Down and sampled every 2 km; distances are planar, to the nearest ice. The shoreline of each date is the zero contour of the BRITICE-CHRONO palaeotopography. In the animation, thousand-year model slices are interpolated and flow direction is inferred from the modelled ice-surface slope; the deposited data give flow speed only. Full method on the page.

Measurements made on 15 November 2026 from the data as deposited.
