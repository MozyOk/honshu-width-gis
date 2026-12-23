# Source data and reproducibility

## Primary

Natural Earth, public-domain [1:50m land](https://www.naturalearthdata.com/downloads/50m-physical-vectors/50m-land/), [terms of use](https://www.naturalearthdata.com/about/terms-of-use/), exact upstream repository tag [v5.1.1](https://github.com/nvkelso/natural-earth-vector/tree/v5.1.1/50m_physical). Packed unchanged into data/ne_50m_land.zip. Git blob SHA-1 (includes Git object header):

| File | SHA |
|---|---|
| ne_50m_land.shp | 75ce6d9860ac1bc9b2288c662f4ec36f195d7bf1 |
| ne_50m_land.shx | 8a145a5d62d283a60bd6736ff91666d7dc46b454 |
| ne_50m_land.dbf | 2dc47324f979a38c216286fa22abe5ca35a40bb0 |
| ne_50m_land.prj | a30c00a55de19be195abf9e942f6cff93bf0a825 |

## Sensitivity

[GeoJSON Regions](https://github.com/AshKyd/geojson-regions) country-based Natural Earth 1:10m-derived geographic outlines. Complete island components were extracted by src/prepare_sensitivity.py; processed geometry snapshot is included at data/sensitivity_10m_coasts.geojson.gz. Exact retrieved Git blob IDs below (country file encoded with Brotli for entries marked br, otherwise GeoJSON). To reproduce extraction rather than start with matching snapshots, decode the corresponding country blobs to raw/ISO3.geojson, then run src/prepare_sensitivity.py. The subset is a convenience sample, not a census.

| ISO3 | Git blob SHA (encoding) |
|---|---|
| JPN | 55709cdc9489a2321d9148ca49067ccd1cc9a6cf (GeoJSON) |
| TWN | ef49c98333d749192ebadcf36a3991e11b8986f5 (GeoJSON) |
| GRL | 60406da2f9166457608ed33d5718755dd3350cde (br) |
| ISL | 7adae8f7f4b2fd8ad2dec12588459e57c58ef961 (br) |
| MDG | 0391a1a5b83e9b35f4e337b7cbd8e57c7abeec26 (br) |
| LKA | c7cb74c07b6d43163816b548ead9f2e022a9dda9 (br) |
| GBR | 781b0a81d2e3a1fbd4351b185686044bfbe9ad64 (br) |
| CUB | d992b4ce88f70219485cf24063503941bdda932c (br) |
| NZL | ebfdce159540cf10639d4b06ccb8af8d820c27de (br) |
| PHL | caad15d57b3d1a6c9d4363cb9a94bfb42d52c4d8 (br) |
| IDN | f523cf3414e8d429e9797fc34dee21556343879d (br) |
| AUS | e4ba6c007422dccf5c04f0a9b2f29c9e50276c9a (br) |
| ITA | 5171390a1a8f07ef6f0ca24ff38db0b913848106 (br) |

Source outline data is public domain; software is MIT. Neither Natural Earth nor GeoJSON Regions endorses this research. Manually assigned geographic labels are not authoritative; use IDs for reproduction. Date 2026-12-24 JST.

## Next dataset

[USGS Global Islands](https://www.usgs.gov/data/global-islands) — a prospective higher-resolution source, not used in the computations.
