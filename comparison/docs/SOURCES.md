# Data provenance and attribution — five-island comparison

取得日 2026-12-24 JST。計算入力として、各対象島の外周リングを圧縮GeoJSONで収録する。元の複数の島のデータは収録していない。

## Primary: Natural Earth 1:10m

- Natural Earth, [Admin 0 Countries](https://www.naturalearthdata.com/downloads/10m-cultural-vectors/10m-admin-0-countries/), [Terms of Use (public domain)](https://www.naturalearthdata.com/about/terms-of-use/).
- Per-country GeoJSON via [AshKyd/geojson-regions](https://github.com/AshKyd/geojson-regions), `main/static/countries/10m` (Brotli compressed). Exact blobs:
  - Japan: [JPN.geojson.br](https://github.com/AshKyd/geojson-regions/blob/main/static/countries/10m/JPN.geojson.br), SHA `55709cdc9489a2321d9148ca49067ccd1cc9a6cf`.
  - Taiwan: [TWN.geojson.br](https://github.com/AshKyd/geojson-regions/blob/main/static/countries/10m/TWN.geojson.br), SHA `ef49c98333d749192ebadcf36a3991e11b8986f5`.
- Extracted top four largest polygon components by geodesic area from JPN (Honshu, Hokkaido, Kyushu, Shikoku), and largest component from TWN (Taiwan main island). Retained outer ring only; political boundary interpretation is not a research objective. Exact upstream release version and survey dates behind these blobs are not verified.
- Natural Earth primary calculations for all five islands use a common cartographic scale. Source data are generalized and not high-resolution coastline measurements.

## Secondary: GSI Global Map Japan

**地球地図日本 © 国土地理院 / Global Map Japan © Geospatial Information Authority of Japan**（加工）。Source terms and attribution: [original repository DATA_SOURCES.md](../../DATA_SOURCES.md). This is independent analysis, not an official GSI survey.

- Honshu: exact exterior polygon already published in `data/honshu_coast.geojson` in the original study.
- Hokkaido: largest component of code 01; Shikoku: prefecture codes 36–39; Kyushu: codes 40–46. Retrieved from [amay077/JapanPrefGeoJson](https://github.com/amay077/JapanPrefGeoJson) `master/prefs/NN.geojson`. Selected largest polygon per prefecture, repaired then dissolved with GDAL/OGR and retained largest component and exterior ring. Input SHA:

- prefs/01.geojson: `0327ccd75c276e2dcc1f29b0866daa833d2916b7`
- prefs/36.geojson: `d61a33d42fd99b1d2ac651880141fcc827ae10cb`
- prefs/37.geojson: `3cb5e224cd77e6d72c638a2f8c7ff08ac95260b4`
- prefs/38.geojson: `a4d9f1dc20c000233c8acd4000e18dd10bbd2966`
- prefs/39.geojson: `c610778d8d1a6588b3c06308c2157e14426f94ad`
- prefs/40.geojson: `51dfc6fc99fc7dd68d3b7be3892714e620b09258`
- prefs/41.geojson: `bbbc5b3eb5cce7c56f23d5070c0c2455c45aec68`
- prefs/42.geojson: `a0c17a3e191fecffc09831a8eceb8019ca50c8ac`
- prefs/43.geojson: `6b119dd2e07b54efde050c8cfbfa38276b896fb4`
- prefs/44.geojson: `20bf5ab8db3df636c49331757cfd91f04ae7a163`
- prefs/45.geojson: `9a9cd2a217d0e61e68793b7e7cdee7069e417bce`
- prefs/46.geojson: `05c4d0619f19558fa1ab266f570833866623e7a8`

The MIT license applies to original calculation code only. Natural Earth data are public domain; any GSI-derived boundaries and outputs retain upstream use conditions (see above). All sources are provided for traceability, not a blanket relicensing of third-party material.

