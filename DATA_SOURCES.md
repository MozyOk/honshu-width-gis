# Data sources and attribution

**地球地図日本 © 国土地理院 / Global Map Japan © Geospatial Information Authority of Japan**

The geographic layers and derived maps are based on Global Map Japan, edited and processed for this independent study. They are not official GSI products or survey results.

| Layer / file | Provenance |
|---|---|
| data/prefectures.geojson.gz | [amay077/JapanPrefGeoJson](https://github.com/amay077/JapanPrefGeoJson), master, prefs/02.geojson–35.geojson; accessed 2026-12-24 JST. Largest polygon selected per prefecture and bundled. Exact source data vintage unconfirmed. |
| Upstream | [Data of Japan / land](https://github.com/dataofjapan/land) converts [Global Map Japan](https://www.gsi.go.jp/kankyochiri/gm_jpn.html) Shapefiles to GeoJSON / TopoJSON. |
| honshu_coast.geojson | Derived by repair, union, largest-polygon extraction and exterior-ring selection. |
| honshu_transects.geojson, honshu_width.csv, figures/ | Independently computed from the preceding boundary data. |

GSI states that Global Map Japan is governed by its content terms; [Global Map FAQ](https://www.gsi.go.jp/kankyochiri/gm_faq.html) requests attribution for commercial and noncommercial use. [Attribution guidance](https://www.gsi.go.jp/LAW/2930-meizi.html) also requires identifying modifications. The JapanPrefGeoJson README describes its distribution as Public Domain subject to the upstream terms; the upstream Data of Japan README additionally mentions rights-holder notification for commercial use. Check current [GSI content terms](https://www.gsi.go.jp/kikakuchousei/kikakuchousei40182.html) and applicable upstream conditions before downstream reuse. This repository does not relicense any third-party source data.

The MIT license covers original analysis code only. No blanket license or public-domain dedication of the geographic data, derived figures, or third-party materials is asserted.
