# Honshu Width GIS — 本州の太さを測る

Research Garden / Computational Geography

本州を下関から青森まで縦断する中心線をGISで算出し、約1 km間隔で海岸間の幅を測定した独立研究。地図、幅のプロファイル、左右の幅の展開図、累積積分を公開する。

## Results

| 指標 | 結果 |
|---|---:|
| 中心線長 | 1,330.8 km |
| 測定断面 | 1,332 |
| 最大断面幅（能登半島–遠州灘） | **303.5 km** |
| 最小断面幅（下関側の端部） | **15.9 km** |
| 両端20 kmを除く最小断面幅（山口） | **37.8 km** |
| 舞鶴湾–大阪湾付近の断面 | 83.3 km |
| 敦賀湾–伊勢湾付近の断面 | 92.5 km |
| 距離加重平均幅 | 157.4 km |
| 最大内接円の推定直径（佐久市付近） | 229.8 km |

結果は、指定した中心線・法線・海岸データ・サンプリング条件の下での測定値。全方向の厳密な極値ではない。瀬戸内海を含む。

![Honshu cross-section map](figures/honshu_width_map.png)

![Width profile, unfolded ribbon and cumulative integral](figures/honshu_width_profile.png)

## Five-island comparison / 5島の比較

本州・北海道・九州・四国・台湾を統一データ（Natural Earth 1:10m）・同じ幅測定アルゴリズムで比較した追加研究。合計2,891断面を算出し、相対距離・平均幅・中心線長による正規化、GIS地図、左右幅展開図、累積積分を公開。元の本州の国土地理院データによる分析結果は変更していない。

- [比較研究・図・結果・再現手順](comparison/README.md)

## Related work and contribution

本州の最大幅約300 kmは既知であり、中心線・法線による幅測定にも河川・砂州島研究の先例がある。本研究の貢献は、本州の全縦断を一貫した定義で測定した座標付き1,332断面と、その再現手順の公開である。同等の公開データは探索範囲で未確認であり、世界初を主張するものではない。

- [先行研究との比較・独自性・文献（日本語 / English summary）](docs/RELATED_WORK.md)

## Explore and reproduce

- [詳細解説・アルゴリズム・検証・限界（日本語）](docs/ANALYSIS.md)
- [全1,332断面CSV](data/honshu_width.csv)
- [中心線と全断面GeoJSON](data/honshu_transects.geojson)
- [本州外周GeoJSON](data/honshu_coast.geojson)

Debian / Ubuntu:

```bash
sudo apt install python3-gdal python3-numpy python3-scipy python3-pyproj python3-matplotlib fonts-noto-cjk
/usr/bin/python3 src/analyze.py --sensitivity
/usr/bin/python3 src/render.py
```

Source: 国土地理院「[地球地図日本](https://www.gsi.go.jp/kankyochiri/gm_jpn.html)」© 国土地理院を加工（[JapanPrefGeoJson](https://github.com/amay077/JapanPrefGeoJson) 経由）。本研究は国土地理院による公式な解析ではない。[データ出典と利用条件](DATA_SOURCES.md)を参照。

Original analysis code: [MIT](LICENSE)。地理データおよびこれに由来する成果物には元データの利用条件が適用される。

Analysis date: 2026-12-24 (JST).

## 長浜の三つの世界線　1975–2026

敦賀湾と伊勢湾を船で結んだら、長浜で荷物は降りるか。[年次シミュレーションと史料](nagahama/README.md) · [紀行文「木曜の朝、長浜で三度道を聞く」](nagahama/walk.md)

## Global island morphology / 世界の島の形態比較

世界の Natural Earth 陸地データ（1:50m）から面積5,000 km²以上の113島を選び、44,295断面を測定。正規化した幅プロファイルと形態特徴量から3群の探索的分類を作成した。地図・形態図鑑・最近傍・感度分析を公開（分類の分離は弱く、確立された分類ではない）。

- [Global Island Morphology — 結果・図・再現手順](global/README.md)
