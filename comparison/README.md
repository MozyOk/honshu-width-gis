# Five-Island Width Comparison — 5島の太さを比較する

Research Garden / Computational Geography  
解析日：2026-12-24 JST

本州・北海道・九州・四国・台湾を、同じGISアルゴリズム・同じ境界資料・約1 km間隔で測定した比較研究。従来の本州分析を置き換えず、比較用に追加する。

## 結果

| 島 | 中心線長 (km) | 断面数 | 最大幅 (km) | 平均幅 (km) | 内部最小幅 (km) | 平均幅/中心線長 | 変動係数 CV |
|---|---:|---:|---:|---:|---:|---:|---:|
| 本州 | 1,331.7 | 1,333 | 305.7 | 158.8 | 60.6 | 11.9% | 0.394 |
| 北海道 | 581.4 | 582 | **345.1** | 110.6 | 26.1 | 19.0% | **0.759** |
| 九州 | 337.9 | 338 | 201.9 | 97.1 | 19.1 | **28.7%** | 0.461 |
| 四国 | 257.1 | 258 | 118.8 | 68.1 | 28.4 | 26.5% | **0.364** |
| 台湾 | 379.9 | 380 | 138.5 | 94.4 | 19.3 | 24.8% | 0.395 |

内部最小幅は、各島の中心線の両端5%を除いた標本の最小値。平均幅は距離加重平均。CV は幅の距離加重標準偏差を距離加重平均で割った値。

- **実際の最大断面幅は北海道が最大**。南西から北への中心線の法線が北海道中部を斜めに横断するため。本州の地理的な全方向極値との比較ではない。
- **島の長さに対して平均的に太いのは九州**。本州は最も細長い。
- **北海道は幅の変動が最大**。四国はCVが最小。台湾は最大幅/平均幅が1.47倍（5島で最小）で、中央部に幅の長い plateau がある。
- 最大幅の位置は、本州46.7%、北海道62.7%、九州83.7%、四国70.4%、台湾45.4%。

## Visualizations

![5島の相対位置・実幅・平均幅正規化・長さ正規化](figures/island_width_comparison.png)

![展開帯図と累積積分](figures/island_width_ribbons.png)

![GIS断面地図](figures/island_transect_maps.png)

## 詳細・データ・再現手順

- [比較研究詳細](docs/COMPARISON.md)
- [101点正規化プロファイル（CSV）](data/island_normalized_101.csv)
- [元の全断面・GSI比較断面（圧縮CSV）](data/island_widths.csv.gz)
- [全主分析断面・中心線（圧縮GeoJSON）](data/island_transects.geojson.gz)
- [計算入力の島別外周（圧縮GeoJSON）](data/island_coasts.geojson.gz)
- [集計・感度分析・座標（JSON）](data/island_summary.json)
- [データ出典・利用条件](docs/SOURCES.md)

リポジトリルートから：

```bash
sudo apt install python3-gdal python3-numpy python3-scipy python3-pyproj python3-matplotlib fonts-noto-cjk
/usr/bin/python3 comparison/src/compare_islands.py --sensitivity
/usr/bin/python3 comparison/src/render_islands.py
```

一次分析は全島とも Natural Earth 1:10m（縮尺1:1,000万）、国土地理院「地球地図日本」由来の本州・北海道・九州・四国の境界との比較も実施。地図の縮尺・年代・中心経路の選択に依存する探索的研究であり、全方向の厳密な極値ではない。左右は進行方向に対する相対的な左右。累積幅積分は実面積ではない。

検証：GSI本州の全1,332断面で、初回公開CSVの10列（距離、中心座標、両海岸座標、左右幅、全幅）が小数点以下6桁の出力まで一致した。主解析・GSI比較データ、101点補間データおよび感度分析18ケースの件数・整合性を確認した。再計算によりCSVとGeoJSONの非圧縮版が出力される。圧縮版を更新するときは `gzip -n -kf comparison/data/island_widths.csv comparison/data/island_transects.geojson` を実行する。
