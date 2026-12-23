# Global Island Morphology — 世界の島の形態比較

Research Garden / Computational Geography · 2026-12-24 JST

本州の幅測定に始まった研究を世界の主要島へ拡張。位置・方向・絶対サイズに依存しない幅プロファイルと6特徴量を用いて、形態空間を探索した。**113島、44,295断面**（Natural Earth 1:50m 陸地ポリゴン、外周面積5,000 km²以上、指定の大陸を除外）。全世界の全島の悉皆調査ではない。

| クラスタ | 島数 | 平均幅 / 中心線長の中央値 | 幅CV中央値 | メドイド |
|---|---:|---:|---:|---|
| 細長い傾向 | 40 | 0.162 | 0.432 | Vanua Levu |
| 幅の変動・張り出しが大きい傾向 | 20 | 0.194 | 0.657 | Southampton Island |
| 比較的まとまった形状 | 53 | 0.304 | 0.402 | Mindoro |

**Silhouette = 0.129（分離は弱い）**。3群は便宜的な探索結果であり、地理学的分類・起源の証明ではない。

## 地図と図鑑

![世界地図](figures/world_island_clusters.png)
![形態空間と幅プロファイル](figures/island_morphology_space.png)
![日本・台湾の最近傍](figures/closest_island_pairs.png)

[全113島の形態図鑑](figures/global_island_shape_atlas.png)

| 島 | 混合形態距離の最近傍 | 距離 |
|---|---|---:|
| 本州 | Crete | 0.689 |
| 北海道 | Southampton Island | 0.664 |
| 九州 | Greenland | 0.584 |
| 四国 | Kyushu | 0.629 |
| 台湾 | Madagascar | 0.354 |

より詳細な1:10mの37島だけでも、台湾とマダガスカルは相互最近傍（0.358、主分析でのスケーリングを固定）。113島の主分析では逆方向の最近傍は Mindoro であり、同一形状・共通起源の主張ではない。

## データ・詳細

- [研究詳細、手法、感度分析、限界](docs/ANALYSIS.md)
- [出典・再現性・ライセンス](docs/DATA_SOURCES.md)
- [全島の指標・クラスタ](data/global_island_metrics.csv)
- [幅プロファイル（各島101点）](data/global_profiles.csv)
- [全断面座標（6分割gzip CSV）](data/transects/)
- [最近傍上位5島](data/nearest_islands.csv) / [1:10m 37島での最近傍](data/nearest_islands_10m.csv)
- [感度分析](data/validation.json) / [島別の感度](data/validation.csv)
- [距離行列・PCoA（NumPy）](data/global_distance.npz)

## 再現

Debian/Ubuntu（使用環境: Python 3、NumPy 2.2.4、SciPy 1.15.3、pyproj 3.7.1、GDAL 3.10.3、Matplotlib 3.10.1）:

```bash
sudo apt install python3-gdal python3-numpy python3-scipy python3-pyproj python3-matplotlib fonts-noto-cjk
cd global
/usr/bin/python3 src/prepare.py                       # bundled Natural Earth shapefile
/usr/bin/python3 src/analyze.py
/usr/bin/python3 src/analyze.py --axis pca --suffix _pca --k 3
/usr/bin/python3 src/analyze.py --resolution 250 --suffix _grid250 --k 3
/usr/bin/python3 src/analyze.py --input sensitivity_10m_coasts.geojson.gz --suffix _10m --k 3
/usr/bin/python3 src/validate.py
/usr/bin/python3 src/render.py
/usr/bin/python3 src/package.py
```

既存の本州・5島比較の数値は置換しない。世界比較向けに端点自動化・無次元化・分解能調整を施した派生アルゴリズムである。コードはルートのMITライセンス、Natural Earth由来の地理データはパブリックドメイン。

**English**: Exploratory GIS morphometry of 113 major island polygons, 44,295 transects, reversal-invariant width profiles and six dimensionless shape features. Three weakly separated groups; sensitivity analyses and full transect data are included.
