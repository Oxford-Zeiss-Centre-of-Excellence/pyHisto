# 資料來源

本指南的圖片使用公開資料集。感謝所有讓
我們展示其影像的人。下面列出每個資料集的染色，以及適用的
[染色方法](staining-protocols.md)。

## OpenSlide 測試資料：Zeiss-5（Masson 三色染色）

<figure markdown="span">
  ![Zeiss-5：小鼠腎臟，Masson 三色染色（場景 0）](../assets/img/figures/ds_zeiss5_trichrome.jpg){ width="420" }
  <figcaption markdown>Zeiss-5：小鼠腎臟，Masson 三色染色（場景 0）</figcaption>
</figure>

| | |
|---|---|
| 染色 | Masson 三色染色（苯胺藍、Biebrich 猩紅、蘇木素）：染色方法 `masson-trichrome` |
| 物種、組織 | 小鼠，腎臟 |
| 檔案 | `Zeiss-5-Flat.czi`，場景 0，以 tanoa 轉換成 OME-Zarr |
| 出現位置 | [首頁](../index.md)（染色分離圖與流程圖）、[染色方法](staining-protocols.md)（`masson-trichrome` 範例） |
| 來源 | Image: OpenSlide test data, Zeiss-5, Venklab, Pathology, UTHSCSA（[來源](https://openslide.cs.cmu.edu/download/openslide-testdata/Zeiss/)）。 |
| 授權 | [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/)（沒有條件，但請保留出處）。 |

## OpenSlide 測試資料：CMU-1-Small-Region（H&E）

<figure markdown="span">
  ![CMU-1-Small-Region：H&E](../assets/img/figures/ds_cmu1_he.jpg){ width="420" }
  <figcaption markdown>CMU-1-Small-Region：H&E</figcaption>
</figure>

| | |
|---|---|
| 染色 | 蘇木素與伊紅（依外觀判斷；來源只列出「brightfield」）：染色方法 `he` |
| 物種、組織 | 來源未註明 |
| 檔案 | `CMU-1-Small-Region.svs`（Aperio，從 `CMU-1.svs` 匯出的區域），以 tifffile 讀取 |
| 出現位置 | [染色方法](staining-protocols.md)（`he` 範例） |
| 來源 | Image: OpenSlide test data, Aperio `CMU-1-Small-Region.svs`（[來源](https://openslide.cs.cmu.edu/download/openslide-testdata/Aperio/)）；索引頁未列出其他出處。 |
| 授權 | [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/)（沒有條件，但請保留出處）。 |

## Decoding Fibrosis：CoCoMASLD 膠原蛋白影像塊

<figure markdown="span">
  ![六個 CoCoMASLD 影像塊：人類肝臟（MASLD），僅 PSR](../assets/img/figures/ds_cocomasld_tiles.jpg){ width="420" }
  <figcaption markdown>六個 CoCoMASLD 影像塊：人類肝臟（MASLD），僅 PSR</figcaption>
</figure>

| | |
|---|---|
| 染色 | 天狼星紅：染色方法 `psr` |
| 物種、組織 | 人類，肝臟（MASLD）；512 × 512 px 的 RGB 影像塊，附二值專家膠原蛋白遮罩（未註明像素尺寸） |
| 封存檔 | `collagen_segmentation_tiles_cocomasld_v1.zip` |
| 出現位置 | [染色向量與校準](../concepts/calibration.md)（專家遮罩圖；白平衡圖：同一影像塊在模擬白平衡下的樣子、12 個影像塊上對膠原蛋白百分比的影響、玻片顏色）、[染色方法](staining-protocols.md)（`psr` 範例），以及測試 |
| 來源 | Image: Decoding Fibrosis / CoCoMASLD tiles, Wojciechowska M., Zenodo, [doi:10.5281/zenodo.20929332](https://doi.org/10.5281/zenodo.20929332), CC BY 4.0 (tiles unmodified; panels derived). |
| 授權 | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)：附上上述出處即可再利用。 |

> Wojciechowska M. *Decoding Fibrosis: Histology Test Data, Collagen
> Segmentation Annotations, and CDP Clustering Tile Pool.* Zenodo.
> [doi:10.5281/zenodo.20929332](https://doi.org/10.5281/zenodo.20929332)

真實組織的測試資料（`tests/fixtures/stain/open_cocomasld_*`）是這個資料集中
三個**未經修改**的影像塊及其專家遮罩；檔案清單見
`tests/fixtures/stain/CREDITS.md`。其餘測試資料皆為合成資料。

## 插圖：Wavu

| | |
|---|---|
| 檔案 | `assets/img/wavu/zarr-chunking.svg`、`assets/img/wavu/axes.svg`（未經修改） |
| 出現位置 | [切片與 OME-Zarr](../concepts/slides.md)（圖塊切分圖、影像軸圖） |
| 來源 | 插圖：[Wavu](https://github.com/Oxford-Zeiss-Centre-of-Excellence/Wavu)，Oxford-Zeiss Centre of Excellence（GPL-3.0）（Illustration: Wavu, Oxford-Zeiss Centre of Excellence (GPL-3.0)） |
| 授權 | [GPL-3.0](https://www.gnu.org/licenses/gpl-3.0.html)，與 Wavu 儲存庫相同。 |

同一頁上的「pyHisto 切片」圖（`assets/img/ome_zarr_slide.svg`）是為 pyHisto
以相同風格繪製的。

## 再利用

公開資料集的影像塊可依 CC BY 4.0 並
附上上述出處再利用；OpenSlide 的三色染色與 H&E 影像採 CC0 1.0（沒有條件，但請保留
出處）。
