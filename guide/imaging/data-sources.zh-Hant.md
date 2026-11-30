# 資料來源

本指南的圖片使用了同事提供的真實掃描影像，以及公開資料集。感謝所有讓
我們展示其影像的人。下面列出每個資料集的染色，以及適用的
[染色方法](staining-protocols.md)。

## 小鼠性腺白色脂肪組織（gWAT）

| | |
|---|---|
| 染色 | **僅**天狼星紅（未使用 Fast Green 對比染色）：染色方法 `psr` |
| 物種、組織 | 小鼠，性腺白色脂肪組織 |
| 掃描器 | Zeiss Axioscan |
| 出現位置 | [染色向量與校準](../concepts/calibration.md)（色彩去卷積面板） |
| 來源 | 影像：Klara Piletic，Simon 研究組，牛津大學 Kennedy 風濕病研究所；Zeiss Axioscan。（Images: Klara Piletic, Simon Group, Kennedy Institute of Rheumatology, University of Oxford; Zeiss Axioscan.） |
| 授權 | 經許可展示；不屬於 pyHisto 程式碼授權的範圍。 |

## 小鼠肺臟，第 16 週

| | |
|---|---|
| 染色 | 天狼星紅 + 固綠：染色方法 `psr-fg` |
| 物種、組織 | 小鼠，肺臟 |
| 出現位置 | [第一次校準](../start/first-calibration.md)、[解讀 QC 表](../howto/read-qc-sheet.md)（QC 表、區域疊圖、染色變異圖）、[染色方法](staining-protocols.md)（`psr-fg` 範例）、[染色向量與校準](../concepts/calibration.md#the-background-i0)（「不同的白色」圖中的玻片顏色） |
| 來源 | 影像：Dafni Gyftaki-Venieri 與 Nan Yang，Nanchahal 研究組，牛津大學 Kennedy 風濕病研究所。（Images: Dafni Gyftaki-Venieri and Nan Yang, Nanchahal Group, Kennedy Institute of Rheumatology, University of Oxford.） |
| 授權 | 經許可展示；不屬於 pyHisto 程式碼授權的範圍。 |

## OpenSlide 測試資料：Zeiss-5（Masson 三色染色）

| | |
|---|---|
| 染色 | Masson 三色染色（苯胺藍、Biebrich 猩紅、蘇木素）：染色方法 `masson-trichrome` |
| 物種、組織 | 小鼠，腎臟 |
| 檔案 | `Zeiss-5-Flat.czi`，場景 0，以 tanoa 轉換成 OME-Zarr |
| 出現位置 | [首頁](../index.md)（染色分離圖與流程圖）、[染色方法](staining-protocols.md)（`masson-trichrome` 範例）、[染色向量與校準](../concepts/calibration.md#the-background-i0)（「不同的白色」圖中的玻片顏色） |
| 來源 | Image: OpenSlide test data, Zeiss-5, Venklab, Pathology, UTHSCSA（[來源](https://openslide.cs.cmu.edu/download/openslide-testdata/Zeiss/)）。 |
| 授權 | [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/)（沒有條件，但請保留出處）。 |

## OpenSlide 測試資料：CMU-1-Small-Region（H&E）

| | |
|---|---|
| 染色 | 蘇木素與伊紅（依外觀判斷；來源只列出「brightfield」）：染色方法 `he` |
| 物種、組織 | 來源未註明 |
| 檔案 | `CMU-1-Small-Region.svs`（Aperio，從 `CMU-1.svs` 匯出的區域），以 tifffile 讀取 |
| 出現位置 | [染色方法](staining-protocols.md)（`he` 範例）、[染色向量與校準](../concepts/calibration.md#the-background-i0)（「不同的白色」圖中的玻片顏色） |
| 來源 | Image: OpenSlide test data, Aperio `CMU-1-Small-Region.svs`（[來源](https://openslide.cs.cmu.edu/download/openslide-testdata/Aperio/)）；索引頁未列出其他出處。 |
| 授權 | [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/)（沒有條件，但請保留出處）。 |

## Decoding Fibrosis：CoCoMASLD 膠原蛋白影像塊

| | |
|---|---|
| 染色 | 天狼星紅：染色方法 `psr` |
| 物種、組織 | 人類，肝臟（MASLD）；512 × 512 px 的 RGB 影像塊，附二值專家膠原蛋白遮罩（未註明像素尺寸） |
| 封存檔 | `collagen_segmentation_tiles_cocomasld_v1.zip` |
| 出現位置 | [染色向量與校準](../concepts/calibration.md)（專家遮罩圖；白平衡圖：同一影像塊在模擬白平衡下的樣子、12 個影像塊上對膠原蛋白百分比的影響、玻片顏色）、[染色方法](staining-protocols.md)（`psr` 範例與 PSR 纖維化範例），以及測試 |
| 來源 | Image: Decoding Fibrosis / CoCoMASLD tiles — Wojciechowska M., Zenodo, [doi:10.5281/zenodo.20929332](https://doi.org/10.5281/zenodo.20929332), CC BY 4.0 (tiles unmodified; panels derived). |
| 授權 | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)：附上上述出處即可再利用。 |

> Wojciechowska M. *Decoding Fibrosis: Histology Test Data, Collagen
> Segmentation Annotations, and CDP Clustering Tile Pool.* Zenodo.
> [doi:10.5281/zenodo.20929332](https://doi.org/10.5281/zenodo.20929332)

真實組織的測試資料（`tests/fixtures/stain/open_cocomasld_*`）是這個資料集中
三個**未經修改**的影像塊及其專家遮罩；檔案清單見
`tests/fixtures/stain/CREDITS.md`。其餘測試資料皆為合成資料。

## 再利用

同事的影像（gWAT、小鼠肺臟）經許可在此展示，**不**屬於 pyHisto 程式碼授權
的範圍；再利用前請先徵詢標示的研究組。公開資料集的影像塊可依 CC BY 4.0 並
附上上述出處再利用；OpenSlide 的三色染色與 H&E 影像採 CC0 1.0（沒有條件，但請保留
出處）。
