# 影像來源

本指南的圖片使用了同事提供的真實掃描影像，以及兩個公開資料集。感謝所有讓
我們展示其影像的人。

| 圖片 | 出現位置 | 來源 |
|---|---|---|
| 小鼠性腺白色脂肪組織（gWAT），PSR（未使用 Fast Green）：色彩去卷積面板 | [染色向量與校準](concepts/calibration.md) | 影像：Klara Piletic，Simon 研究組，牛津大學 Kennedy 風濕病研究所；Zeiss Axioscan。（Images: Klara Piletic, Simon Group, Kennedy Institute of Rheumatology, University of Oxford; Zeiss Axioscan.） |
| 小鼠肺臟，第 16 週，PSR/FG：QC 表 | [第一次校準](start/first-calibration.md)、[解讀 QC 表](howto/read-qc-sheet.md) | 影像：Dafni Gyftaki-Venieri（轉譯研究員）與 Nan Yang，Nanchahal 研究組，牛津大學 Kennedy 風濕病研究所。（Images: Dafni Gyftaki-Venieri (Translational Research Fellow) and Nan Yang, Nanchahal Group, Kennedy Institute of Rheumatology, University of Oxford.） |
| 附專家膠原蛋白遮罩的 PSR 染色肝臟影像塊 | [染色向量與校準](concepts/calibration.md) | Decoding Fibrosis / CoCoMASLD tiles — Wojciechowska M., Zenodo, doi:10.5281/zenodo.20929332, CC BY 4.0. |
| 小鼠腎臟，Masson 三色染色：染色分離概念圖與流程圖 | [首頁](index.md) | Image: OpenSlide test data, Zeiss-5 (`Zeiss-5-Flat.czi`, scene 0), Venklab, Pathology, UTHSCSA — [CC0 1.0](https://creativecommons.org/publicdomain/zero/1.0/)（[來源](https://openslide.cs.cmu.edu/download/openslide-testdata/Zeiss/)）。 |

## 測試中的公開資料

真實組織的測試資料（`tests/fixtures/stain/open_cocomasld_*`）是以下資料集中
三個**未經修改**的影像塊及其專家膠原蛋白遮罩：

> Wojciechowska M. *Decoding Fibrosis: Histology Test Data, Collagen
> Segmentation Annotations, and CDP Clustering Tile Pool.* Zenodo.
> [doi:10.5281/zenodo.20929332](https://doi.org/10.5281/zenodo.20929332) —
> [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。

檔案清單見 `tests/fixtures/stain/CREDITS.md`。其餘測試資料皆為合成資料。

## 再利用

同事的影像（gWAT、小鼠肺臟）經許可在此展示，**不**屬於 pyHisto 程式碼授權
的範圍；再利用前請先徵詢標示的研究組。公開資料集的影像塊可依 CC BY 4.0 並
附上上述出處再利用；OpenSlide 的三色染色影像採 CC0 1.0（沒有條件，但請保留
出處）。
