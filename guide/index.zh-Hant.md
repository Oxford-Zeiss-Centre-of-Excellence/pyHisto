---
title: 首頁
hide:
  - navigation
---

# pyHisto：全切片組織影像的校準染色向量

**pyHisto** 直接從你自己的切片量測各種染劑的顏色，讓色彩去卷積，以及由它
算出的每一個數字（例如天狼星紅染色切片的膠原蛋白百分比），都建立在你可以
檢查的向量上。它不限於單一種染色：PSR（有或沒有固綠）、Masson 三色染色、H&E、
H-DAB 等都是內建的[染色方法](imaging/staining-protocols.md)。

<figure markdown="span">
  ![Masson 三色染色的小鼠腎臟裁切影像，以及同一塊影像分離出的苯胺藍通道（膠原蛋白和細胞核）、Biebrich 猩紅（細胞質）通道和幾乎空白的 Residual，最後是由苯胺藍通道排除細胞核後得到的膠原蛋白遮罩](assets/img/figures/home_trichrome_concept.jpg)
  <figcaption markdown>pyHisto 直接從切片本身量出每種染劑的顏色，再把它們分離：
  這裡是一張公開的 Masson 三色染色切片上的苯胺藍（膠原蛋白）和 Biebrich 猩紅
  （細胞質）。三色染色還有第三種染劑，即細胞核的蘇木素；它呈藍黑色，所以落在
  苯胺藍通道，而不是 Residual。因此最後一個面板在計算膠原蛋白之前先排除細胞核：
  細胞核 = 苯胺藍含量做 4 類多層 Otsu 後最深的一類，再膨脹 2 px；膠原蛋白 = 苯胺藍
  含量高於第一個多層 Otsu 閾值、大於猩紅含量，且不是細胞核的像素（這塊裁切影像中
  佔組織的 20.0%；僅為示意，不是經過驗證的膠原蛋白量測）。
  Image: OpenSlide test data, Zeiss-5 (Masson's trichrome, mouse kidney), Venklab, Pathology, UTHSCSA — CC0 1.0.</figcaption>
</figure>

```python
import pyHisto as histo

slide = histo.open_slide("slide.ome.zarr")
regions = histo.stain.propose_regions([slide], n_per_slide=12, size_px=512)
cal = histo.stain.calibrate([slide], regions)
```

現在 `cal.stains` 存放這張切片的兩個染色向量和 Residual（若傳入多張切片，則是
整個資料集的結果），`cal.variance` 則告訴你這些向量在各個取樣區域之間差異有
多大。傳入 `reference=histo.stain.reference("<染色方法>")`，就能依你的染劑替它們
命名，例如 `"psr-fg"`（PSR 和 FG，也就是 `histo calibrate` 的預設）、`"psr"`、
`"masson-trichrome"`、`"he"` 或 `"h-dab"`；`histo.stain.protocols()` 會列出全部
（見[染色方法](imaging/staining-protocols.md)）。參考只負責替兩個向量命名和排序：
向量的數值永遠來自你的切片。

## 為什麼要校準？

色彩去卷積會把每個 RGB 像素拆成各染劑的含量。為此它需要**染色向量**：
每種「純」染劑（例如 PSR 和固綠，或蘇木素和伊紅）在光密度空間中的顏色。過去這些向量都是在 QuPath 裡
手動量測：每個資料集只從**一個**裁切區域量一次，再抄進 JSON 檔。這種做法

- **脆弱**：一個區域可能只含一種染劑，這時第二個向量就毫無意義（在一次合成
  測試中，QuPath 從只有 PSR 的區域估出的向量，與真正的固綠向量相差 49°）；
- **無法重現**：沒有人能再裁出一模一樣的區域；
- **不會報錯**：向量錯了照樣能算出膠原蛋白百分比，只是數字是錯的。

pyHisto 則在**許多切片的組織內取樣許多區域**，對每個區域執行 QuPath 本身的
估計演算法，以穩健的方式合併結果，並產生一份視覺化的品質控制（QC）報告，
讓人在使用結果之前先看過一遍。CZI 檔會先由
[tanoa](https://github.com/Oxford-Zeiss-Centre-of-Excellence/Tanoa)（Oxford-Zeiss
Centre of Excellence 的另一個工具）轉換成 OME-Zarr：

<figure markdown="span">
  ![同一張真實切片的處理流程，分成兩列。上列：CZI 切片總覽；tanoa 轉換後 OME-Zarr 金字塔的立體圖，共四層，以黃色畫出每層 1024 像素的分塊網格，相鄰兩層的對應角以直線相連；標出 histo calibrate 取樣的 12 個區域的總覽。下列：QC 表的局部（總覽和一個區域）；一塊裁切影像及其苯胺藍與猩紅通道；以及以黃色標出膠原蛋白遮罩的裁切影像](assets/img/figures/home_pipeline.jpg)
  <figcaption markdown>同一套步驟用在一張真實切片上：CZI 場景、tanoa 寫出的
  OME-Zarr 金字塔（四層；黃色為每層 1024 px 的分塊網格）、12 個校準區域（各區域間
  向量的離散程度：苯胺藍中位數 2.7°、Biebrich 猩紅 3.1°）、QC 表的局部、一塊裁切
  影像的染色分離，以及它的膠原蛋白遮罩（苯胺藍，排除細胞核，同上）。
  Image: OpenSlide test data, Zeiss-5 (Masson's trichrome, mouse kidney), Venklab, Pathology, UTHSCSA — CC0 1.0.</figcaption>
</figure>

每個步驟寫出的檔案（`calibration.json`、`stain_map.json`、`report.html`、QC 表）
請見[檔案格式](reference/file-formats.md)。

!!! tip "原則"
    **每個新資料集都要有自己的校準**，從該資料集的多個檔案取樣，而且在使用
    向量之前，要有人看過 QC 表。

## 你想從哪裡開始？

<div class="grid cards" markdown>

-   :material-download:{ .lg .middle } **安裝**

    ---

    pyHisto 以 pixi 安裝和執行。

    [:octicons-arrow-right-24: 安裝](start/install.md)

-   :material-play-circle-outline:{ .lg .middle } **第一次校準**

    ---

    三個指令，從 CZI 檔到 QC 報告。

    [:octicons-arrow-right-24: 教學](start/first-calibration.md)

-   :material-lightbulb-outline:{ .lg .middle } **了解原理**

    ---

    切片、染色向量、為什麼要多個區域，以及「變異」的意思。

    [:octicons-arrow-right-24: 核心概念](concepts/index.md)

-   :material-language-python:{ .lg .middle } **使用 API**

    ---

    `import pyHisto as histo`：每個函式的說明，都由程式碼自動產生。

    [:octicons-arrow-right-24: 參考資料](reference/index.md)

</div>

## 先知道這些

- **狀態：alpha。** 染色校準（`histo.open_slide`、`histo.stain`、
  `histo calibrate`）是穩定的核心。流程層、向量匯出和 HPC 執行都還在
  [規劃中](roadmap.md)。
- **輸入只接受 OME-Zarr。** 請先用
  [tanoa](https://github.com/Oxford-Zeiss-Centre-of-Excellence/Tanoa) 轉換 CZI
  （及其他格式）。`pyHisto.io` 裡較舊的 CZI 讀取器屬於
  [舊版](reference/legacy/index.md)。
- **不下判定。** 校準只回報染色顏色的變異有多大，從不說 PASS 或 FAIL。請見
  [染色變異是一種量測](concepts/variance.md)。
- **相關專案：**[tanoa](https://github.com/Oxford-Zeiss-Centre-of-Excellence/Tanoa)
  把 CZI 及其他顯微影像格式轉換成 pyHisto 讀取的 OME-Zarr。
