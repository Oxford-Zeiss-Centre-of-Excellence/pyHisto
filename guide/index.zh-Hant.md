---
title: 首頁
hide:
  - navigation
---

# pyHisto：全切片組織影像的校準染色向量

**pyHisto** 直接從你自己的切片量測各種染劑的顏色，讓色彩去卷積，以及由它
算出的每一個數字（例如天狼星紅 + 固綠染色切片的膠原蛋白百分比），都建立在
你可以檢查的向量上。

<figure markdown="span">
  ![Masson 三色染色的小鼠腎臟裁切影像，以及同一塊影像分離出的苯胺藍（膠原蛋白）通道、Biebrich 猩紅（細胞質）通道和幾乎空白的 Residual](assets/img/figures/home_trichrome_concept.jpg)
  <figcaption markdown>pyHisto 直接從切片本身量出每種染劑的顏色，再把它們分離：
  這裡是苯胺藍（膠原蛋白）和 Biebrich 猩紅（細胞質）。三色染色還有第三種染劑，
  即細胞核的蘇木素；它呈藍黑色，所以大多落在藍色通道，而不是 Residual，後者幾乎
  是空白的。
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
多大。傳入 `reference=` 染色矩陣，就能把它們命名為 PSR 和 FG；`histo calibrate`
預設就是這麼做。

## 為什麼要校準？

色彩去卷積會把每個 RGB 像素拆成各染劑的含量。為此它需要**染色向量**：
「純」PSR 和「純」固綠在光密度空間中的顏色。過去這些向量都是在 QuPath 裡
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
  ![同一張真實切片的處理流程，由左至右：CZI 切片總覽；tanoa 轉換後疊成多層金字塔的同一總覽；標出 histo calibrate 取樣的 12 個編號區域的總覽；QC 表；一塊裁切影像及其藍色與紅色染色通道；以及以黃色標出膠原蛋白遮罩的裁切影像](assets/img/figures/home_pipeline.jpg)
  <figcaption markdown>同一套步驟用在一張真實切片上：CZI 場景、OME-Zarr 金字塔、
  12 個校準區域、QC 表、一塊裁切影像的染色分離，以及膠原蛋白遮罩（多層 Otsu，
  4 類，取藍色通道最深的一類）。在這張三色染色切片上，藍色通道也包含細胞核，
  所以這個百分比只是示意，不是膠原蛋白的量測值。
  Image: OpenSlide test data, Zeiss-5 (Masson's trichrome, mouse kidney), Venklab, Pathology, UTHSCSA — CC0 1.0.</figcaption>
</figure>

同樣的流程畫成圖，並列出每個步驟寫出的檔案：

```mermaid
flowchart LR
    CZI["CZI<br/>(Axioscan)"]:::raw
    T["tanoa<br/>convert"]:::tool
    Z[("OME-Zarr<br/>+ 通道標籤")]:::data
    S["histo.open_slide<br/>真實 RGB"]:::py
    C["histo calibrate<br/>多個區域、<br/>多張切片"]:::py
    Q["QC 報告<br/>report.html、<br/>QC 表"]:::out
    M["stain_map.json<br/>calibration.json"]:::out
    D["去卷積 +<br/>膠原蛋白分割"]:::next
    CZI --> T --> Z --> S --> C
    C --> Q
    C --> M --> D

    classDef raw  fill:#eceff1,stroke:#607d8b,color:#263238
    classDef tool fill:#fff3e0,stroke:#ef6c00,color:#e65100
    classDef data fill:#f3e5f5,stroke:#6a1b9a,color:#4a148c
    classDef py   fill:#e3f2fd,stroke:#1565c0,color:#0d47a1
    classDef out  fill:#e8f5e9,stroke:#2e7d32,color:#1b5e20
    classDef next fill:#ffffff,stroke:#78909c,stroke-dasharray: 6 4,color:#455a64
```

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
