# 核心概念

三個觀念讓 pyHisto 的結果值得信賴。請依序閱讀；每一頁都先用淺白的文字說明，
最後列出程式碼遵循的確切規則。

<div class="grid cards" markdown>

-   :material-image-multiple-outline:{ .lg .middle } **切片與 OME-Zarr**

    ---

    對 pyHisto 而言「切片」是什麼：一個多解析度的 OME-Zarr store，以真實 RGB
    讀取，並帶有像素尺寸和無資料區域。

    [:octicons-arrow-right-24: 切片與 OME-Zarr](slides.md)

-   :material-palette-outline:{ .lg .middle } **染色向量與校準**

    ---

    染色向量是什麼、QuPath 如何估計它，以及 pyHisto 為什麼要在多張切片上取樣
    多個區域。

    [:octicons-arrow-right-24: 染色向量與校準](calibration.md)

-   :material-chart-bell-curve:{ .lg .middle } **染色變異是一種量測**

    ---

    變異表告訴你什麼，以及 pyHisto 為什麼從不說 PASS 或 FAIL。

    [:octicons-arrow-right-24: 染色變異](variance.md)

</div>
