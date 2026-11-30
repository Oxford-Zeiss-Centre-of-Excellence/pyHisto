# 第一次校準

在這份教學中，你會拿一個天狼星紅（PSR）+ 固綠（Fast Green）染色切片（染色方法
`psr-fg`）的 Axioscan CZI 檔，把它轉換成 OME-Zarr，校準它的染色向量，再閱讀
QC 報告。總共只要三個指令。若是其他染色，請選擇對應的
[染色方法](../imaging/staining-protocols.md)；步驟完全相同。

## 1. 用 tanoa 把 CZI 轉換成 OME-Zarr

pyHisto **只讀取 OME-Zarr**。[tanoa](https://github.com/Oxford-Zeiss-Centre-of-Excellence/Tanoa)
負責轉換 CZI，而且很重要的一點是，它會記錄每個儲存的通道分別是紅、綠、藍
哪一個：

```bash
tanoa convert slide.czi slide.ome.zarr
```

tanoa 預設轉換第一個場景（series 0）。若檔案有多個場景，請用 `--series 1`、
`--series largest` 或 `--series all`（每個場景一個 store，
`<stem>_s<i>.ome.zarr`）。批次處理時，`tanoa.to_ome_zarr()` 可以在 Python 中
做同樣的事。

??? info "為什麼不直接讀 CZI？"
    Zeiss 以 **Bgr24** 格式儲存明視野彩色影像：藍、綠、紅。tanoa 會把通道標籤
    `Blue, Green, Red` 寫進 OME-Zarr 中繼資料，pyHisto 再依這些標籤回傳
    **真實 RGB**。pyHisto 較舊的 CZI 讀取器回傳的是 BGR，卻當成 RGB 處理，
    結果染色向量被套用在顏色互換的資料上。請見
    [切片與 OME-Zarr](../concepts/slides.md)。

## 2. 校準

=== "命令列"

    ```bash
    pixi run histo calibrate slide.ome.zarr --protocol psr-fg --n-per-slide 12 --out qc/slide
    ```

=== "Python"

    ```python
    import pyHisto as histo

    slide = histo.open_slide("slide.ome.zarr")
    regions = histo.stain.propose_regions([slide], n_per_slide=12, size_px=512)
    cal = histo.stain.calibrate([slide], regions,
                                reference=histo.stain.reference("psr-fg"))
    histo.stain.qc.report(cal, [slide], "qc/slide")
    ```

    `reference` 只負責替估計出的兩種染劑**命名和排序**（這是 QuPath 的交換
    規則）；`psr-fg` 是 CLI 的預設染色方法，所以 `--protocol psr-fg` 可以省略。
    只有 PSR、沒有固綠時用 `psr`，Masson 三色染色用 `masson-trichrome`，H&E 用
    `he`（`histo calibrate --list-protocols` 會列出全部）。

pyHisto 會在組織內放置 12 個 512 × 512 像素的方框，用 QuPath 的演算法估計
每個方框的染色向量，再把結果合併。在一個小鼠肺臟場景（37298 × 35806 px，
0.1725 µm/px）上，指令輸出：

```text
stain vectors:
  PSR: [0.4913, 0.7150, 0.4974]
  FG: [0.9333, 0.1923, 0.3032]
  Residual: [0.1822, 0.4741, -0.8614]
stain variance across regions (deg):
  stain       median    mean      sd     p95     max  n_used
  PSR           6.39    6.39    3.71   12.72   12.84      12
  FG            2.00    2.17    1.13    3.92    4.96      12
  Residual      2.80    3.51    2.28    7.16   10.15      12
report: qc/slide/report.html
```

- **stain vectors（染色向量）**就是結果：RGB 光密度空間中的單位向量。
- **stain variance（染色變異）**說明各個區域的向量與這個結果相差多少度。
  這裡固綠的顏色非常一致（中位數 2.0°），PSR 則較不一致（中位數 6.4°，有兩個
  區域接近 13°）。這是一種量測，不是評分：請見
  [染色變異是一種量測](../concepts/variance.md)。
- 若某個區域只含一種染劑，它會被列為 **not used（未使用）**（此例中沒有）。

用兩張圖來看這次執行會更容易判斷，兩者都寫在 QC 資料夾裡，或可從
`calibration.json` 畫出：

<figure markdown="span">
  ![切片縮圖：組織以綠色勾勒，12 個編號的青色方框大多位於氣道與血管周圍](../assets/img/figures/calibration_region_overlay.jpg){ width="640" }
  <figcaption markdown>12 個區域的位置（`overlay_<slide>.png`，由
  `histo.stain.qc.region_overlay` 產生）：經白色校正的縮圖，組織輪廓為綠色，
  掃描器的無資料區域為黑色，區域方框的編號與 QC 表相同，比例尺 1 mm。
  PSR/FG 染色小鼠肺臟（第 16 週）。
  影像：Dafni Gyftaki-Venieri 與 Nan Yang，Nanchahal 研究組，牛津大學 Kennedy 風濕病研究所。</figcaption>
</figure>

<figure markdown="span">
  ![盒鬚圖：x 軸為染劑（PSR、FG、Residual），y 軸為每個區域的偏差角度，每個區域一個點](../assets/img/figures/calibration_stain_variance.jpg)
  <figcaption markdown>與上表相同的染色變異：每種染劑一個盒鬚（中位數、四分位數，鬚線為 1.5 × IQR），
  每個區域一個點（`calibration.json` 中的 `deviations`）。FG 的區域緊密集中在
  2° 左右；PSR 的區域則散布到 13°。與上圖同一個小鼠肺臟。
  影像：Dafni Gyftaki-Venieri 與 Nan Yang，Nanchahal 研究組，牛津大學 Kennedy 風濕病研究所。</figcaption>
</figure>

## 3. 檢視 QC 報告

用瀏覽器開啟 `qc/slide/report.html`。資料夾中包含：

| 檔案 | 內容 |
|---|---|
| `report.html` | 要閱讀的頁面：變異表、總覽圖、區域條帶、向量、參數 |
| `qc_sheet_<slide>_01.png`、`_02.png`、... | 每 8 個區域一張可列印的表（見下文） |
| `overlay_<slide>.png` | 切片縮圖，含組織輪廓和編號方框 |
| `separation_<NNN>_<slide>.png` | 每個區域一張全解析度條帶圖 |
| `stain_vectors.png` | 像素光密度與染色向量，呈現方式同 QuPath 的「Visual Stain Editor」（[解讀方式](../concepts/calibration.md)） |
| `stain_map.json` | 向量，格式與去卷積步驟讀取的相同 |
| `calibration.json` | 全部內容：向量、變異、各區域結果、參數、區域 |

**QC 表**是最快的檢查方式：

<figure markdown="span">
  ![QC 表：上方是切片總覽和編號的區域方框；下方是分成 2 欄的 8 個區域，每個區域是一條 RGB、PSR、FG 和 Residual 的條帶](../assets/qc_sheet_example.jpg)
  <figcaption markdown>PSR/FG 染色小鼠肺臟（第 16 週）的 QC 表。
  影像：Dafni Gyftaki-Venieri 與 Nan Yang，Nanchahal 研究組，牛津大學 Kennedy 風濕病研究所。</figcaption>
</figure>

- **上方**：裁切到組織範圍、橫跨整張表寬度的切片，組織輪廓以綠色標示，掃描器未涵蓋的區域（無資料區域）
  為黑色並以洋紅色勾勒，另有編號的區域方框。角落有 1 mm 的比例尺。
- **下方**：4 列 × 2 個區域。每個區域是一條由四個方格組成的條帶，
  **RGB | PSR | FG | Residual**，上方的標題列顯示編號、`used` 或 `not used`、
  位置，以及它自己的 PSR 和 FG 向量與結果相差多少。
- **RGB** 方格經過**白色校正**：每個通道都經過縮放，讓切片背景變成純白，
  $I'_c = \min\!\big(255,\ \operatorname{round}(255 \cdot I_c / I_{0,c})\big)$
  （無資料像素維持黑色）。這就是去卷積「看到」的影像；僅供顯示用。它的
  比例尺標示區域大小（此例為 10 µm）。
- **PSR**、**FG** 和 **Residual** 把每種染劑的含量單獨以它自己的顏色重新繪出：
  白色表示沒有。染劑含量 $c$（限制在 $[0, 3]$ 之間）搭配染色向量
  $\mathbf{s}$，在每個通道 $k$ 繪成 $255 \cdot 10^{-c\,s_k}$。

!!! success "結果良好時的樣子"
    膠原纖維出現在 **PSR** 方格，而**不**出現在 FG 方格；細胞質和肌肉出現在
    **FG**，而不在 PSR；**Residual** 方格幾乎是空的。若 Residual 方格中有明顯的
    結構，表示這兩個向量無法妥善解釋影像的顏色。

若看起來不是這樣，請閱讀[解讀 QC 表](../howto/read-qc-sheet.md)。

## 4. 使用向量

`stain_map.json` 的格式和膠原蛋白分析流程原本讀取的染色顏色對照檔相同
（這裡是 `{"PSR": [r, g, b], "FG": [...], "Residual": [...]}`；鍵名就是染色方法
中的染劑名稱），所以可以直接取代
在 QuPath 中手動量測的檔案。

!!! warning "一張切片不等於一個資料集"
    這份教學只用了一個場景。實際分析時，請**跨資料集的多個檔案**進行校準：
    請見[校準新的資料集](../howto/new-dataset.md)。
