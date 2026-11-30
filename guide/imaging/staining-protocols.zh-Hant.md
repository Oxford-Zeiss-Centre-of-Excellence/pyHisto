# 染色方法

pyHisto 不限於單一種染色。色彩去卷積需要**兩個**染色向量（再加上 Residual），
而不論是哪些染劑，校準都會從你的切片量出這兩個向量。**染色方法**只告訴
pyHisto 這兩個量到的向量**叫什麼名字**，以及**以什麼順序**回傳。

## 內建的染色方法

| 染色方法 | 染劑 1 | 染劑 2 | 典型用途 | 第三種染劑（不估計） | 參考向量來源 |
|---|---|---|---|---|---|
| `psr-fg`（預設） | PSR | FG（固綠） | 膠原蛋白，並以固綠對比染色非膠原蛋白 | 苦味酸和任何細胞核染劑都歸入 Residual | pyHisto 原本 `histo calibrate` 的預設（大致的 PSR／固綠方向） |
| `psr` | PSR | Background (picric acid)（苦味酸背景） | **沒有**對比染色的天狼星紅 | 任何細胞核染劑（例如 Weigert 蘇木素）歸入 Residual | PSR 同 `psr-fg`；苦味酸為近似的黃色（純藍光吸收者，即 Fiji Colour Deconvolution 中「CMY」的黃色） |
| `masson-trichrome` | Collagen (aniline/methyl blue)（膠原蛋白，苯胺藍／甲基藍） | Cytoplasm (Biebrich scarlet/ponceau-fuchsin)（細胞質，Biebrich 猩紅／麗春紅－品紅） | Masson 三色染色：膠原蛋白呈藍色，細胞質和肌肉呈紅色 | 鐵蘇木素（細胞核）：不是兩個向量之一；原則上歸入 Residual，但因為呈藍黑色，大多落在藍色通道（見[首頁](../index.md)） | Fiji Colour Deconvolution，「Masson Trichrome」 |
| `he` | Hematoxylin（蘇木素） | Eosin（伊紅） | H&E | — | QuPath 0.7.0 預設值 |
| `h-dab` | Hematoxylin（蘇木素） | DAB | 明視野免疫組織化學（IHC） | — | QuPath 0.7.0 預設值（Ruifrok & Johnston） |
| `azan-mallory` | Collagen (aniline blue)（膠原蛋白，苯胺藍） | Nuclei/cytoplasm (azocarmine)（細胞核／細胞質，偶氮胭脂紅） | Azan（Heidenhain）／Mallory 三色染色 | 橘黃 G 歸入 Residual | Fiji Colour Deconvolution，「Azan-Mallory」 |
| `alcian-blue-h` | Alcian blue（阿爾辛藍） | Hematoxylin（蘇木素） | 酸性黏液／GAG | 若改用核固紅對比染色，則未納入模型 | Fiji Colour Deconvolution，「Alcian blue & H」 |

### 範例

凡是有公開或已註明出處影像的染色方法，各放一個裁切範例。每列顯示經白色校正的
RGB 裁切影像及其兩種染劑，每種染劑單獨以自己的顏色重新繪出（白色 = 沒有）；
向量**只從該裁切影像**估計，使用
`histo.stain.estimate(rgb, reference=histo.stain.reference(name))`，再以
`histo.stain.qc.channel_separation` 繪出。

| 染色方法 | RGB \| 染劑 1 \| 染劑 2 | 影像 |
|---|---|---|
| `psr-fg` | ![PSR/FG 小鼠肺臟：RGB、PSR、FG](../assets/img/figures/protocol_psr_fg.jpg){ width="420" loading=lazy } | 小鼠肺臟，第 16 週。影像：Dafni Gyftaki-Venieri 與 Nan Yang，Nanchahal 研究組，牛津大學 Kennedy 風濕病研究所。 |
| `psr` | ![僅 PSR 的人類肝臟影像塊：RGB、PSR、苦味酸背景](../assets/img/figures/protocol_psr.jpg){ width="420" loading=lazy } | 人類肝臟（MASLD），512 px 影像塊。Image: Decoding Fibrosis / CoCoMASLD tiles — Wojciechowska M., Zenodo, [doi:10.5281/zenodo.20929332](https://doi.org/10.5281/zenodo.20929332), CC BY 4.0 (tile unmodified; panels derived). |
| `masson-trichrome` | ![Masson 三色染色小鼠腎臟：RGB、膠原蛋白、細胞質](../assets/img/figures/protocol_masson_trichrome.jpg){ width="420" loading=lazy } | 小鼠腎臟。Image: OpenSlide test data, Zeiss-5, Venklab, Pathology, UTHSCSA ([source](https://openslide.cs.cmu.edu/download/openslide-testdata/Zeiss/)), CC0 1.0. |
| `he` | ![H&E 裁切影像：RGB、蘇木素、伊紅](../assets/img/figures/protocol_he.jpg){ width="420" loading=lazy } | 明視野 H&E（來源未註明組織）。Image: OpenSlide test data, Aperio `CMU-1-Small-Region.svs` ([source](https://openslide.cs.cmu.edu/download/openslide-testdata/Aperio/)), CC0 1.0. |
| `h-dab` | 目前還沒有公開範例。 | — |
| `azan-mallory` | 目前還沒有公開範例。 | — |
| `alcian-blue-h` | 目前還沒有公開範例。 | — |

`histo calibrate --list-protocols` 會列出這份清單和參考向量；
`histo.stain.protocol_info(name)` 則回傳每個染色方法的說明、第三種染劑的
註記和確切來源。名稱不分大小寫，常見別名也可以（`trichrome`、`h&e`、`hdab`、
`picrosirius` 等）。

!!! warning "參考永遠不決定數值"
    參考向量只需要**大致**指向正確的方向。校準後的向量永遠來自你的切片；
    兩個使用相同染色方法的資料集會得到不同的向量，這正是校準的目的。

## 命名和排序如何運作

QuPath 的「Estimate stain vectors」會在 OD 空間中找出兩個方向
$\mathbf{s}_1, \mathbf{s}_2$（見[染色向量與校準](../concepts/calibration.md)）；
哪一個排在前面是任意的。設染色方法的參考向量為 $\mathbf{r}_1, \mathbf{r}_2$，
$\theta(\mathbf{u}, \mathbf{v})$ 為兩個向量之間的角度，當

$$
\min\big(\theta(\mathbf{s}_1, \mathbf{r}_2),\ \theta(\mathbf{s}_2, \mathbf{r}_1)\big)
\;<\;
\min\big(\theta(\mathbf{s}_1, \mathbf{r}_1),\ \theta(\mathbf{s}_2, \mathbf{r}_2)\big)
$$

時，兩者會**交換**，然後依參考命名：染劑 1 取 $\mathbf{r}_1$ 的名稱，染劑 2 取
$\mathbf{r}_2$ 的名稱。對 **H&E**（`he`），QuPath 使用另一條規則，pyHisto 也
一樣：紅光光密度較大的向量是蘇木素。

## 選擇染色方法

=== "命令列"

    ```bash
    pixi run histo calibrate zarr/*.ome.zarr --protocol masson-trichrome --out qc/trichrome
    pixi run histo calibrate --list-protocols
    ```

=== "Python"

    ```python
    import pyHisto as histo

    ref = histo.stain.reference("masson-trichrome")
    cal = histo.stain.calibrate(slides, regions, reference=ref)
    ```

請依照**切片上實際有什麼**來選擇，而不是依照你想量測什麼：有固綠對比染色的
PSR 切片是 `psr-fg`，同樣的染色但沒有對比染色則是 `psr`。所選的染色方法會存在
`calibration.json`（`params.protocol`），它的染劑名稱也會成為 `stain_map.json`
的鍵名。

## 沒有列出的染色

寫一個包含你的兩種染劑的染色對照 JSON，例如在 QuPath 中量測一次
（*Analyze ▸ Preprocessing ▸ Estimate stain vectors*），或取自文獻（這裡的數字
僅為示意）：

```json
{"Orcein": [0.36, 0.67, 0.65], "Counterstain": [0.80, 0.50, 0.33]}
```

再以 `--reference my_stains.json`（命令列；會覆蓋 `--protocol`）或
`reference=histo.StainMatrix.from_json("my_stains.json")`（Python）傳入。和
內建的染色方法一樣，這個檔案只負責替兩個向量命名和排序；數值仍然是從你的
切片量出來的。

## 只有 PSR 與 PSR + 固綠 { #psr }

天狼星紅既會**搭配**固綠對比染色使用（`psr-fg`），也會**單獨**使用（`psr`）。
沒有固綠時，切片上的第二種顏色是苦味酸的黃色和淡色的非膠原蛋白組織，而不是
綠色染劑；把它叫做「FG」是錯的。[染色向量與校準](../concepts/calibration.md)中的
小鼠 gWAT 影像只有 PSR，下面的公開人類肝臟影像塊也是。

<figure markdown="span">
  ![一塊 PSR 染色的人類肝臟影像塊、它的 PSR（膠原蛋白）通道、第二個（非膠原蛋白）通道，以及畫上兩種輪廓的影像塊：綠色是 pyHisto 找到的膠原蛋白，藍色是專家的膠原蛋白標註；Dice 0.91](../assets/img/figures/psr_liver_fibrosis.jpg)
  <figcaption markdown>纖維化範例，僅 PSR：一塊 512 px 的 PSR 染色人類肝臟影像塊
  （MASLD）、它的 PSR（膠原蛋白）通道和第二個（非膠原蛋白）通道，所用向量是在
  12 個公開影像塊上校準而得（24 個區域，使用 22 個；各區域間的離散程度中位數：
  PSR 4.0°、第二染色 5.9°）。對 PSR 通道做閾值分割（多層 Otsu，4 類，取第 1 類，
  與膠原蛋白流程相同）得到綠色輪廓；藍色輪廓是資料集的專家膠原蛋白遮罩。這塊
  影像的 Dice 為 0.91（12 塊的平均為 0.64，範圍 0.16–0.91）。
  Image: Decoding Fibrosis / CoCoMASLD tiles — Wojciechowska M., Zenodo, [doi:10.5281/zenodo.20929332](https://doi.org/10.5281/zenodo.20929332), CC BY 4.0 (tiles unmodified; panels derived).</figcaption>
</figure>

本指南中每個資料集的染色，請見[資料來源](data-sources.md)。
