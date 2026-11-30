# 切片與 OME-Zarr

## 用淺白的話說

全切片掃描影像大到無法當成一張圖開啟：單一個小鼠肺臟場景就有
37298 × 35806 像素，RGB 約 4 GB。因此它以**金字塔**形式儲存：全解析度影像
（level 0）加上較小的副本（level 1 是一半大小，level 2 是四分之一，以此類推），
每一層在磁碟上都切成圖塊（chunks）。**OME-Zarr** 就是這類金字塔開放的社群
標準。

![一張大影像被切成圖塊網格；每個圖塊在 OME-Zarr 資料夾中存成自己的小檔案；讀取程式一次只取一個需要的圖塊檔案，從每個圖塊量到的數字依序填入結果表格和圖表。](../assets/img/wavu/zarr-chunking.svg){ width="800" }

*一張大影像變成一個裝滿小檔案的資料夾。讀取程式一次只取需要的檔案，
逐塊處理，從不需要把整張影像放進記憶體。*<br>
<small>插圖：[Wavu](https://github.com/Oxford-Zeiss-Centre-of-Excellence/Wavu)，Oxford-Zeiss Centre of Excellence（GPL-3.0）</small>

pyHisto 的 `Slide` 是通往一個 OME-Zarr 金字塔的視窗。它從不載入整張影像；
只讀取你要求的方框、你要求的層級。

```python
import pyHisto as histo

slide = histo.open_slide("slide.ome.zarr")
print(slide)
print(slide.n_levels, [slide.level_shape(l) for l in range(slide.n_levels)])
print([slide.downsample(l) for l in range(slide.n_levels)], slide.mpp, slide.channel_order)
```

```text
Slide('slide.ome.zarr', levels=4, shape0=(35806, 37298), mpp=0.1725, stored=BGR)
4 [(35806, 37298), (17903, 18649), (8951, 9324), (4475, 4662)]
[1.0, 2.0, 4.0, 8.0] 0.1725 BGR
```

這個 store 由 [tanoa](https://github.com/Oxford-Zeiss-Centre-of-Excellence/Tanoa)
從 Axioscan CZI 寫出，共有 4 層；level 0 為每像素 0.1725 µm；通道以
**B, G, R** 的順序儲存。

![slide.ome.zarr 資料夾內有一個中繼資料檔和金字塔層級 0 到 3，每層是前一層的一半大小；level 0 切成 1024 × 1024 的圖塊，4 × 4 個圖塊組成一個 shard，也就是磁碟上的一個檔案；要求的區域在 level 0 上移動，只讀取它底下的圖塊；中繼資料列出軸 t、c、z、y、x，通道標籤 Blue、Green、Red，以及 level 0 每像素 0.1725 µm；read_region 把儲存的 B、G、R 平面重新排列成 R、G、B 影像塊。](../assets/img/ome_zarr_slide.svg){ width="800" }

*`Slide` 在 tanoa store 裡看到的內容。level 0 切成 1024 × 1024 像素的
圖塊，4 × 4 個圖塊打包成一個 **shard**，也就是磁碟上的單一檔案（每個檔案
一個通道）。`read_region` 只讀取要求方框底下的圖塊，並依通道標籤把儲存的
B、G、R 平面轉成真實 RGB 影像塊。*

## 怎麼得到它：tanoa

pyHisto 不讀取 CZI、LIF、OIB 或 TIFF 檔。轉換是另外一個步驟，由
**[tanoa](https://github.com/Oxford-Zeiss-Centre-of-Excellence/Tanoa)** 負責，
它會寫出帶有實體像素尺寸和通道名稱的 OME-Zarr（NGFF 0.5、Zarr v3）。批次
處理時，`tanoa.to_ome_zarr(src, dst, series=...)` 會為每個場景寫出一個 store。

## 真實 RGB：由通道標籤決定

Zeiss 掃描器以 **Bgr24** 儲存明視野彩色影像：藍色在前。tanoa 保留這個順序，
並把通道標記為 `Blue, Green, Red`。`Slide` 依這些標籤把儲存的通道對應到
**R, G, B**，而且只在一個地方（`read_region`）處理，因此下游看到的都是真實
RGB。

### 為什麼通道順序很重要 { #why-channel-order-matters }

彩色影像是三個數字平面，但各種檔案對它們的順序並不一致。許多顯微鏡與影像
格式以藍、綠、紅（**BGR**）儲存顏色：Zeiss「Bgr24」CZI 檔、Windows 點陣圖、
OpenCV。而大多數分析工具，包括 QuPath 的染色向量，都假設紅、綠、藍
（**RGB**）。

如果順序錯了，紅色和藍色會被悄悄對調。對軟體來說影像看起來仍然合理，但每個
像素的光密度都指向不同的方向，染色向量不再對應到染料，分離出來的「PSR」
通道會混入對比染色。在天狼星紅染色的肺臟切片上，對調紅色和藍色使量得的
膠原蛋白比例改變了約 8–12 個百分點。

顏色對調用肉眼很容易看出來：應該是紅色的膠原蛋白看起來偏藍或偏紫，固綠
對比染色則看起來是橘色。

pyHisto 的處理方式：

- 從 OME-Zarr 中繼資料讀取 `Red/Green/Blue` 或 `R/G/B`（任何順序）這類通道
  標籤並加以採用；
- **沒有**標籤的 3 通道 store 會引發錯誤，除非你傳入
  `channel_order="RGB"` 或 `"BGR"`；
- 明確指定的 `channel_order` 若與標籤矛盾，也會引發錯誤。

因此通道順序永遠是已知的，絕不靠猜測。

## 層級、縮小倍率與像素尺寸

| 呼叫 | 回傳 | 說明 |
|---|---|---|
| `slide.level_shape(level)` | `(height, width)` | 該層的像素數 |
| `slide.downsample(level)` | 相對於 level 0 的縮小倍率 | 由中繼資料中的實體尺度計算（此例為 1、2、4、8） |
| `slide.mpp` | level 0 每像素的 µm 數 | 取自中繼資料，或 `open_slide(..., mpp=0.25)` |
| `slide.level_mpp(level)` | 該層每像素的 µm 數 | `mpp × downsample(level)` |
| `slide.read_region(level, x, y, w, h)` | `(h, w, 3)` 的 uint8 真實 RGB 陣列 | `x, y, w, h` 是該層的像素座標 |
| `open_slide(..., mpp=0.25)` | 一個 `Slide` | 覆寫中繼資料中的像素尺寸 |

上面範例切片的實際數值：

| 層級 | 形狀（高 × 寬，像素） | 縮小倍率 | 每像素 µm |
|---|---|---|---|
| 0 | 35806 × 37298 | 1 | 0.1725 |
| 1 | 17903 × 18649 | 2 | 0.345 |
| 2 | 8951 × 9324 | 4 | 0.69 |
| 3 | 4475 × 4662 | 8 | 1.38 |

## 無資料區域：黑色畫布

拼接掃描只涵蓋偵測到組織的圖塊；矩形畫布的其餘部分存成 **0, 0, 0**（黑色）。
這既不是組織也不是玻片，pyHisto 把它視為**無資料**：

- `slide.nodata_mask(level)` 標記所有通道都為 0 的像素；
- 無資料區域會從組織遮罩、背景（白色基準）估計和區域取樣中排除：校準區域
  絕不會包含無資料像素。

## 用陣列代替檔案

在測試和筆記本中，也可以用 NumPy 或 dask 陣列，只要說明它是什麼：

```python
slide = histo.open_slide(rgb_array, channel_order="RGB", mpp=0.25, slide_id="crop")
```

陣列必須是 uint8，形狀為 `(Y, X, 3)` 或 `(3, Y, X)`。只支援 uint8 RGB 切片。

## 確切規則

![一個有兩個通道的影像堆疊：Fiji 裡的平面和通道變成一個陣列，軸依序為時間、平面、通道，然後是列和行；長度為 1 的軸會被省略。](../assets/img/wavu/axes.svg){ width="640" }

*每個影像軸都有名稱：時間、平面（z）、通道，以及每個平面的列與行
（y、x）。這張圖顯示 Wavu 在記憶體中使用的順序；OME-Zarr store 則把同樣的
軸列為 `t, c, z, y, x`。明視野切片只有一個時間點和一個平面，因此 pyHisto
處理的是通道和 y × x。*<br>
<small>插圖：[Wavu](https://github.com/Oxford-Zeiss-Centre-of-Excellence/Wavu)，Oxford-Zeiss Centre of Excellence（GPL-3.0）</small>

- 接受的 store：tanoa NGFF 0.5（軸為 `t,c,z,y,x`）、舊版 pyHisto 4D
  `c,z,y,x`、NGFF 0.4 風格的頂層屬性。
- 通道順序來自 `omero` 通道標籤或 `channel_order`；絕不猜測。
- 縮小倍率 = 各層的實體 `scale` / level 0 的 scale（若缺少 scale：
  level 0 寬度 / 該層寬度）。
- 讀取是惰性的：只讀取與要求視窗重疊的 chunks。
- `thumbnail(max_px)` 讀取長邊仍至少 `max_px` 的最粗層級，以逐列條帶
  （記憶體有上限）做方框平均。

請見 [`pyHisto.slide` API](../reference/api/slide.md)。
