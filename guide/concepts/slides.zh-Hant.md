# 切片與 OME-Zarr

## 用淺白的話說

全切片掃描影像大到無法當成一張圖開啟：單一個小鼠肺臟場景就有
37298 × 35806 像素，RGB 約 4 GB。因此它以**金字塔**形式儲存：全解析度影像
（level 0）加上較小的副本（level 1 是一半大小，level 2 是四分之一，以此類推），
每一層在磁碟上都切成圖塊（chunks）。**OME-Zarr** 就是這類金字塔開放的社群
標準。

pyHisto 的 `Slide` 是通往一個 OME-Zarr 金字塔的視窗。它從不載入整張影像；
只讀取你要求的方框、你要求的層級。

```python
import pyHisto as histo

slide = histo.open_slide("out_s1.ome.zarr")
print(slide)
print(slide.n_levels, [slide.level_shape(l) for l in range(slide.n_levels)])
print([slide.downsample(l) for l in range(slide.n_levels)], slide.mpp, slide.channel_order)
```

```text
Slide('out_s1.ome.zarr', levels=4, shape0=(35806, 37298), mpp=0.1725, stored=BGR)
4 [(35806, 37298), (17903, 18649), (8951, 9324), (4475, 4662)]
[1.0, 2.0, 4.0, 8.0] 0.1725 BGR
```

這個 store 由 [tanoa](https://github.com/Oxford-Zeiss-Centre-of-Excellence/Tanoa)
從 Axioscan CZI 寫出，共有 4 層；level 0 為每像素 0.1725 µm；通道以
**B, G, R** 的順序儲存。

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

!!! danger "為什麼這很重要：BGR 缺陷"
    pyHisto 較舊的 CZI → Zarr 路徑把 Bgr24 資料存成 BGR，之後卻當成 RGB 處理，
    把來自 QuPath 的 RGB 染色向量套用在顏色互換的資料上。現在 pyHisto
    拒絕猜測：

    - `Red/Green/Blue`、`R/G/B`（任何順序）這類標籤會被採用；
    - **沒有**標籤的 3 通道 store 會引發錯誤，除非你傳入
      `channel_order="RGB"` 或 `"BGR"`；
    - 明確指定的 `channel_order` 若與標籤矛盾，也會引發錯誤。

    這些規則都有回歸測試（`tests/test_slide.py`）。

## 層級、縮小倍率與像素尺寸

- `slide.level_shape(level)` 是該層的 `(height, width)`，單位為像素。
- `slide.downsample(level)` 是該層相對於 level 0 的縮小倍率，由中繼資料中的
  實體尺度計算（此例為 1、2、4、8）。
- `slide.mpp` 是 level 0 的像素尺寸（µm）；`slide.level_mpp(level)` 則是任一層的
  像素尺寸。
- 傳給 `read_region(level, x, y, w, h)` 的座標，是**該層的像素座標**。它回傳
  一個 `(h, w, 3)` 的 uint8 真實 RGB 陣列。

你可以用 `open_slide(..., mpp=0.25)` 覆寫像素尺寸。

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

- 接受的 store：tanoa NGFF 0.5（軸為 `t,c,z,y,x`）、舊版 pyHisto 4D
  `c,z,y,x`、NGFF 0.4 風格的頂層屬性。
- 通道順序來自 `omero` 通道標籤或 `channel_order`；絕不猜測。
- 縮小倍率 = 各層的實體 `scale` / level 0 的 scale（若缺少 scale：
  level 0 寬度 / 該層寬度）。
- 讀取是惰性的：只讀取與要求視窗重疊的 chunks。
- `thumbnail(max_px)` 讀取長邊仍至少 `max_px` 的最粗層級，以逐列條帶
  （記憶體有上限）做方框平均。

請見 [`pyHisto.slide` API](../reference/api/slide.md)。
