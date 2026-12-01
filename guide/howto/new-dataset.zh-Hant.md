# 校準新的資料集

!!! tip "原則"
    **每個新資料集都要有自己的校準**，區域取自**該資料集的多個檔案**，而且在
    向量用於去卷積之前，要有人檢查 QC 表。染色向量絕不從其他資料集、其他染色
    批次或舊的 JSON 檔複製過來。

## 1. 轉換每個檔案

用 [tanoa](https://github.com/Oxford-Zeiss-Centre-of-Excellence/Tanoa) 把資料集
的 CZI 檔轉換成 OME-Zarr，放進同一個資料夾，例如 `zarr/`
（`tanoa convert file.czi zarr/file.ome.zarr --series all` 會為每個場景寫出一個
store）。

## 2. 選擇要取樣的檔案

挑選能**涵蓋整個資料集**的檔案：不同的動物或病人、不同的組別（例如對照組和
處理組）、不同的染色日期。資料集不大時，就全部使用。取樣是逐切片進行，所以
你傳入的每張切片都會取 `--n-per-slide` 個區域。

## 3. 執行校準

=== "命令列"

    ```bash
    pixi run histo calibrate zarr/*.ome.zarr --protocol psr-fg \
        --n-per-slide 12 --size 512 --seed 0 \
        --out qc/calibration_2026-11-30
    ```

=== "Python"

    ```python
    from pathlib import Path
    import pyHisto as histo

    slides = [histo.open_slide(p) for p in sorted(Path("zarr").glob("*.ome.zarr"))]
    reference = histo.stain.reference("psr-fg")   # your staining protocol
    regions = histo.stain.propose_regions(slides, n_per_slide=12, size_px=512,
                                          strategy="stain", reference=reference)
    cal = histo.stain.calibrate(slides, regions, reference=reference)
    histo.stain.qc.report(cal, slides, "qc/calibration_2026-11-30")
    ```

請把 `psr-fg` 換成你的[染色方法](../imaging/staining-protocols.md)（`psr`、
`masson-trichrome`、`he`、`h-dab` 等）；若是沒有內建的染色，則傳入
`--reference FILE`。

每張切片都以惰性方式開啟；只會讀取取樣的方框，以及每張切片一個粗略層級
（用於組織遮罩、染劑含量圖和背景），所以透過網路共用資料夾也能運作。玻片
很少的切片會讓 pyHisto 讀取更精細的層級來量測背景（較慢）；若連 level 0 的
玻片像素都少於 `--min-glass-px`，執行會停止並指出該切片：請用
`--background R G B` 傳入它的玻片顏色（在 QuPath 或影像檢視器中於空白玻片上
量測）。

### 取樣參數

| 參數 | CLI | 預設值 | 作用 |
|---|---|---|---|
| `n_per_slide` | `--n-per-slide` | 10 | 每張切片的方框數。若組織放不下，回傳的數量會較少（並發出警告）。 |
| `size_px` | `--size` | 512 | 方框邊長，以**取樣層級**的像素計。 |
| `level` | `--level` | 0 | 方框所在的金字塔層級。level 1 搭配相同的 `size_px`，涵蓋的面積是 4 倍。 |
| `min_tissue_frac` | `--min-tissue-frac` | 0.8 | 方框內組織的最低比例（組織 = 任一通道 ≤ 0.9 × 背景）。 |
| `strategy` | `--sampling` | `"random"`（Python）／ `stain`（CLI） | `stain`：在粗略的含量圖上取兩種染劑最豐富且混合的方框，並分散於整個組織（需要 `reference`）；`random`：分層隨機。見[取樣](../concepts/calibration.md)。 |
| `seed` | `--seed` | 0 | 相同的 seed，相同的方框（僅 `random`；`stain` 的結果是確定的）。 |
| `min_glass_px` | `--min-glass-px` | 50,000 | 量測每張切片背景所需的玻片像素數。 |

!!! example "肺臟及其他稀疏組織"
    肺臟大部分是氣腔。用 512 px 的方框（在 0.17 µm/px 下為 88 µm）並要求 80 %
    組織，方框只能落在緻密區域（支氣管、血管），讓樣本產生偏差。肺臟請用
    **較大的區域和較低的組織比例**，例如：

    ```bash
    pixi run histo calibrate zarr/*.ome.zarr --n-per-slide 12 \
        --size 1024 --min-tissue-frac 0.5 --out qc/lung_calibration
    ```

    或在 level 1 取樣（`--level 1 --size 512`），以較少的像素涵蓋相同面積。

## 4. 檢查結果

1. 閱讀 `report.html` 中的變異表
   （[它代表什麼](../concepts/variance.md)）。
2. 查看每一張 QC 表（[怎麼看](read-qc-sheet.md)）：每種染劑都在它該在的地方
   （以 PSR + FG 為例：PSR 在膠原蛋白上、FG 在細胞質和肌肉上），Residual 幾乎
   是空的。
3. 查看標示為 **not used（未使用）**的區域：它們應該是單一染劑的區域。若數量
   很多，請選用較大的區域，讓每個區域都包含兩種染劑。

## 5. 保留整組輸出

把整個輸出資料夾和分析一起保存：`calibration.json` 記錄了向量、各區域結果、
每張切片的背景、區域和所有參數，可據以重現這次執行（相同的輸入 + 相同的
seed 會產生相同的 JSON，其中沒有時間戳記）。把 `stain_map.json` 當作去卷積
步驟的染色對照檔使用。
