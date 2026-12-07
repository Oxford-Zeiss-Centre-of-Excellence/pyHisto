# 檔案格式

## QC 輸出組（`histo calibrate --out` / `qc.report`）

| 檔案 | 內容 |
|---|---|
| `calibration.json` | 完整結果（見下文）。 |
| `stain_map.json` | 校準後的向量，採用舊版染色對照格式（見下文）。 |
| `report.html` | 獨立的網頁，以相對連結引用 PNG 圖檔。 |
| `overlay_<slide>.png` | 縮圖（長邊 ≤ 1024 px），含組織輪廓、無資料區域輪廓和編號方框。 |
| `stain_density_<slide>.png` | `qc.stain_density_image`：染劑 1 的含量（參考向量、以該切片背景做 OD 反矩陣；黑 = 無、亮 = 密集；‖OD‖ > 1 的像素顯示為無），區域方框以青色標出，長邊 ≤ 1024 px。這就是依染色引導取樣所評分的圖。 |
| `separation_<NNN>_<slide>.png` | 啟用區域 `NNN` 的 RGB / 染劑 1 / 染劑 2 / Residual 條帶圖（每個面板長邊 ≤ 1024 px），附比例尺。 |
| `stain_vectors.png` | 已使用區域像素的 `qc.vector_plots` 圖（最多 10,000 點；每個區域的像素以其所屬切片的背景計算），1800 × 600 px。 |
| `qc_sheet_<slide>_<KK>.png` | QC 表：每張為總覽 + 8 個區域（[版面配置](../howto/read-qc-sheet.md)）。 |

`<slide>` 是切片 ID，其中 `A-Za-z0-9._-` 以外的字元會替換成 `_`。

### `candidates/`

由 `histo calibrate --candidates` 或 `qc.report(..., candidates=True)` 寫出
（[做法](../howto/compare-candidates.md)）。

| 檔案 | 內容 |
|---|---|
| `stain_map_<name>.json` | 一個候選矩陣，格式同 `stain_map.json`。 |
| `candidates.json` | `candidates`：依候選順序的 `{name: {stains, file, separation, leakage_by_region}}`，其中 `separation` 是 `histo.stain.separation` 在已使用區域像素上的結果（每個區域以所屬切片的背景計算），`leakage_by_region` 是每個已使用區域各一個 leakage；`bootstrap`：`histo.stain.bootstrap(calibration)`（`{stain: {median, p95, max, n_regions, n_boot}}`，單位為度）；`compare_regions`：比較表所用的啟用區域索引；`rules`：各項的計算方式。 |
| `compare_<NNN>.png` | 啟用區域 `NNN` 的 `qc.compare_candidates`（檔名只含區域索引；切片名稱列在 `report.html`）：每個候選的 RGB、染劑 1、染劑 2 及其向量圖。最多取 4 個 ‖OD‖ 第 95 百分位數最大的已使用區域。 |
| `candidate_vectors.png` | `qc.candidate_vector_plots`：每個候選一列染色向量圖，像素相同。 |
| `leakage_by_region.png` | `leakage_by_region` 的 `qc.separation_boxplot`：x 軸為候選，每個已使用區域一個點。 |

候選名稱的格式為 `<染劑 1 的來源>-<染劑 2 的來源>`（`est`、`ref`、`midNN`、`ext`；例如
`stain_map_est-ref.json`，見[比較候選矩陣](../howto/compare-candidates.md)）。以 `extra`
傳入的名稱中，`A-Za-z0-9._+-` 以外的字元在檔名中會替換成 `_`。

## `stain_map.json`

膠原蛋白分析流程和由 QuPath 匯出的對照檔原本就使用的格式：染劑名稱 → 單位
RGB 光密度向量，依序排列。染劑名稱來自所用的[染色方法](../imaging/staining-protocols.md)
（此例為 `psr-fg`）。

```json
{
    "PSR": [0.4253907917734923, 0.7525956444533248, 0.5026355242362065],
    "FG": [0.9397786917362384, 0.19246947388490762, 0.2824385104425232],
    "Residual": [0.15930211124270702, 0.4844525752612502, -0.8601909902320292]
}
```

以 `StainMatrix.from_json(path)` 讀取。若只提供兩種染劑，第三個
（`Residual`）會以兩者正規化後的外積計算；若提供了第三個向量，則原樣保留。

## `calibration.json`

`Calibration.to_json()`：結果是確定性的（沒有時間戳記），所以相同的輸入和
種子會產生逐位元組相同的檔案。

| 鍵 | 型別 | 意義 |
|---|---|---|
| `stains` | 染色對照 | **結果**：逐染劑的穩健球面中位數，Residual $= (\mathbf{s}_1 \times \mathbf{s}_2)/\lVert \mathbf{s}_1 \times \mathbf{s}_2 \rVert$。 |
| `pooled` | 染色對照或 `null` | 合併所有啟用區域像素的估計。僅供診斷。 |
| `variance` | `{stain: {median, mean, sd, p95, max, n_used}}` | 使用中區域的向量與 `stains` 的角度偏差（度）。 |
| `deviations` | 清單，每個啟用區域一項 | 使用中的區域為 `{stain: degrees}`，未使用的區域為 `null`。 |
| `excluded` | `{"<index>": reason}` | 未使用的啟用區域：`"single-stain"` 或 `"failed"`。鍵是啟用區域的索引，以字串表示。 |
| `per_region` | 染色對照清單 / `null` | 每個啟用區域自己的估計（失敗時為 `null`）。 |
| `eigen_ratios` | 數字清單 / `null` | 每個區域 OD 共變異數的 $\lambda_2/\lambda_1$（單一染劑檢查）。 |
| `params` | 物件 | 見下文。 |
| `regions` | 區域清單 | 所有區域（啟用和停用的），格式同 `regions.json`。 |
| `pyhisto_version` | 字串 | 寫出此檔案的 pyHisto 版本。 |
| `estimated_stains` | 染色對照 | 僅在 `histo select-stains` 之後出現：`stains` 被選定的候選取代時，保留下來的校準估計值。只寫入一次。 |

`params`：

| 鍵 | 意義 |
|---|---|
| `method` | 估計器後端（`numpy` / `qupath`）。 |
| `reference` | 用於命名／排序的參考染色對照，或 `null`。 |
| `protocol` | 由 `histo calibrate` 加入：所用參考的[染色方法](../imaging/staining-protocols.md)（例如 `"psr-fg"`）；若指定了 `--reference FILE` 則為 `null`。 |
| `background` | 若有指定則為固定的白色基準，否則為 `null`。 |
| `background_per_slide` | `{slide_id: [R, G, B]}`，每張切片的區域所用的白色基準。 |
| `background_pooled` | 合併診斷所用的白色基準。 |
| `background_level` | `{slide_id: level}`，量測背景所用的金字塔層級；若指定了 `background` 則為 `null`。 |
| `background_glass_px` | `{slide_id: n}`，量測背景所用的玻片像素數，或 `null`。 |
| `min_glass_px` | 所需的最少玻片像素數（預設 50,000）。 |
| `smooth` | 是否套用了 QuPath GUI 的平滑處理。 |
| `min_eigen_ratio` | $\lambda_2/\lambda_1$ 的單一染劑門檻（預設 0.02）。 |
| `estimator` | 傳入的額外估計器參數（例如 `min_stain`）。 |
| `aggregation` | `"per-region spherical median (Weiszfeld on S2)"`。 |
| `selection` | 僅在 `histo select-stains` 之後出現：`{"name", "from": "candidates", "note", "file"}`，即 `stains` 目前是哪個候選、所附的備註，以及它的染色對照檔（相對於校準所在的資料夾）。 |
| `cli`、`seed`、`sampling` | 由 `histo calibrate` 加入：stores、n_per_slide、size、level、min_tissue_frac、sampling、min_glass_px、channel_order、reference_file、protocol；種子；以及取樣策略（`"stain"` 或 `"random"`）。 |

## `regions.json`（`RegionSet.to_json()`）

```json
{
  "version": 1,
  "regions": [
    {"slide_id": "slide.ome.zarr", "level": 0, "x": 29871, "y": 5351,
     "w": 512, "h": 512, "source": "auto", "enabled": true}
  ]
}
```

`x, y, w, h` 是 `level` 層的像素座標。`source` 為 `"auto"`（自動提議）或
`"user"`。`RegionSet.from_json` 也接受單純的區域清單；缺少 `source` 時預設為
`"user"`，缺少 `enabled` 時預設為 `true`。

## 輸入：OME-Zarr

請見[切片與 OME-Zarr](../concepts/slides.md)：NGFF 0.5
（[tanoa](https://github.com/Oxford-Zeiss-Centre-of-Excellence/Tanoa)）或 0.4、
uint8、3 個通道，並帶有 `omero` 通道標籤或明確指定的 `channel_order`。
