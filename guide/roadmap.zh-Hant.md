# 發展藍圖

!!! warning "規劃中，尚未實作"
    本頁所有內容都是**規劃中**的功能。名稱和介面約定仍可能改變；除非另有說明，
    這裡的東西目前都還無法匯入。

目前穩定的部分：`histo.open_slide` / `Slide`、`histo.StainMatrix`、
`histo.stain`（估計、取樣、校準、QC）以及 `histo calibrate`。

## 流程層

`histo.Pipeline([...steps...], workdir)`，步驟位於 `histo.steps`：
TissueMask、ProposeRegions、Review、CalibrateStains、Deconvolve、Threshold、
Quantify、Vectorize、QC、Export。

- 步驟可逐切片執行，或對整個資料集執行一次。
- 每個步驟都會寫出檢查點清單（參數雜湊、輸入雜湊、版本），所以執行可以續跑，
  沒有變動的步驟會被略過。
- 流程可與 YAML 互相轉換：`histo run config.yaml [--step ...] [--slide ...]`。
- `run.json` 來源紀錄會記下通道順序、染色對照的雜湊值和所有版本。

## 向量化與匯出

- `histo.vector.vectorize`：把膠原蛋白遮罩轉成多邊形，以分塊方式處理、記憶體
  有上限；碰到圖塊邊界的片段會先與相鄰片段合併，**然後**才過濾小片段，因此
  結果不受圖塊大小影響。
- `histo.export.to_geojson`（QuPath detections）、`to_imagej_roi_zip`（Fiji）、
  `to_qupath_project`（影像 + 物件 + 校準後的染劑，使用相對路徑）。
- 把校準後的染色向量匯出到 QuPath 和 Fiji。

## 只透過 OME-Zarr 匯入 { #ome-zarr-only-ingestion }

[tanoa](https://github.com/Oxford-Zeiss-Centre-of-Excellence/Tanoa) 將成為唯一的
資料匯入途徑；舊版 CZI 讀取器會先標示為淘汰一個版本，然後移除；
`decon_seg_zarr` 將改用 `Slide`。

## 運算與 HPC（API 已保留）

名稱和介面約定已在設計文件
[Compute placement, GPU acceleration and distributed execution](https://github.com/Oxford-Zeiss-Centre-of-Excellence/pyHisto/blob/main/docs/design/compute-and-distribution.md)
（英文）中確定：

- 每個步驟都有 `histo.Resources(device=..., cpus=..., gpus=..., mem_gb=...)` 和
  `histo.Granularity.DATASET | SLIDE | TILE`；
- 執行器 `histo.exec.Local`、`histo.exec.Remote`、`histo.exec.Slurm`；
- `histo.stream.run_tiles`：讀取器 / 裝置 / 寫入器的工作池，搭配有上限的佇列；
- 融合式 GPU 核心（去卷積 → 閾值 → 圖塊計數），必須在經過測試的容許誤差內
  與 CPU 路徑一致。**染色估計沒有 GPU 路徑**（為了與 QuPath 完全一致）。

## 之後

測試用的 GitHub Actions CI、Review 步驟的檢視網頁應用程式（編輯
`regions.json`）、PyPI 版本（以 `pixi add --pypi pyhisto` 安裝），以及在一次
完整成功的流程執行之後，為估計器提供 Rust 後端。
