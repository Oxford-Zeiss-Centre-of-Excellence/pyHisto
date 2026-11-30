# 以 QuPath 作為參考後端

pyHisto 的預設估計器（`method="numpy"`）是 QuPath 0.7.0「Estimate stain
vectors」的移植版。若要與**真正的 QuPath** 比對，pyHisto 可以在相同的像素上
以無介面（headless）模式執行 QuPath（`method="qupath"`）。這是用來檢查的
參考，不是正式的處理路徑。

## 設定

1. 安裝 **QuPath 0.7.0**（Linux 的 tarball 內含自己的 Java）。
2. 讓 pyHisto 指向啟動程式：

    ```bash
    export PYHISTO_QUPATH=/opt/QuPath/bin/QuPath
    ```

    （或把 `QuPath` 放進你的 `PATH`）。

3. 檢查：

    ```bash
    pixi run python -c "import pyHisto as histo; print(histo.stain.available_methods())"
    ```

    ```text
    ['numpy', 'qupath']
    ```

這個後端會執行 pyHisto 儲存庫中的 `tools/qupath/estimate_stains.groovy`。若
pyHisto 安裝的位置沒有這個資料夾，請把 `PYHISTO_QUPATH_SCRIPT` 設為該腳本的
路徑。

## 使用

=== "命令列"

    ```bash
    pixi run histo calibrate slide.ome.zarr --method qupath --out qc/qupath
    ```

=== "Python"

    ```python
    sm = histo.stain.estimate(rgb, method="qupath", background=(212, 214, 212))
    cal = histo.stain.calibrate(slides, regions, method="qupath", reference=ref)
    ```

## 運作方式與限制

- 像素會寫入一個暫存的 8 位元 RGB PNG，再由 QuPath 對它執行
  `QuPath script -i pixels.png ...`；向量以 JSON 傳回。
- 只支援 QuPath 的「Auto」預設值（`min_stain=0.05`、`max_stain=1.0`、
  `ignore_percentage=1.0`）；其他值會引發錯誤。
- 固定背景必須是整數；若未指定，QuPath 使用眾數。
- QuPath 會把大於 4000 × 4000 像素的影像縮小取樣。
- 每次呼叫都要啟動一次 JVM：區域很多時會很慢。

## 實際執行 QuPath 的測試

需要 QuPath 的測試帶有 `requires_qupath` 標記，找不到 QuPath 時會**略過**。
黃金檔測試（儲存在 `tests/fixtures/stain/` 的 QuPath 結果）則一律執行。若也要
執行即時比對：

```bash
PYHISTO_QUPATH=/opt/QuPath/bin/QuPath pixi run test
```
