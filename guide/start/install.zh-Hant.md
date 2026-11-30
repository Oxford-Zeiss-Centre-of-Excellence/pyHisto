# 安裝

pyHisto 的安裝、執行和開發一律使用 **[pixi](https://pixi.sh)**。
Pixi 會依照每個專案的 `pixi.toml` 和 `pixi.lock` 建立一個可重現的環境，
所以每個人拿到的套件都一模一樣。

pixi 只需安裝一次（Windows 和 macOS 請見 [pixi.sh](https://pixi.sh)）：

```bash
curl -fsSL https://pixi.sh/install.sh | bash
```

## 方式一：在 pyHisto 儲存庫裡工作

想試用 pyHisto、跟著教學操作或參與開發時，用這個方式。

```bash
git clone https://github.com/Oxford-Zeiss-Centre-of-Excellence/pyHisto
cd pyHisto
pixi install            # builds the environment, pyHisto itself is editable
pixi run histo --help   # the command-line tool
pixi run test           # the test suite
```

之後每個指令都以 `pixi run <command>` 執行，或用 `pixi shell` 進入環境裡的
shell。

!!! note "私有儲存庫"
    pyHisto 目前是 Oxford-Zeiss Centre of Excellence 的私有儲存庫：
    clone 時需要一個有存取權限的 GitHub 帳號。

## 方式二：在你自己的 pixi 專案中使用 pyHisto

你的分析專案有自己的 `pixi.toml`；把 pyHisto 加進去當作相依套件。

=== "在 PyPI 發布之後"

    ```bash
    pixi add --pypi pyhisto
    ```

    PyPI 版本還在規劃中；在那之前請用其他分頁的方式。

=== "Git 相依套件"

    在你的 `pixi.toml` 中：

    ```toml
    [pypi-dependencies]
    pyhisto = { git = "ssh://git@github.com/Oxford-Zeiss-Centre-of-Excellence/pyHisto.git", branch = "main" }
    ```

=== "本機原始碼（可編輯）"

    若要同時開發 pyHisto 和你的專案，例如把 pyHisto 當作 git 子模組放在
    `dependency/pyHisto`：

    ```toml
    [pypi-dependencies]
    pyhisto = { path = "dependency/pyHisto", editable = true }
    ```

    修改 pyHisto 原始碼後不必重新安裝就會生效。

接著在你的專案中執行 `pixi install`。

!!! warning "histomicstk 需要額外的 wheel"
    pyHisto 相依於 `histomicstk`（舊版去卷積程式碼使用），而它的 GDAL/mapnik
    相依套件來自 large_image 的 wheel 索引。請在你專案的 `pixi.toml` 中加入
    一次，寫法和 pyHisto 自己的 `pixi.toml` 完全相同：

    ```toml
    [pypi-options]
    index-url = "https://pypi.org/simple"
    find-links = [{ url = "https://girder.github.io/large_image_wheels" }]
    ```

## 確認安裝成功

```bash
pixi run python -c "import pyHisto as histo; print(histo.__version__, histo.stain.available_methods())"
```

```text
1.0.0 ['numpy']
```

`available_methods()` 列出目前可用的染色估計器。`numpy` 一定在；
`qupath` 只有在找到 QuPath 安裝時才會出現
（請見[以 QuPath 作為參考](../howto/qupath-reference.md)）。

## 你還需要

- **[tanoa](https://github.com/Oxford-Zeiss-Centre-of-Excellence/Tanoa)**，用來把
  CZI 檔轉換成 OME-Zarr（Oxford-Zeiss Centre of Excellence 的另一個工具，
  有自己的 pixi 環境）。pyHisto 只讀取 OME-Zarr。
- 選用：**QuPath 0.7.0**，只作為比對用的參考。

!!! note "tanoa 目前不公開"
    tanoa 的儲存庫目前為私有；如需存取權限，請洽 Oxford-Zeiss Centre of
    Excellence。

匯入 `pyHisto` 很輕量：只會載入 NumPy。較重的舊版模組
（`pyHisto.io`、`pyHisto.decon` 等）只在你用到時才會匯入。

[下一步：第一次校準 :material-arrow-right:](first-calibration.md){ .md-button }
