# 命令列：`histo`

pyHisto 會安裝一個指令 `histo`（以 `pixi run histo ...` 執行）。

## `histo calibrate`

在每個 OME-Zarr store 的組織內取樣區域，逐區域估計染色向量（與 QuPath
相容），以穩健的方式彙整，並把 `calibration.json`、`stain_map.json`、PNG 圖檔
和 `report.html` 寫入 `--out`。

```text
usage: histo calibrate [-h] --out OUT [--n-per-slide N_PER_SLIDE]
                       [--size SIZE] [--level LEVEL] [--seed SEED]
                       [--sampling {stain,random}]
                       [--min-glass-px MIN_GLASS_PX] [--method METHOD]
                       [--min-tissue-frac MIN_TISSUE_FRAC]
                       [--protocol PROTOCOL] [--list-protocols]
                       [--reference REFERENCE] [--background R G B]
                       [--channel-order CHANNEL_ORDER] [--candidates]
                       [stores ...]
```

| 選項 | 預設值 | 意義 |
|---|---|---|
| `stores` | （必填，`--list-protocols` 除外） | 一個或多個 OME-Zarr store，例如 [tanoa](https://github.com/Oxford-Zeiss-Centre-of-Excellence/Tanoa) 的輸出。store 的資料夾名稱不可重複（它們會成為切片 ID）。 |
| `--out OUT` | （必填，`--list-protocols` 除外） | QC 輸出組的資料夾；不存在時會自動建立。 |
| `--n-per-slide N` | 10 | 每張切片的區域數。 |
| `--size PX` | 512 | 區域邊長，以 `--level` 的像素計。 |
| `--level L` | 0 | 區域所在的金字塔層級。 |
| `--seed S` | 0 | `--sampling random` 的種子；相同的種子，相同的區域。 |
| `--sampling S` | `stain` | `stain`：兩種染劑都豐富且混合的方框，依參考向量算出的粗略含量圖評分（結果確定）。`random`：組織內的分層隨機方框。[原理](../concepts/calibration.md)。 |
| `--min-glass-px N` | 50000 | 量測切片背景所需的最少玻片像素數；不足時會讀取更精細的金字塔層級，仍不足則以指出該切片的錯誤停止。 |
| `--method M` | `numpy` | 估計器後端：`numpy`，或在找到 QuPath 時用 `qupath`（[怎麼設定](../howto/qupath-reference.md)）。指定無法使用的方法時，會以代碼 2 結束並列出可用的方法。 |
| `--min-tissue-frac F` | 0.8 | 區域內組織的最低比例。 |
| `--protocol NAME` | `psr-fg` | 內建的[染色方法](../imaging/staining-protocols.md)，其參考用來替估計出的兩種染劑命名和排序：`psr-fg`、`psr`、`masson-trichrome`、`he`、`h-dab`、`azan-mallory`、`alcian-blue-h`（不分大小寫；`trichrome`、`h&e` 等別名也可以）。名稱不存在時，會以代碼 2 結束並列出可用的名稱。 |
| `--list-protocols` | | 列出所有染色方法（名稱、染劑、參考向量）後結束；不需要 `stores` 或 `--out`。 |
| `--reference FILE` | | 染色對照 JSON，其前兩個染劑用來替結果命名和排序；會**覆蓋** `--protocol`。用於沒有內建的染色（例如從 QuPath 匯出的對照檔）。 |
| `--background R G B` | 逐切片量測 | 所有切片共用的白色基準（$I_0$）；預設為每張切片明亮、未過曝的玻片像素的眾數（[原理](../concepts/calibration.md#how-pyhisto-measures-it)）。 |
| `--channel-order ORDER` | 由標籤決定 | 沒有 omero 通道標籤的 store 所儲存的通道順序（`RGB` 或 `BGR`）。 |
| `--candidates` | 關閉 | 另外寫出 `candidates/`：多組替代的染色矩陣及其分離數值、並排比較表與向量圖，並在 `report.html` 加上 *Candidates* 一節（[做法](../howto/compare-candidates.md)）。 |

它會印出染色向量、變異表和 `report.html` 的路徑，並以結束代碼 0 返回。發生
錯誤時（例如沒有可用的區域、切片 ID 重複、未知的通道順序）會以非零代碼結束。

校準參數，包括 `params.cli` 下的 CLI 引數、`params.seed` 和 `params.sampling`，都會存進
`calibration.json`。

## `histo select-stains`

把 `histo calibrate --candidates` 寫出的某個候選矩陣設為校準結果的染色矩陣，
同時保留原本的估計值（[做法](../howto/compare-candidates.md)）。

```text
usage: histo select-stains [-h] [--note NOTE] [--candidates-dir CANDIDATES_DIR]
                           [--out OUT]
                           calibration name
```

| 選項 | 預設值 | 意義 |
|---|---|---|
| `calibration` | （必填） | `histo calibrate` 寫出的 `calibration.json`。 |
| `name` | （必填） | 候選名稱 `<染劑 1 的來源>-<染劑 2 的來源>`，來源為 `est`（估計值）、`ref`（染色方法的參考向量）、`midNN`、`ext`（極端像素），例如 `ref-ref` 或 `est-mid50`；列於 `candidates/candidates.json`。未知的名稱會以代碼 2 結束，並列出可用的名稱。 |
| `--note TEXT` | 無 | 與選擇一起儲存的自由文字，例如選擇的理由。 |
| `--candidates-dir DIR` | `calibration` 旁的 `candidates/` | 存放 `stain_map_<name>.json` 檔案的資料夾。 |
| `--out FILE` | 原地覆寫 | 把更新後的校準寫到另一個檔案。 |

該候選會成為 `stains`（校準旁的 `stain_map.json` 也會重寫），第一次的估計值保留在
`estimated_stains`，`params.selection` 則記錄名稱、`"from": "candidates"`、
備註與染色對照檔。

!!! note "佔位用的子指令"
    `histo analyze`、`histo visualize` 和 `histo report` 是 pyHisto 1.0 就有的
    解析器項目，但只會印出一段訊息，目前什麼都不做。流程相關的指令還在
    [規劃中](../roadmap.md)。
