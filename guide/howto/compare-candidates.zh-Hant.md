# 當染色估計不夠用時：比較候選矩陣

校準會告訴你染色向量在各區域之間變動多少（即[染色變異](../concepts/variance.md)）。
變異小代表估計**穩定**：每個區域給出的答案都差不多。但這並不代表答案**正確**。
如果每個區域都有同樣的問題，它們會一致地得到同一組有偏差的向量。

本頁說明這種情況何時發生、如何建立幾組替代的染色矩陣（**候選矩陣**）、如何用數值
與圖片比較它們，以及如何記錄你選定的那一組。

## 穩定不等於沒有偏差

pyHisto 重現的 QuPath 估計器，會在光密度（OD）空間中觀察像素，並取點雲邊緣的
兩個方向（點雲主平面上角度的第 1 與第 99 百分位數）。當切片上有**單獨只含一種染劑**
的像素時（例如純膠原蛋白與純對比染色），點雲是一個寬楔形，每種染劑各占一邊，
這個方法就很有效。

當沒有這樣的像素時，兩個邊緣都是混合色。典型的例子是過度染色、某種染劑把整片組織
都染上色的切片：每個像素都同時含有兩種染劑，點雲是**一個窄扇形**，估計器回傳的
兩個向量都落在扇形**內部**，彼此只差幾度。每個區域看起來都一樣，所以變異很小，但：

- 兩個向量幾乎平行，分離時會放大通道之間的微小差異（雜訊、染色變化）；
- 密度最高的染劑 1 物質（例如最深的膠原蛋白）位於扇形中間，被拆分到兩個通道。

重新抽樣區域無法揭露這一點，因為每個區域的偏差都相同。**在同一批像素上比較不同的
矩陣**才能看出來。

!!! tip "沒有對比染色的天狼星紅"
    只有 PSR 的切片是單一扇形最常見的情況。原因與檢查重點請見
    [沒有對比染色的 PSR 去卷積](../imaging/psr-only.md)。

## 1. 產生候選矩陣

以下步驟對每一種[染色方法](../imaging/staining-protocols.md)都相同；把 `protocol`
設為你的染色方法即可。[沒有對比染色的 PSR 去卷積](../imaging/psr-only.md)是一個完整的
實例。

=== "命令列"

    在校準時加上 `--candidates`：

    ```bash
    PROTOCOL=psr-fg   # 任一名稱，見：pixi run histo calibrate --list-protocols
    pixi run histo calibrate zarr/*.ome.zarr --protocol "$PROTOCOL" \
        --n-per-slide 12 --out qc/calibration --candidates
    ```

    以下所有內容都會寫入 `qc/calibration/candidates/`，並在 `report.html`
    加上 **Candidates** 一節。

=== "Python"

    ```python
    import pyHisto as histo
    from pyHisto.stain import qc

    protocol = "psr-fg"   # histo.stain.protocols() 中的任一名稱
    cal = histo.stain.calibrate(slides, regions, reference=histo.stain.reference(protocol))
    px = qc.calibration_pixels(slides, cal, max_per_region=200_000)
    bg = cal.params["background_pooled"]          # 或每個像素一個背景
    cands = histo.stain.candidates(cal, pixels=px, background=bg)
    for name, sm in cands.items():
        print(name, histo.stain.separation(sm, px, bg))

    # 或全部一起寫在一般報告旁邊：
    qc.report(cal, slides, "qc/calibration", candidates=True)
    ```

### 候選的命名方式

每個候選名稱的格式為 `<染劑 1 的來源>-<染劑 2 的來源>`，染劑 1 與染劑 2 是你的染色
方法中的兩種染劑，依其順序。來源有：

| 來源 | 向量 |
|---|---|
| `est` | 由校準估計出的向量 |
| `ref` | 染色方法的參考向量（`histo.stain.reference(protocol)`） |
| `mid50` | `est` 朝 `ref` 轉動 50 %（其他比例為 `midNN`） |
| `ext` | 由點雲的極端像素量測（見下文） |

`histo.stain.candidates` 依序回傳：

| 候選 | 染劑 1 | 染劑 2 |
|---|---|---|
| `est-est` | est | est |
| `ref-ref` | ref | ref |
| `est-ref` | est | ref |
| `ref-est` | ref | est |
| `est-mid50` | est | mid50 |
| `mid50-est` | mid50 | est |
| `ext-ref`、`ext-est`、`est-ext`、`ref-ext`、`ext-ext` | （僅在提供像素時） | |

「朝……轉動」是球面插值（`histo.stain.slerp`）：與估計向量的夾角隨比例線性增加；
`steps=(0.25, 0.5, 0.75)` 會產生 `mid25`、`mid50` 與 `mid75`。若提供像素，會以估計向量
為基底，從點雲的極端處量測兩個 `ext` 方向：

- **染劑 1 的 `ext`**：在染劑 1 占優勢（$c_1 > c_2$）的像素中，取最深的 5 %
  （$\lVert\mathrm{OD}\rVert$ 最大），以其方向的中位數為結果。
- **染劑 2 的 `ext`**：在兩種染劑所在的平面上量角度，取離染劑 1 最遠、朝向（並越過）
  染劑 2 的 2 % 像素，以其方向的中位數為結果。

你也可以用 `extra={"name": StainMatrix(...)}` 加入自己的矩陣。每個候選的 Residual
都是其兩種染劑的正規化外積；兩個向量相距不到 1° 的組合不會列出。候選的染色對照檔為
`candidates/stain_map_<name>.json`，例如 `stain_map_est-ref.json`。

## 2. 解讀分離數值

`histo.stain.separation(stains, pixels, background)` 只回傳數值。令 $V$ 為單位染色
向量組成的矩陣（各列為 $s_1, s_2, r$），濃度為 $c = \mathrm{OD}\,V^{-1}$：

| 數值 | 公式 | 描述的內容 |
|---|---|---|
| `angle_deg` | $\angle(s_1, s_2)$ | 兩種染劑相距多遠。 |
| `condition_number` | $\kappa(V) = \sigma_{\max}/\sigma_{\min}$ | 反轉時會把微小的 OD 差異放大多少；約為 $1/\sin\angle(s_1, s_2)$。 |
| `leakage` | $\operatorname{median}_{i \in D} \dfrac{c_{2,i}^+}{c_{1,i}^+ + c_{2,i}^+}$ | 最深的 5 % 像素 $D$ 中染劑 2 所占的比例（每個候選用的是同一批像素）。內建染色方法中染劑 1 是較濃的染劑，因此這代表最濃的染劑 1 物質有多少被歸給染劑 2。 |
| `residual_fraction` | $\overline{\lvert c_3\rvert} \,/\, \overline{\lvert c_1\rvert + \lvert c_2\rvert + \lvert c_3\rvert}$ | 兩種染劑都無法解釋的吸光度比例。 |
| `negative_fraction` | $c_1 < 0$ 或 $c_2 < 0$ 的像素比例 | 落在兩個向量所張楔形之外的像素。 |

其中 $x^+ = \max(x, 0)$；無資料像素，以及任一通道 OD 低於 0.05 的像素（玻片）不計入。
這些數值用來描述，不做決定。`leakage` 低的候選可能 `negative_fraction` 較高，
如何取捨取決於染劑與你接下來要量測的東西。

在一個合成的過度染色、只有 PSR 的例子上（六個影像塊，最深的纖維在綠色通道飽和），
其中幾個候選的結果如下：

| 候選 | 角度（°） | 條件數 | leakage | residual fraction | negative fraction |
|---|---|---|---|---|---|
| `est-est` | 11.5 | 9.93 | 1.00 | 0.021 | 0.088 |
| `est-mid50` | 29.4 | 3.81 | 0.45 | 0.021 | 0.008 |
| `est-ref` | 47.3 | 2.28 | 0.29 | 0.020 | 0.008 |
| `ref-ref` | 61.2 | 1.69 | 0.45 | 0.019 | 0.000 |

在 `est-est` 中兩個向量相距 11.5°，而最深的像素全都位於擬合出的染劑 2 向量之外
（leakage 1.00）：在這個例子中，最深的纖維會完全出現在染劑 2（苦味酸）通道。

<figure markdown="span">
  ![每個候選在各影像塊的 leakage，盒鬚圖加上資料點](../assets/img/figures/candidates_leakage_boxplot.jpg){ width="400" loading=lazy }
  <figcaption>每個候選在各影像塊的 leakage（點），合成資料
  （報告中的 <code>leakage_by_region.png</code>：每個已使用區域一個點）。</figcaption>
</figure>

各區域之間的分布若很窄，表示這些數值並非由單一區域主導。至於估計向量本身的穩定性，
`histo.stain.bootstrap(cal)` 會重新抽樣各區域的估計值（不再讀取切片），並回報重新
抽樣後的穩健球面中位數移動了多少（中位數、p95 與最大值，單位為度）。它只量測區域之間
的穩定性，無法顯示所有區域共有的偏差。

## 3. 查看向量圖

<figure markdown="span">
  ![同一批像素搭配 est-est 與 ref-ref 向量的染色向量圖](../assets/img/figures/candidates_vector_plots.jpg){ loading=lazy }
  <figcaption>同一批合成像素搭配兩個候選（<code>candidate_vectors.png</code>）。
  上：<code>est-est</code>，兩個向量都在扇形內。下：<code>ref-ref</code>，兩個向量都在扇形外。</figcaption>
</figure>

在每個平面上，觀察向量相對於點雲的位置：

- **在點雲內部**：同一群像素被切成兩半；向量兩側的像素會得到另一種染劑的負值。
- **沿著或位於邊緣之外（包住點雲）**：每個像素都是兩種染劑的正值混合。
- 點雲有一條與座標軸平行的**平坦邊緣**（此處在綠色 OD ≈ 0.6）表示該通道在最深的
  像素上已飽和；這些像素的方向會偏向其他通道。

## 4. 並排比較分離結果

<div class="ph-side ph-side--wide" markdown>
<div class="ph-side__img" markdown>

![過度染色、僅 PSR 的小鼠肺臟切片，標出兩個裁切位置](../assets/img/figures/candidates_real_overview.jpg)

</div>
<div class="ph-side__body" markdown>

=== "裁切影像 1"

    ![以 est-est、est-mid50 與 ref-ref 分離的裁切影像 1：RGB、PSR、BG 與染色向量圖](../assets/img/figures/candidates_real_crop1.jpg)

=== "裁切影像 2"

    ![以 est-est、est-mid50 與 ref-ref 分離的裁切影像 2：RGB、PSR、BG 與染色向量圖](../assets/img/figures/candidates_real_crop2.jpg)

</div>
</div>
<p class="ph-caption" markdown>在真實切片上的 `qc.compare_candidates()`（報告中的 <code>compare_&lt;NNN&gt;.png</code>，<code>NNN</code> = 區域索引）：左為裁切位置；右為每個裁切影像一個分頁，每個候選一列（RGB | 染劑 1 | 染劑 2 | 染色向量）。 影像：Nan Yang，Nanchahal 研究組，牛津大學 Kennedy 風濕病研究所。（Images: Nan Yang, Nanchahal Group, Kennedy Institute of Rheumatology, University of Oxford.）</p>

`qc.compare_candidates(crops, candidates, background)` 在同樣的裁切影像上，為每個
候選畫一列。報告會取最多四個含有最深物質的已使用區域，因為差異在那裡最明顯。沿著
各列追蹤同一個結構：由染劑 1 染色的結構應留在染劑 1 欄，由染劑 2 染色的則留在染劑 2 欄。

## 範例：過度染色、僅 PSR 的切片

九張過度染色、僅 PSR 的小鼠肺臟切片，27 個裁切影像（緻密、典型與邊緣組織），候選來自
`histo.stain.candidates(cal, protocol="psr")`（所有裁切影像的像素合併計算）：

| 候選 | 夾角（°） | 條件數 | leakage | 負值比例 |
|---|---|---|---|---|
| `est-est` | 17.8 | 6.39 | 0.52 | 0.056 |
| `ref-ref` | 61.2 | 1.69 | 0.19 | 0.014 |
| `est-ref` | 59.9 | 1.74 | 0.17 | 0.052 |
| `ref-est` | 19.9 | 5.70 | 0.54 | 0.010 |
| `est-mid50` | 38.8 | 2.84 | 0.24 | 0.052 |
| `mid50-est` | 18.6 | 6.10 | 0.51 | 0.027 |

<figure markdown="span">
  ![過度染色、僅 PSR 的小鼠肺臟上每個候選在各裁切影像的 leakage](../assets/img/figures/candidates_real_leakage_boxplot.jpg){ width="400" loading=lazy }
  <figcaption markdown>每個候選在各裁切影像的 leakage（點）。影像：Nan Yang，Nanchahal 研究組，牛津大學 Kennedy 風濕病研究所。（Images: Nan Yang, Nanchahal Group, Kennedy Institute of Rheumatology, University of Oxford.）</figcaption>
</figure>

染劑 2 為 `est` 的候選（`est-est`、`ref-est`、`mid50-est`），會把大約一半的最深像素留在
染劑 2；把染劑 2 換成 `ref` 後，每個裁切影像都降到 0.2 以下。在這批切片上，`ref-ref` 是
在檢視比較圖之後選定的（向量圖與
裁切影像見[沒有對比染色的 PSR 去卷積](../imaging/psr-only.md)）。

## 5. 選定一組並保留來源紀錄

```bash
pixi run histo select-stains qc/calibration/calibration.json ref-ref \
    --note "vectors enclose the OD cloud; darkest pixels stay in stain 1"
```

或在 Python 中使用
`histo.stain.select_stains("qc/calibration/calibration.json", "ref-ref", note="...")`。
這會：

- 把 `candidates/stain_map_ref-ref.json` 寫入 `calibration.json` 的 `stains`
  （以及旁邊的 `stain_map.json`），下游步驟不需修改即可使用；
- 把第一次的估計值保留在 `estimated_stains`（再次選擇也不會覆寫它）；
- 記錄 `params.selection`：

```json
"selection": {
  "name": "ref-ref",
  "from": "candidates",
  "note": "vectors enclose the OD cloud; darkest pixels stay in stain 1",
  "file": "candidates/stain_map_ref-ref.json"
}
```

其他內容（各區域估計值、變異、區域）都維持原樣，因此日後校準與選擇都能追溯。
`candidates/` 中的檔案請見[檔案格式](../reference/file-formats.md#candidates)。
