# 染色向量與校準

## 用淺白的話說

光穿過染色切片時會被吸收。每種染劑以自己的**比例**吸收紅、綠、藍光：
例如天狼星紅（PSR）主要吸收綠光和藍光，固綠（FG）主要吸收紅光。（本頁以
PSR + FG 為例；其他染色的做法相同，見[染色方法](../imaging/staining-protocols.md)。）在稱為
**光密度（OD）**的對數尺度上，吸收量可以直接相加：

$$
\mathrm{OD}_c = -\log_{10}\frac{I_c}{I_{0,c}}, \qquad c \in \{R, G, B\}
$$

其中 $I_c$ 是像素在通道 $c$ 的值，$I_{0,c}$ 是空白玻片的值，也就是
**背景**或白色基準。（程式碼中 $I_c$ 最小限制為 1；比背景還亮的像素會得到
負的 OD，這時設為 0。）

**染色向量**是一種純染劑在這個 3 維 OD 空間中的方向，正規化為長度 1。於是
每個像素的 OD 都（大致）等於「一些 PSR + 一些 FG」，而**色彩去卷積**就是
解出這兩個含量。第三個向量 **Residual** 與前兩者垂直，收集它們無法解釋的
部分。若把一個像素的 OD 寫成列向量 $\mathbf{OD}$、含量寫成列向量
$\mathbf{C}$，並以三個染色向量作為矩陣 $V$ 的各列：

$$
\mathbf{OD} = \mathbf{C}\,V \quad\Longrightarrow\quad \mathbf{C} = \mathbf{OD}\,V^{-1}
$$

向量錯了，求解器照樣會回傳含量，只是數字是錯的：一部分 FG 被算成 PSR（或
反過來），膠原蛋白百分比也就跟著偏移。

<figure markdown="span">
  ![同一張小鼠脂肪切片的六個面板：RGB 掃描、色彩去卷積後的 PSR、第二通道（非膠原蛋白）和 Residual 通道、膠原蛋白分割，以及分塊的膠原蛋白密度圖](../assets/img/figures/gwat_psr_deconvolution.jpg)
  <figcaption markdown>一張 PSR 染色（未使用 Fast Green 對比染色；染色方法 `psr`）小鼠性腺白色脂肪組織（gWAT）切片的色彩去卷積：
  (a) RGB 掃描；(b) PSR、(c) 第二通道（非膠原蛋白組織與背景，主要為苦味酸的黃色）、(d) Residual 的含量（越暗表示染劑越多）；
  (e) 由 PSR 通道得到的膠原蛋白分割；(f) 每個區塊的膠原蛋白百分比。
  影像：Klara Piletic，Simon 研究組，牛津大學 Kennedy 風濕病研究所；Zeiss Axioscan。</figcaption>
</figure>

## QuPath 如何估計兩個向量

pyHisto 使用 QuPath 本身的演算法（「Estimate stain vectors」，QuPath 0.7.0），
移植到 NumPy，並與真正的 QuPath 比對過：

1. 以背景 $I_0$ 把像素轉換成 OD。
2. 只保留有染色的像素：每個通道 $\mathrm{OD}_c \ge 0.05$，且 OD 長度
   $\lVert\mathbf{OD}\rVert \le 1.0$。
3. 找出這些像素在 OD 空間中所在的平面：其 OD 共變異數（母體共變異數）兩個
   最大特徵值所對應的特徵向量 $\mathbf{e}_1, \mathbf{e}_2$。
4. 在這個平面內量測每個像素的角度

    $$
    \varphi = \operatorname{atan2}\!\left(\mathbf{OD}\cdot\mathbf{e}_1,\; \mathbf{OD}\cdot\mathbf{e}_2\right)
    $$

    並依 $\varphi$ 排序這 $n$ 個像素。令 $\alpha = 1\,\% = 0.01$（忽略的
    百分比），取排序後位於以下位置的像素

    $$
    i_1 = \max\!\big(0,\ \lfloor \alpha n + 0.5 \rfloor\big), \qquad
    i_2 = \min\!\big(n - 1,\ \lfloor (1 - \alpha)\, n + 0.5 \rfloor\big)
    $$

    （位置從 0 起算）。它們的 OD 向量正規化為長度 1 後，就是兩個染色向量
    $\mathbf{s}_1, \mathbf{s}_2$。
5. 依照**參考**，也就是你選的[染色方法](../imaging/staining-protocols.md)（預設為
   `psr-fg`：大致的 PSR/FG 方向），替它們命名和排序：參考只決定哪個是哪個。
6. Residual = 兩者外積再正規化：
   $\mathbf{r} = \dfrac{\mathbf{s}_1 \times \mathbf{s}_2}{\lVert \mathbf{s}_1 \times \mathbf{s}_2 \rVert}$。

!!! info "與 QuPath 完全一致"
    在黃金測試影像上（合成影像和公開 PSR 影像塊；`tests/test_stain_golden.py`），
    NumPy 移植版與真正的 QuPath 每個向量相差在 **1°** 以內，連 QuPath 自己的
    特徵分解和捨入方式都一致。開啟 QuPath GUI 的平滑處理時，容許誤差為 3°。
    染色估計刻意只在 CPU 上執行，以維持這種一致性。

公開的測試影像塊還附有**專家標註的膠原蛋白遮罩**，所以測試不只檢查角度：
在影像塊上估計向量、去卷積之後，PSR 通道必須與專家標為膠原蛋白的區域
相符。

<figure markdown="span">
  ![同一個肝臟影像塊的三個面板：PSR 染色影像塊、疊在上面的藍色專家膠原蛋白遮罩，以及 pyHisto 分離出的 PSR 通道](../assets/img/figures/cocomasld_psr_expert_mask.jpg)
  <figcaption markdown>一個公開的 PSR 染色肝臟影像塊 (a)、其專家膠原蛋白標註
  (b，藍色)，以及用 pyHisto 估計的向量得到的 PSR 通道 (c)。對 (c) 套用簡單的
  Otsu 閾值，與 (b) 的 Dice 為 0.78。
  Decoding Fibrosis / CoCoMASLD tiles — Wojciechowska M., Zenodo, [doi:10.5281/zenodo.20929332](https://doi.org/10.5281/zenodo.20929332), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).</figcaption>
</figure>

## 為什麼一個區域不夠

步驟 4 假設像素中**同時**含有兩種染劑。只有 PSR（或只有 FG）的區域落在一條
線上，而不是一個平面上，「第二個」向量就只是雜訊。在一次已知真實向量的合成
測試中，真正的 QuPath 在只有 PSR 的象限上估出的固綠向量，與真值相差
**49°**（PSR 則維持在 0.6° 以內）。

所以 pyHisto 在**多張切片上取樣多個區域**：

```mermaid
flowchart LR
    S1["切片 1"] --> R1["區域<br/>#0 … #11"]
    S2["切片 2"] --> R2["區域<br/>#12 … #23"]
    R1 --> E["逐區域估計<br/>（QuPath 演算法）"]
    R2 --> E
    E --> X{"兩種染劑<br/>都有？"}
    X -- "否：單一染劑<br/>或失敗" --> N["未使用<br/>（會列出）"]
    X -- 是 --> M["穩健球面中位數<br/>（逐染劑）"]
    M --> V["染色向量<br/>+ 變異"]
```

1. **取樣**（`propose_regions`）：在每張切片的組織內放置固定大小的方框，
   分散於整個組織（分層取樣）、互不重疊、絕不碰到無資料區域，且每個方框的
   組織比例至少為 `min_tissue_frac`（預設 80 %）。相同的 `seed` 會得到相同的
   方框；每張切片的方框不受同組中其他切片影響。
2. **逐區域估計**：對每個方框分別執行 QuPath 的演算法。
3. **單一染劑檢查**：若一個方框的 OD 像素（依上面步驟 2 篩選）幾乎落在一條
   線上，該方框就**不使用**（`"single-stain"`）。設
   $\lambda_1 \ge \lambda_2 \ge \lambda_3$ 為其 OD 共變異數的特徵值，條件就是
   $\lambda_2 / \lambda_1 < 0.02$（`min_eigen_ratio`）。估計器失敗的方框也不
   使用（`"failed"`）。這是區域被捨棄的唯一原因：一種染劑量不出兩個向量。
4. **穩健球面中位數**：分別對兩種染劑，取各區域向量在單位球面上的「中間」
   方向（Weiszfeld 演算法，Fletcher et al. 2009）。它不像平均值那樣會被少數
   異常區域拉偏（最多可容忍一半的區域異常）。Residual 再以外積重新計算。
5. **變異**：每個使用的區域的向量與中位數相差幾度：請見
   [染色變異](variance.md)。

??? info "球面中位數的確切算法"
    對某一種染劑，令 $\mathbf{v}_1, \dots, \mathbf{v}_k$ 為使用中區域的單位
    向量。先把它們的正負號對齊一個錨點 $\mathbf{a}$（該染劑的參考向量；若沒有
    參考，則用 $\sum_i \mathbf{v}_i \mathbf{v}_i^{\top}$ 的主軸，並調整方向使其
    分量和為正）：當 $\mathbf{v}_i \cdot \mathbf{a} < 0$ 時，
    $\mathbf{v}_i \leftarrow -\mathbf{v}_i$。起始值為正規化後的平均，
    $\mathbf{m} = \bar{\mathbf{v}} / \lVert \bar{\mathbf{v}} \rVert$。每一步
    Weiszfeld 迭代都在 $\mathbf{m}$ 的切平面上進行：

    $$
    d_i = \arccos(\mathbf{v}_i \cdot \mathbf{m}), \qquad
    \log_{\mathbf{m}}(\mathbf{v}_i) = d_i\,
    \frac{\mathbf{v}_i - (\mathbf{v}_i \cdot \mathbf{m})\,\mathbf{m}}
         {\lVert \mathbf{v}_i - (\mathbf{v}_i \cdot \mathbf{m})\,\mathbf{m} \rVert}
    $$

    $$
    \boldsymbol{\delta} = \frac{\sum_i \log_{\mathbf{m}}(\mathbf{v}_i) / d_i}{\sum_i 1 / d_i},
    \qquad
    \mathbf{m} \leftarrow \cos\lVert\boldsymbol{\delta}\rVert\,\mathbf{m}
      + \sin\lVert\boldsymbol{\delta}\rVert\,
        \frac{\boldsymbol{\delta}}{\lVert\boldsymbol{\delta}\rVert}
    $$

    （之後再把 $\mathbf{m}$ 正規化）。$d_i = 0$ 的區域，也就是恰好落在目前
    估計值上的區域，不納入加總。當 $\lVert\boldsymbol{\delta}\rVert < 10^{-13}$
    時停止迭代（最多 10 000 步）。

只有在**沒有任何**區域可用時，校準才會以錯誤中止。

??? question "為什麼不把所有像素合在一起估計一次？"
    試過了。混入只有 FG 的區域後，合併像素的估計大約**偏差 37°**：單一染劑的
    像素會扭曲那個平面。合併估計仍會計算，並作為**診斷資訊**顯示
    （`cal.pooled`，報告中的「pooled pixels」列），但絕不當作結果使用。

## 背景 $I_0$ { #the-background-i0 }

白色基準很重要：OD 以及向量都取決於它。QuPath 的 GUI 取平滑影像各通道的
**眾數**，這需要裁切區域內有一大片空白玻片。pyHisto 則改為**逐切片**量測：
從一個粗略的金字塔層級（長邊約 1024 px）取所有非無資料像素各通道的眾數
（同票時取較亮的值）。在以玻片為主的切片上，這就是玻片的顏色。在教學用的
切片中它是 `(212, 214, 212)`，明顯比 255 暗。

- 每個區域都以**它自己所屬切片**的背景估計，因此照明略有差異的切片也能正確
  處理。
- `calibrate(..., background=(R, G, B))`（CLI：`--background R G B`）會對所有
  切片強制使用同一個白色基準。
- 每張切片的值存放在 `calibration.json`（`params.background_per_slide`），
  QC 繪圖時也會沿用。

!!! warning "下游請使用相同的 I₀"
    之後的去卷積必須使用與校準一致的背景。以 $I_0 = 212$ 量測、卻以
    $I_0 = 255$ 套用的向量，實際上已經不是同一組向量。

請見 [`pyHisto.stain` API](../reference/api/stain.md)。
