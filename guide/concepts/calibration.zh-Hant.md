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

## QuPath 如何估計兩個向量

**所用的影像、得到的染色向量，以及結果：**

<div class="ph-side ph-side--wide" markdown>
<div class="ph-side__img" markdown>

![教學用小鼠肺臟場景與 12 個編號取樣區域](../assets/img/figures/calibration_region_overlay.jpg)

</div>
<div class="ph-side__body" markdown>

![三張像素光密度散佈圖（紅對綠、紅對藍、綠對藍）；每個點以該像素本身的顏色繪製，校準後的 PSR 與 FG 向量以各自的染劑顏色從原點畫出](../assets/img/figures/stain_vectors_od_planes.jpg)

</div>
</div>

<p class="ph-caption" markdown>以 QuPath「Visual Stain Editor」的方式呈現染色向量：取自教學用小鼠肺臟 12 個取樣區域的
  10,000 個染色像素，畫在光密度空間中（每個點都是它經白色校正後的顏色），校準得到的 PSR 與 FG 向量
  以 QuPath 的染劑顏色從原點畫出。只含一種染劑的像素落在該向量的直線上；混合染色則填滿兩線之間的扇形區域。
  此圖由 `histo.stain.qc.vector_plots` 產生；`histo calibrate` 會把它寫成 `stain_vectors.png`。
  Images: Dafni Gyftaki-Venieri and Nan Yang, Nanchahal Group, Kennedy Institute of Rheumatology, University of Oxford.</p>

| 染劑 | | 校準後的 OD 向量 (R, G, B) | 參考 `psr-fg` | 與參考的夾角 | 變異 中位數 / p95 |
|---|:-:|---|---|:-:|:-:|
| **PSR** | <span style="display:inline-block;width:1.1em;height:1.1em;border-radius:3px;vertical-align:-.15em;background:#824980;border:1px solid #0003"></span> | `0.491, 0.715, 0.497` | `0.201, 0.853, 0.482` | 18.5° | 6.4° / 12.7° |
| **FG** | <span style="display:inline-block;width:1.1em;height:1.1em;border-radius:3px;vertical-align:-.15em;background:#11ceb2;border:1px solid #0003"></span> | `0.933, 0.192, 0.303` | `0.899, 0.250, 0.360` | 5.0° | 2.0° / 3.9° |
| **Residual** | <span style="display:inline-block;width:1.1em;height:1.1em;border-radius:3px;vertical-align:-.15em;background:#d18623;border:1px solid #0003"></span> | `0.182, 0.474, −0.861` | `0.226, 0.438, −0.870` | 3.3° | 2.8° / 7.2° |

背景 $I_0$ = (212, 214, 212)，在這張切片上量得；12 個區域全部使用。


請像在 QuPath 中一樣檢查這些散佈圖（見 QuPath 文件
[*Separating stains → Check scatterplots*](https://qupath.readthedocs.io/en/stable/docs/tutorials/separating_stains.html#check-scatterplots)）：每種染劑的直線應沿著它自己那團像素的邊緣延伸。

<figure markdown="span">
  ![以這些向量分離的一個取樣區域：RGB、PSR、FG 與 Residual 面板](../assets/img/figures/calibration_result_strip.jpg)
  <figcaption markdown>結果：以校準後的向量對一個取樣區域做去卷積——RGB | PSR | FG | Residual
  （Residual 幾乎是空白，代表兩個向量足以解釋影像的顏色）。色塊採用 QuPath 的染劑顏色。
  Images: Dafni Gyftaki-Venieri and Nan Yang, Nanchahal Group, Kennedy Institute of Rheumatology, University of Oxford.</figcaption>
</figure>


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
  ![同一個肝臟影像塊的三個面板（肝細胞周圍有細膠原纖維、幾乎沒有空白玻片）：PSR 染色影像塊、以藍色輪廓疊在上面的專家膠原蛋白標註，以及 pyHisto 分離出的 PSR 通道](../assets/img/figures/cocomasld_psr_expert_mask.jpg)
  <figcaption markdown>一個空白玻片很少的公開 PSR 染色肝臟影像塊 (a)、其專家
  膠原蛋白標註（b，藍色輪廓），以及用 pyHisto 估計的向量得到的 PSR 通道 (c)。
  由於影像塊中的玻片太少、無法量測它自己的白色，$I_0$ 採用資料集的玻片顏色
  （由 12 個影像塊量測）。對 (c) 套用簡單的 Otsu 閾值，與 (b) 的 Dice 為 0.75
  （12 個影像塊：平均 0.69，範圍 0.15–0.89）。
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
   互不重疊、絕不碰到無資料區域，且每個方框的組織比例至少為
   `min_tissue_frac`（預設 80 %）。每張切片的方框不受同組中其他切片影響。
   有兩種策略：
    - **依染色引導**（`strategy="stain"`，`histo calibrate` 的預設）：以
      染色方法的參考向量（單純的 OD 反矩陣，使用該切片自己的 $I_0$）把切片
      的一個粗略層級分離成染劑 1（$c_1$）和染劑 2（$c_2$）的含量圖。每個
      候選方框的分數為 $\min(\bar c_1, \bar c_2) \times f_{12}$，其中
      $\bar c$ 是方框內的平均含量，$f_{12}$ 是同時含有兩種染劑的像素比例：
      **兩種**染劑都豐富且混合的方框分數最高。對 PSR + FG 而言，就是膠原
      密集且也帶有 Fast Green 的區域。只有一種染劑的方框無法定義兩個向量
      （步驟 3），一半落在單一染劑組織上的方框會讓估計偏移，所以兩者的分數
      都低。這個規則對兩種染劑是對稱的，因此估計器能看到兩種染劑的極端值。
      低於 0.05 的含量（雜訊）以及近乎全黑的像素（$\lVert \mathrm{OD} \rVert > 1$，
      例如皺摺；估計器也會忽略它們，而單純的反矩陣會給它們最高的含量）視為
      沒有染劑。取分數最高的方框，並分散於整個組織：先相隔約 $1/n$ 組織面積
      邊長的一半，再相隔一個方框寬（兩者都只考慮分數至少為最高分一半的方框），
      最後只要求不重疊。結果是確定的，不使用 seed。QC 報告會顯示染劑 1 的含量圖與方框
      （`stain_density_<slide>.png`）。
    - **隨機**（`strategy="random"`，Python 的預設；CLI
      `--sampling random`）：分散於整個組織的分層隨機方框；相同的 `seed`
      會得到相同的方框。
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

### 「白色」本身不是一種顏色

白光是所有可見波長的混合。相機感測器只有在各通道已針對該光源校正平衡時，
才會把它記錄成紅、綠、藍三值相等：這種校正就是**白平衡**。在明視野中，「白色」
是穿過乾淨玻片、封片劑和蓋玻片的光，再由掃描器以它自己的燈源光譜、濾鏡、
感測器和白平衡設定記錄下來。因此空白玻片通常不是 `(255, 255, 255)`，而是帶點
色調的灰色，而且會因掃描器、燈源、切片甚至日期而不同：世上有許多**不同的白色**。

<figure markdown="span">
  ![七個實際量測的空白玻片顏色色塊，每個旁邊有一條純白色條：四個肝臟 PSR 影像塊是偏粉紅的灰色（約 230, 220, 220）；三色染色腎臟掃描與小鼠肺臟教學切片是約 210 的中性灰；一張 H&E 掃描為 246, 243, 243](../assets/img/figures/wb_different_whites.jpg)
  <figcaption markdown>不同的白色：真實掃描中量測到的空白玻片顏色（各通道眾數，
  與 pyHisto 量測 $I_0$ 的方式相同），每個旁邊都有一條純 `(255, 255, 255)` 色條。
  肝臟 PSR 影像塊：Decoding Fibrosis / CoCoMASLD tiles — Wojciechowska M., Zenodo,
  [doi:10.5281/zenodo.20929332](https://doi.org/10.5281/zenodo.20929332),
  [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。腎臟三色染色：
  OpenSlide test data, Zeiss-5, Venklab, Pathology, UTHSCSA（CC0）。H&E：OpenSlide
  test data, Aperio CMU-1-Small-Region（CC0）。小鼠肺臟：影像：Dafni
  Gyftaki-Venieri 與 Nan Yang，Nanchahal 研究組，牛津大學 Kennedy 風濕病研究所。</figcaption>
</figure>

### 為什麼 OD 需要正確的白色

OD 是**相對於那個白色**、逐通道定義的：

$$
\mathrm{OD}_c = -\log_{10}\frac{I_c}{I_{0,c}}
$$

因此空白玻片（$I_c = I_{0,c}$）的 OD 為 0，只有染劑會讓它增加。若用了錯誤的
白色 $I'_{0,c}$（例如玻片是 212 卻用 255），每個像素的 OD 在各通道都會平移
同一個常數，

$$
\mathrm{OD}'_c = \mathrm{OD}_c + \log_{10}\frac{I'_{0,c}}{I_{0,c}},
$$

玻片本身也會得到非零的 OD（$\log_{10}(255/212) \approx 0.08$）。當各通道的
平移量不同，也就是玻片帶有色調時，這個平移本身就指向一個顏色方向：量測到的
染色向量會傾斜，各染劑的含量隨之改變，膠原蛋白百分比也跟著變。

逐通道的 $I_0$ 同時也就是**白平衡校正**：把每個通道除以 $I_{0,c}$，量測到的
玻片就會對應到 $(1, 1, 1)$，不論掃描器的白色是什麼。因此直接從切片本身量測
$I_0$，可以讓白色不同的掃描彼此可比。

<figure markdown="span">
  ![同一個肝臟影像塊在六種模擬白平衡下的格狀圖；每欄下方依序是量測到的玻片顏色、以 I0 = 255 計算的 PSR 通道（隨白平衡改變），以及以 I0 = 量測玻片計算的 PSR 通道（六欄看起來都一樣）](../assets/img/figures/wb_same_tile.jpg)
  <figcaption markdown>同一個 PSR 影像塊在模擬白平衡誤差下的樣子（先以其玻片
  正規化，再乘上各通道增益，例如「strongly off」為 $\times(1.0,\,0.75,\,0.55)$）。
  第 2 列：量測到的玻片顏色，旁邊是純白色條。第 3 列：以 $I_0 = 255$ 得到的
  PSR 通道：色調在玻片上變成了 PSR，或是抹去了真實的 PSR，膠原蛋白百分比隨之
  改變。第 4 列：以 $I_0$ = 量測玻片時，六張 PSR 圖都與中性的那張一致。全程使用
  相同的染色向量與相同的多層 Otsu 閾值（4 類、第 1 類，逐影像計算）；百分比
  以組織面積計。影像：Decoding Fibrosis / CoCoMASLD tiles — Wojciechowska M.,
  Zenodo, [doi:10.5281/zenodo.20929332](https://doi.org/10.5281/zenodo.20929332),
  [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)（面板為衍生）。</figcaption>
</figure>

<figure markdown="span">
  ![含資料點的盒鬚圖：五種模擬白平衡下，膠原蛋白百分比相對於中性影像的變化。以 I0 = 255 時，cool 與 green 分別下降約 15 與 9 個百分點；以 I0 = 量測玻片時，所有條件都在 0 附近約半個百分點以內](../assets/img/figures/wb_effect_boxplot.jpg)
  <figcaption markdown>12 個公開 PSR 肝臟影像塊在各種模擬白平衡下，膠原蛋白
  百分比（組織面積的百分點）相對於中性影像的變化：$I_0 = 255$（橘色）與
  $I_0$ = 量測玻片（藍色）。中位數，$I_0 = 255$ 對量測值：warm +0.3 對 +0.2、
  cool −15.1 對 +0.2、green −8.7 對 +0.2、dim +0.3 對 0.0、strong −0.4 對 −0.4。
  使用量測玻片時，每種條件都在 1 個百分點以內。使用 255 時，逐影像的 Otsu
  閾值吸收了部分平移（warm、dim、strong），儘管 PSR 圖明顯錯誤；其他的
  （cool、green）則沒有被吸收。全程使用相同的染劑與流程。影像：Decoding
  Fibrosis / CoCoMASLD tiles — Wojciechowska M., Zenodo,
  [doi:10.5281/zenodo.20929332](https://doi.org/10.5281/zenodo.20929332),
  [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。</figcaption>
</figure>

### pyHisto 如何量測 { #how-pyhisto-measures-it }

QuPath 的 GUI 取平滑影像各通道的**眾數**，這需要裁切區域內有一大片空白玻片。
pyHisto 則改為**逐切片**量測 $I_0$（`histo.stain.regions.slide_background`），
而且只用切片的**玻片像素**：

- **玻片候選像素**：不是無資料、沒有過曝（三個通道都是 255：真實值未知）、
  接近中性（最暗通道 ≥ 0.8 × 最亮通道；染色組織是有顏色的），且**三個通道
  都夠亮**（最暗通道 ≥ 它在整張影像中第 99 百分位數的 0.9 倍，且 ≥ 128）。
- $I_0$ 是這些候選像素各通道的**眾數**（同票時取較亮的值，與 QuPath 相同）。
  在教學用的切片中它是 `(212, 214, 212)`，明顯比 255 暗。
- 需要**絕對最低數量**的玻片像素（`min_glass_px`，預設 50,000；CLI
  `--min-glass-px`）。pyHisto 從一個粗略的金字塔層級（長邊約 1024 px）開始；
  若不足，就逐步讀取**更精細的層級**（整個層級，分條讀取；記憶體用量有上限）。
  若連 level 0 都不足，校準會停止並以錯誤訊息指出是哪張切片；請為它傳入
  `background=` / `--background R G B`。**不會**改用其他切片的玻片。
- **合理性檢查**：量測到的 $I_0$ 若有任一通道低於 100，或低於最亮通道的
  0.6 倍，會被拒絕，錯誤訊息會列出量測值。

為什麼只用亮像素：*所有*像素的眾數只有在玻片是最常見的顏色時才等於玻片顏色。
在一張幾乎全是組織的切片上，少數紅色通道為 0 的極暗 Fast Green 像素成了最常見
的紅色值，舊規則因此得到 $I_0$ = (0, 212, 210)，該切片的每個區域都失敗。
亮像素規則在那張切片上得到 (210, 212, 210)。

- 每個區域都以**它自己所屬切片**的背景估計，因此照明略有差異的切片也能正確
  處理。
- `calibrate(..., background=(R, G, B))`（CLI：`--background R G B`）會對所有
  切片強制使用同一個白色基準。
- 每張切片的值存放在 `calibration.json`（`params.background_per_slide`；
  所用層級在 `params.background_level`，玻片像素數在
  `params.background_glass_px`），QC 繪圖時也會沿用。

!!! warning "下游請使用相同的 I₀"
    之後的去卷積必須使用與校準一致的背景。以 $I_0 = 212$ 量測、卻以
    $I_0 = 255$ 套用的向量，實際上已經不是同一組向量。

請見 [`pyHisto.stain` API](../reference/api/stain.md)。
