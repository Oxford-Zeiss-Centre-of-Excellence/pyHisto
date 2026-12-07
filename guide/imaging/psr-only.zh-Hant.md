# 沒有對比染色的 PSR 去卷積

沒有對比染色的天狼星紅（染色方法 `psr`）含有兩種染劑：與膠原蛋白結合、主要吸收
**綠光**的 **Sirius Red（天狼星紅）**，以及把整片組織染成黃色、主要吸收**藍光**的
**苦味酸**。本頁說明為什麼這類切片的染色向量需要多看一眼，以及如何檢查。

## 一個扇形，而不是兩團點雲

有對比染色（例如固綠）時，切片上的膠原蛋白大多是紅色、細胞質大多是綠色：在光密度
（OD）空間中它們形成兩團點雲，每個染色向量各沿著其中一團。

沒有對比染色時，只要有組織就有苦味酸，而每條膠原纖維又在其上疊加了天狼星紅。
每個像素都是混合色，因此像素形成**一個窄的紅色扇形**，沒有獨立的黃色點雲。
過度染色的切片尤其明顯。

估計器會把兩個向量放在點雲的邊緣。在單一扇形中，兩個邊緣都是混合色，因此兩個向量
都落在扇形**內部**，有時相距不到 20°，而且每個區域幾乎都一樣（[染色變異](../concepts/variance.md)很小）。

## 為什麼幾乎平行的向量分離效果差

分離兩種染劑，就是為各染劑量 $c$ 解 $\mathrm{OD} = c_1 s_1 + c_2 s_2 + c_3 r$。
當 $s_1$ 與 $s_2$ 很接近時，像素藍／綠平衡的微小變化，就會把大量的量從一種染劑
移到另一種；放大倍率大約是

$$
\frac{1}{\sin\angle(s_1, s_2)}, \qquad \text{e.g. } \frac{1}{\sin 18^\circ} \approx 3.2 .
$$

於是雜訊與正常的染色差異會在兩個通道之間擺盪。

## 最深纖維上的綠色飽和

8 位元影像的每個通道存成 0–255，在非常深的像素上，通道會停在掃描器所能給出的最暗值。
在最深的膠原蛋白上，**綠色**通道最先碰到這個下限，因為天狼星紅吸收最多的是綠光。
它的 OD 停止上升，藍色卻繼續上升，所以在向量圖中點雲的**綠色 OD 出現平頂**，
這些像素也因此偏向藍色。擬合在扇形內的苦味酸向量便會吸收一部分最深的膠原蛋白，
在苦味酸通道中呈現為深色纖維。

<figure markdown="span">
  ![合成的僅 PSR 像素，搭配擬合向量與參考向量](../assets/img/figures/candidates_vector_plots.jpg){ loading=lazy }
  <figcaption>合成的過度染色、僅 PSR 像素（綠色在 OD ≈ 0.6 飽和）。
  上：<code>est-est</code>，擬合在扇形內的向量。下：<code>ref-ref</code>，染色方法的參考向量，包住點雲。</figcaption>
</figure>

在真實的過度染色切片上也能看到相同的模式：只有一個扇形、綠色 OD 在約 0.85 處出現平頂，
而擬合出的兩個向量只相距 17.8°。

<figure markdown="span">
  ![過度染色、僅 PSR 的小鼠肺臟：OD 散佈圖搭配校準向量與參考向量](../assets/img/figures/candidates_real_vector_plots.jpg){ loading=lazy }
  <figcaption markdown>過度染色、僅 PSR 的小鼠肺臟，像素取自 9 張切片的 27 個裁切影像。上：`est-est`（校準向量），位於扇形內。下：`ref-ref`（染色方法的參考向量），包住扇形。影像：Nan Yang，Nanchahal 研究組，牛津大學 Kennedy 風濕病研究所。（Images: Nan Yang, Nanchahal Group, Kennedy Institute of Rheumatology, University of Oxford.）</figcaption>
</figure>

## 染色方法的參考向量的作用

`histo.stain.reference("psr")` 使用 PSR (0.201, 0.853, 0.482)，並把苦味酸設為理想黃色
(0, 0, 1)，也就是只吸收藍光。由於苦味酸向量沒有紅色或綠色分量，PSR 的量只由紅色與
綠色 OD 決定（主要是綠色），只有超出 PSR 所能解釋的藍色吸光度才歸給苦味酸，也就是
肌肉與細胞質的黃色色調。兩個向量**包住**點雲，而不是穿過它，彼此相距約 61°。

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
<p class="ph-caption" markdown>左：切片與兩個裁切位置（1：呼吸道周圍的緻密膠原蛋白，2：肺泡組織）。右：每個裁切影像搭配三個候選；每一列依序為 RGB | PSR | BG（苦味酸）| 染色向量。使用 `est-est` 時，最深的纖維出現在 BG 欄；使用 `ref-ref` 時則留在 PSR，BG 只保留橘色的組織（肌肉、上皮）。 影像：Nan Yang，Nanchahal 研究組，牛津大學 Kennedy 風濕病研究所。（Images: Nan Yang, Nanchahal Group, Kennedy Institute of Rheumatology, University of Oxford.）</p>

## 如何檢查你的切片

1. 以 `--protocol psr --candidates` 執行校準（[做法](../howto/compare-candidates.md)）。
2. 在 `candidates/candidate_vectors.png` 中，找綠色 OD 的平頂（飽和），並看向量是在
   點雲內部還是包住點雲。
3. 比較 `candidates/candidates.json` 與報告中的分離數值：角度、條件數，以及最深像素的
   leakage。
4. 查看 `compare_*.png` 比較表：深色纖維應留在 PSR 欄。
5. 記錄你的選擇，例如 `histo select-stains calibration.json ref-ref`；第一次的估計值與選擇都會保存在
   `calibration.json`。
