# 深度校正聚合的 Go/No-Go 測試：報告（2026-12-02）

> **更正（2026-12-03）：** 下面寫「NSCLC 沒有 fragment 檔」是錯的。GEO（GSE270148）有放 9 個腫瘤樣本的 fragments.tsv.gz（用到的 8 個共 31.5 GB）。本測試的 NSCLC 是用存放的 peak 矩陣做的，沒有用 fragment 檔。判定不受影響：拿掉 NSCLC，HCC 與 COAD 的型別也沒有一個 alpha 低於 0.9。

**判定：NO-GO。** 三條判準 (a)、(b)、(c) 都不成立。規則在看任何結果之前凍結於 `PLAN.md`（`PLAN_FROZEN` 記錄 hash）。
survey 和 26 組織 atlas 這次沒有讀取。

## 判準表

| 判準 | 門檻 | 結果 | 判定 |
|---|---|---|---|
| (a) 跨細胞 global alpha | 6 組中至少 4 組 alpha < 0.9 且 95% CI 上界 < 1.0 | 0/6（alpha 0.965–1.013） | FAIL |
| (b) 模擬，alpha_sim < 1 | 校正的 argmax 錯誤比 CP10K 低至少 20% | 0.3753 對 0.3763，低 0.3% | FAIL |
| (c) dev 真實資料 | 平均 abs(rho) 小於 CP10K，且 marker 數不低於 pooled CPM 的 98% | rho 0.362 對 0.495（過）；marker 55 對 59（需 57.8） | FAIL |

(a) 的「6 組」＝每個資料集合格型別中細胞數最多的 2 個。換定義結論不變：19 個合格型別全部 0 通過；每個資料集深度最高與最低的型別 0/6 通過。

## H1 的判定

H1（counts 隨深度次線性，alpha < 1，所以線性正規化會過度校正）**在 dev 資料上不成立**。

- 19 個合格型別的 global alpha 在 0.960–1.061，中位數 0.991。最接近門檻的是 0.960，離 0.9 很遠。
- 13 個型別的 CI 整個低於 1，效果小（最多低 4%）；5 個型別的 CI 整個高於 1（最高 COAD B 細胞 1.061）。兩種方向都存在，不像單一的次線性機制。
- 每基因 alpha 的中位數：COAD 0.987、HCC 0.988、NSCLC 0.996，各型別四分位距 0.08–0.31。依 accessibility 分三組：資料集層級的中位數相差 0.07 以內、方向不一致（HCC 低 1.04、高 0.97；COAD 0.98／1.00；NSCLC 1.00／1.00），單一型別最多差 0.27（HCC NK 細胞低 1.16、高 0.90）。
- 1b 抽 fragments：HCC、COAD 的 alpha 為 0.9956–0.9976，NSCLC 為 1.000。fragment 抽樣的計數本來應該線性，這 0.4% 的偏離來源未查出（NSCLC 用 peak 計數，沒有出現）。這一步是在跑之前就註明的：它測的是計數是否線性，不能檢驗 H1。

## 支持校正的結果（同樣列出）

- **模擬的 absolute truth 版本（型別總量不同）**：校正錯誤 0.301、CP10K 0.483，低 37.7%，這個版本 (b) 會過。但它需要 alpha_sim < 1 且型別總量算真實訊號，真實資料的 alpha 約 1，深度和生物總量在這裡也無法分開。alpha_sim = 1 時，pooled CPM（0.323）仍優於校正（0.392）。
- 判準 (c) 的相關性部分過了（0.362 對 0.495）。但這個結果不穩：改用中位深度（論文用法）時是 0.513 對 0.503，方向反過來。型別只有 6–8 個，Spearman 的解析度很低。
- 校正的 marker 數 55 高於 CP10K（52），低於 pooled CPM（59）。

## 為什麼 (b) 在 relative truth 下幾乎不可能過

所有基因共用一個 alpha 時，CP10K 的分母（row sum）也正比於 depth^alpha，alpha 就被約掉；pooled CPM 同理。這是模型的恆等式，跑之前就寫在 `PLAN.md`，模擬確認（校正與 CP10K 的錯誤相差在 0.002 內）。**global alpha < 1 本身不代表 CP10K 會過度校正**；要有差，必須是不同基因的 alpha 不同，或型別總量是真實訊號。

## 校正與 CP10K 的差異從哪來（post hoc）

校正用 fragments 當分母，CP10K 用 gene matrix 的 row sum。alpha 約 1，所以差異幾乎全來自分母：
- alpha 改用 1.0（等於只換分母），marker 數不變（HCC 19、NSCLC 24）或差 1（COAD 13 對 12），top share 差異在 0.005 以內。
- 相關性的變化則不是 alpha 帶來的改善：alpha = 1 時平均 abs(rho) 是 0.246，比校正的 0.362 更接近 0。HCC、COAD 的 rho 對 alpha 的微小變化很敏感（0.771→0.543，0.286→−0.167），型別少時這個指標不穩。
- 各型別 row sum／depth 的比值在 0.80–1.13，有型別差異，這就是 depth 定義（fragments 或 row sum）的 confounder。

## 骨髓的觀察能不能用 H1 解釋

不能。校正（alpha 0.991）讓骨髓 top share（都是 normoblast）從 CP10K 的 14.8% 變成 18.8%，比 RNA 參考的 5% 更遠。
RNA 一致比例（informative genes）：PBMC 0.598（CP10K 0.632）、腦 0.702（0.703）、骨髓 0.513（0.536），校正都沒有比較好。

另外一個未檢定的線索：在只含 sampling noise、truth 已知的模擬裡（relative truth，alpha = 1），CP10K 對深度最低的型別多給了一些基因：HCC 0.098 對 truth 0.066，NSCLC 0.148 對 0.104；COAD 反而少（0.172 對 0.218）。在 argmax 上，雜訊較大的低深度型別容易贏。骨髓沒有測，不能說這就是原因。

## 限制與揭露

1. **封存集不是完全沒看過。** survey 和 atlas 這次沒讀，但論文已經用過；H1 的動機裡還引用了 survey 的數字（CP10K 的 −0.36）。骨髓的觀察也來自 multiome，不是獨立證據。
2. **深度定義不同。** HCC、COAD 用總 fragments；NSCLC 沒有 fragment 檔，用 peak 計數。
3. **骨髓之外的 multiome 沒有用來挑參數。** 校正用的 alpha 是 dev 合格型別的中位數（0.991），multiome 只讀數。
4. **COAD 標籤** 本身用未正規化的 gene activity 命名，它的 marker 結果不能單獨解讀。
5. **凍結後的改動**（都在 `PLAN.md`）：跑之前刪掉 row-sum 深度敏感度（alpha 必為 1，無資訊）；判定出來之後另加 `05_posthoc.py` 和 `06_figures.py`，不進入判定。`02_simulate.py` 第一次漏傳，Step 1 期間補上，hash 已記錄，內容與開跑前寫好的一致。

## 下一步建議

不做深度校正的估計量。若要再找方法，可考慮「argmax 受雜訊影響」這條線：讓低深度型別的估計有對等的變異，或以 bootstrap 標示 argmax 的不確定性。這需要新的預先計畫，也要先用 dev 資料確認問題存在；目前只有上面那個未檢定的線索。

## 重現

```
bash run_all.sh                # 測試、Step 1a/1b、Step 2、Step 3、判定
python 05_posthoc.py; python 06_figures.py   # post hoc 與圖
```
環境：`apbc2026/journal_version/geo_survey/.venv`。全程約 30 分鐘。結果在 `results/`（判定：`decision.txt`、`decision.json`），圖在 `figures/`。
種子 0–4。

檔案：`PLAN.md`、`PLAN_FROZEN`、`01a_alpha_crosscell.py`、`01b_thinning.py`、`02_simulate.py`、`03_compare_dev.py`、`04_decide.py`、`05_posthoc.py`、`06_figures.py`、`common.py`、`test_common.py`
