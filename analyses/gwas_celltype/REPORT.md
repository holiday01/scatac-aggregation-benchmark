# 血球性狀 GWAS 基因對應骨髓細胞型別：報告（2026-12-03）

**主要判定（預先登記的 A1）：不支持。** 用有背景校正的標準做法（每型別特異性前 10% 的基因＋Fisher 檢定）時，raw mean、CP10K mean、pooled CPM 都是 5 組對 3 組（紅血球系、單核球、淋巴球對；血小板、顆粒球都錯），而且 10 次留一捐贈者中，raw mean 的平均 margin 每次都比較高。

**次要判定：**
- A2（直接讀列標準化熱圖，不做背景校正）：**支持**。raw mean 對 2 組，CP10K 與 pooled CPM 各對 4 組，留一捐贈者 10/10 次都是正規化較好。
- H-B（CP10K mean 對 log-normalized mean，用 A1）：**支持**線性尺度。CP10K 對 3 組，log 平均對 2 組，留一捐贈者 8/10 次。
- 敏感度（A1 去掉紅血球系）：仍然不支持（2／2／2）。

規則在下載任何 GWAS 資料前凍結（`PLAN.md`，hash 記在 `PLAN_FROZEN`）：凍結於 01:23 UTC，GWAS 下載 01:38 開始、02:22 完成，資料 hash 於 04:57 記錄，分析 04:58 開始。survey 和 atlas 沒有讀取。

## 資料

- 骨髓 multiome（GSE194122）存放的 gene-activity 矩陣：69,249 個細胞、22 型、10 位捐贈者；基因宇集 17,612 個（≥ 1% 細胞偵測到）。
- GWAS Catalog REST API v2：Vuckovic 2020 的 29 個血球性狀研究（GCST90002379–GCST90002407，16,900 筆關聯）、身高 GCST90245843（230 筆），共 17,130 筆，`gwas/associations.tsv` 的 sha256 記在 `PLAN_FROZEN`。
- 篩選後各組基因數（只留單一譜系的基因）：紅血球系 1321、血小板 599、單核球 183、淋巴球 141、顆粒球 383；身高 170。
- 篩選規則（照 PLAN）：p ≤ 5×10⁻⁸；排除 MHC（第 6 號染色體 25–34 Mb）；排除 multi-SNP haplotype 與 SNP interaction；用 GWAS Catalog 的全部 mapped genes。五組性狀數：紅血球系 14、血小板 4、單核球 2、淋巴球 2、顆粒球 6；白血球總數排除。
- 方法（照 PLAN）：特異性 = 該型別的 profile 值 ÷ 跨型別總和。A1 取每型別特異性前 10% 的基因，單尾 Fisher 檢定，22 型做 BH，頂端型別在預期集合且 FDR < 0.05 才算對。A2 是每個基因跨型別的 z 分數，在組內基因上取平均。判定：CP10K mean 與 pooled CPM 都比 raw mean 多對至少 1 組，且 10 次留一捐贈者中至少 8 次平均 margin 較高 → 支持；raw mean 答對組數不少於兩者 → 不支持。

## 主要結果（A1，全部細胞）

| 組 | 預期型別 | raw mean | CP10K mean | pooled CPM | log-normalized mean |
|---|---|---|---|---|---|
| 紅血球系 | Pro-/Erythroblast、Normoblast | Erythroblast ✓ | Erythroblast ✓ | Erythroblast ✓ | Erythroblast ✓ |
| 血小板 | MK/E prog | B1 B（q 0.24）✗ | B1 B（q 0.03）✗ | B1 B（q 0.10）✗ | B1 B ✗ |
| 單核球 | CD14+／CD16+ Mono | CD16+ Mono ✓ | CD16+ Mono ✓ | CD16+ Mono ✓ | ID2-hi myeloid prog ✗ |
| 淋巴球 | 11 個淋巴型別 | CD4+ T activated ✓ | CD8+ T ✓ | CD4+ T activated ✓ | CD8+ T ✓ |
| 顆粒球 | G/M prog | CD16+ Mono ✗ | CD16+ Mono ✗ | CD16+ Mono ✗ | CD16+ Mono ✗ |
| 答對組數 | | 3 | 3 | 3 | 2 |

coverage-matched 控制也是 3 組（與 raw、CP10K 相同的三組）。保留跨組共用基因的敏感度分析，A1 結果相同（三種策略都對紅血球系、單核球、淋巴球）。

**為什麼 A1 沒有差別。** raw mean 和 pooled CPM 只差每個型別的一個比例因子（該型別的平均 row sum），這是跑之前就寫在 PLAN 的恆等式。A1 是在每個型別內依特異性排序，再拿性狀基因和其他基因比較；型別本身的比例因子在型別內的排序裡消掉，只剩分母（其他型別的加權）會改變。所以這種有背景校正的分析，對聚合尺度不敏感。

## 次要結果

**A2（列標準化熱圖，不校正背景）**

| 組 | raw mean | CP10K mean | pooled CPM | log-normalized mean |
|---|---|---|---|---|
| 紅血球系 | Proerythroblast ✓ | Erythroblast ✓ | Erythroblast ✓ | Proerythroblast ✓ |
| 血小板 | G/M prog ✗ | MK/E prog ✓ | MK/E prog ✓ | MK/E prog ✓ |
| 單核球 | G/M prog ✗ | CD14+ Mono ✓ | CD14+ Mono ✓ | G/M prog ✗ |
| 淋巴球 | G/M prog ✗ | CD8+ T naive ✓ | CD8+ T naive ✓ | MK/E prog ✗ |
| 顆粒球 | G/M prog ✓ | CD14+ Mono ✗ | CD14+ Mono ✗ | G/M prog ✓ |

raw mean 把 5 組中的 4 組都指向 coverage 最高的 G/M prog。顆粒球「答對」只是因為預期型別剛好是 coverage 最高的型別，下面的隨機基因集證明這不是證據。

**隨機基因集（N2，每組 1000 組，依偵測率十分位配對）**

| | raw mean | CP10K mean | pooled CPM | log-normalized mean | coverage-matched |
|---|---|---|---|---|---|
| A2 頂端落在 coverage 最高三型（G/M prog、MK/E prog、pDC）的比例 | 99–100% | 0.1–15% | 0–10% | 59–96% | 0.1–31% |
| A1 任一型別 FDR < 0.05 的比例：大集合（紅血球系 1321、血小板 599 基因） | 51%、25% | 23%、13% | 26%、15% | 31%、16% | 19%、14% |
| 同上：小集合（單核球、淋巴球、顆粒球，141–383 基因） | 4–7% | 2–4% | 2–4% | 2–5% | 2–4% |

- 用 raw mean 讀熱圖時，**任何**基因集幾乎都會指向 coverage 最高的型別。log 平均也有這個問題，主要指向 MK/E prog。
- A1 對大基因集是寬鬆的（隨機集合也有 13–51% 出現顯著型別），raw mean 的偽陽性約是正規化的兩倍。紅血球系的預期型別 p 值比最好的非預期型別小約 20 個數量級（margin 約 20），不受這點影響；但血小板組的弱訊號要對照這個比例來讀。

**負對照：身高（N1）。** A1 在所有策略下都沒有任何型別達 FDR < 0.05，沒有偽陽性。A2 一定會選出一個頂端型別：raw mean 是 G/M prog，其他策略是 MK/E prog。

## 判讀

1. **這個建議在背景校正的下游分析裡沒有改變結論。** 這是預先登記的主要問題，答案是否定的；常見的「特異性基因集＋富集檢定」做法本身就把型別的 coverage 因子消掉了。
2. **在不校正背景的讀法裡，差別很大。** 用 raw mean 或 log 平均讀熱圖、平均 z 分數或每基因最大值時，結論會被 coverage 帶走；先正規化再平均能避免這件事（A2：2 → 4 組；隨機集合指向高 coverage 型別的比例從 99–100% 降到 0–15%）。
3. **log 放在平均之後：** A1、A2 都是 CP10K mean 優於 log 平均；隨機集合顯示 log 平均仍保留 coverage 拉力。
4. **兩組在所有策略下都錯：** 血小板和顆粒球。這份骨髓資料只有 MK/E 和 G/M 前驅細胞，沒有成熟巨核細胞和顆粒球；顆粒球數的基因在每種策略下都落在 CD16+ Mono。這可能代表預期型別的定義不適合這份組織，而不是聚合策略的問題，這點無法從本測試區分。

所以這個建議應該寫得更精確：**它保護的是「直接跨型別比較」的讀法（熱圖、最大值、沒有背景的分數），不是所有下游分析**；有型別內背景校正的富集分析對聚合尺度不敏感。

## 限制

1. 只有一份組織、一份資料集；骨髓標籤由存放者給，可能用到 ATAC。
2. GWAS 基因用 GWAS Catalog 的 mapped genes（含基因間區兩側基因），不是 fine-mapping 或 MAGMA。
3. A1 對大基因集是寬鬆的（見 N2）。
4. 紅血球系在 CP10K 下 normoblast 偏多的問題仍在；去掉紅血球系的敏感度分析結論相同。
5. 凍結後的改動：`test_gw.py` 的 BH 期望值寫錯（程式正確），改測試後重跑；`fetch_gwas.py` 因 API 逾時改為可續傳（每頁 200 筆、逾時 300 秒），分析程式未改。`figures.py` 只畫事先列出的結果。

## 重現

```
python fetch_gwas.py      # GWAS Catalog；這次約 45 分鐘（API 慢，含一次逾時中斷後續傳）
bash run_all.sh           # 測試、分析、判定、出圖，約 4 分鐘
```
環境：`apbc2026/journal_version/geo_survey/.venv`。結果在 `results/`（`decision.txt`、`full.csv`、`lodo.csv`、`negctrl_random.csv`、`genesets.json`），圖在 `figures/fig1_margins.png`。
