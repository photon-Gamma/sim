# APD + TIA 読み出しノイズと S/N の説明資料

**対象回路**: Si APD（浜松ホトニクス S8664-55、5×5 mm）＋ トランスインピーダンスアンプ（TIA、Analog Devices AD8065）

**計算スクリプト**: `noise_calc.py`（実行すると `images/` に図 1〜7 を出力する）

**関連資料**: `APD_TIA_パルスSN解析.md`（光子 1 個のパルス入力に対する S/N。トータルゲイン固定で増倍率・帯域を変えた計算）

**出典の付け方**: 式とパラメータには、本文中に **[番号]** で出典を付ける。番号は末尾の「参考文献」に対応する。出典のない値は「**仮定**」「**設計値**」「**本資料の導出**」のいずれかを明記する。

**改訂**: 2026-11-29、APD を S12023-05 から **S8664-55** に変更した。あわせて次の 3 点を変更した。

- **増倍率の電圧依存**: 逆バイアス電圧から M を計算するようにした（Musienko の実験式 [18]）。
- **使用波長**: 420 nm に変更した。
- **帰還容量**: C_f を 2 pF に再設計した。

---

## 目次

1. 回路構成と記号
2. ノイズ源とゲインの関係（概要図）
3. 各ノイズ源の式と出典
4. TIA の回路ゲイン
5. 出力雑音スペクトルと最終ノイズ
6. 増倍率 M と S/N
7. 計算の妥当性確認
8. パラメータ一覧（出典付き）
9. LTspice でのモデル化と確認結果
10. 単体評価とモジュール評価の違い
11. 参考文献

---

## 1. 回路構成と記号

```
          HV bias（V_R：増倍率 M を決める）
            │
          [R_b]──┬── C_bypass ── GND
                 │
                APD（S8664-55：増倍率 M(V_R, T)、過剰雑音係数 F、容量 C_d = 80 pF）
                 │  I_sig = R0·P·M
                 ├──────────┬─────[R_f ∥ C_f]────┐
                 │          │                    │
               C_in        (−)                   │
                 │        AD8065 ────────────────┴── V_out ──[後段 LPF]── ADC
                GND        (+)
                            │
                           GND
```

| 記号 | 意味 | 出典 |
|---|---|---|
| R0 | 受光感度 [A/W]（M = 1） | [9] |
| P | 入射光パワー [W] | 仮定 |
| I_p = R0·P | 一次光電流（増倍前） | [10] |
| M(V_R, T) | 増倍率（逆バイアス電圧と温度の関数） | [9][18] |
| F | 過剰雑音係数 | [1][10] |
| I_ds | 表面暗電流（増倍されない） | [10][11] |
| I_dg | バルク暗電流（増倍される） | [10][11] |
| C_T = C_d + C_in + C_stray | TIA 入力ノード（加算点）の総容量 | [6][12] |
| Z_f = R_f / (1 + jωR_fC_f) | 帰還インピーダンス | [6] |
| A(f) = A0 / (1 + jf·A0/GBW) | オペアンプの開ループゲイン（単一極モデル） | [6] |
| NG(f) = 1 + Z_f / Z_G、Z_G = 1/(jωC_T) | ノイズゲイン | [6][7] |
| Z_T(f) | 閉ループのトランスインピーダンス（回路ゲイン） | [6] |

---

## 2. ノイズ源とゲインの関係（概要図）

![ノイズ源とゲインの関係](images/fig1_noise_block.png)

ノイズは**パワースペクトル密度**（A²/Hz、V²/Hz）で扱う。互いに無相関なノイズ源は、平均二乗値を足し合わせる（RMS 値なら二乗和の平方根）[5]。

$$E_{total,rms} = \sqrt{e_{1,rms}^2 + e_{2,rms}^2 + \cdots + e_{n,rms}^2} \quad [5]$$

| 分類 | 対象 | かかるゲイン |
|---|---|---|
| 赤：APD で増倍される | ① 信号光、② 背景光（本検討では遮光で 0）、③ バルク暗電流のショット雑音 | `× M²F` の後に `× |Z_T|²` [10] |
| 黄：増倍されない電流雑音 | ④ 表面暗電流、⑤ R_f の熱雑音、⑥ オペアンプ i_n | `× |Z_T|²` [7][10] |
| 紫：電圧雑音 | ⑦ オペアンプ e_n | `× |NG/(1+NG/A)|²`。C_T のため高域で増加する [6] |
| 灰：バイアス系 | ⑧ HV リップル、R_b の熱雑音 | C_d を通して電流 `jωC_d·v` として入る（本資料の導出） |

---

## 3. 各ノイズ源の式と出典

### 3.1 基本となるノイズ

**ショット雑音**（直流電流 I に伴う）[2][5]

$$\overline{i_n^2} = 2qI\,\Delta f$$

**熱雑音（ジョンソン雑音）** — 抵抗 R に伴う [3][4][5]

$$\overline{e_n^2} = 4kTR\,\Delta f \qquad\text{または}\qquad \overline{i_n^2} = \frac{4kT}{R}\,\Delta f$$

物理定数には CODATA 2018 の定義値を使う [14]。

- 電気素量 q = 1.602176634 × 10⁻¹⁹ C
- ボルツマン定数 k = 1.380649 × 10⁻²³ J/K

### 3.2 APD の雑音電流

浜松ホトニクスの Si APD 技術資料 [10]（式 2-2）では、APD の雑音電流を次のように表している。

$$I_n^2 = 2q\,(I_L + I_{dg})\,B\,M^2 F + 2q\,I_{ds}\,B \quad [10]$$

| 記号 | 意味 |
|---|---|
| I_L | M = 1 での光電流 |
| I_dg | 増倍されるバルク暗電流 |
| I_ds | 増倍されない表面リーク電流 |

Excelitas の APD データシート [11] にも同じ形の式がある。そこでは、暗電流は次の関係で表される。

$$I_D = I_{DS} + I_{DB}\cdot M \quad [11]$$

本資料では、I_L を「信号光 I_p」と「背景光 I_bg」に分けて扱う。ただし本検討では背景光は完全に遮光されているものとし、**I_bg = 0** とする（式には一般形として残す）。

### 3.3 過剰雑音係数 F

**McIntyre の局所モデル** [1]。浜松ホトニクスの技術資料 [10]（式 2-3、電子注入の場合）と Excelitas のデータシート [11] にも同じ式が載っている。

$$F(M) = k\,M + (1-k)\left(2 - \frac{1}{M}\right) \quad [1][10][11]$$

- k = β/α は、正孔と電子のイオン化率の比 [10]。
- 浜松ホトニクスは近似式 **F ≈ M^x**（x：過剰雑音指数）も示している [10]。
- S8664 シリーズの値は **x = 0.2**（λ = 420 nm、M = 50）[9]。

M = 50 で両方の式が同じ値になるように k を決めた（本資料の導出）。

$$F(50) = 50^{0.2} = 2.19 \;\Rightarrow\; k = \frac{2.19 - (2 - 0.02)}{50 - (2 - 0.02)} = 0.0043$$

CMS 電磁カロリーメータ用の浜松 5×5 mm APD では、M = 50 で F = 2.1 と報告されている [19]。この値とも整合する。

### 3.4 増倍率の電圧・温度依存（Musienko の実験式）

Musienko [18] は、相対ゲイン変化 (1/M)(dM/dV) が M の一次関数 aM + b で近似できることに着目し、これを積分して次の式を得た。

$$\frac{1}{M}\frac{dM}{dV} = a\,M + b \;\;\Rightarrow\;\; M(V) = \frac{b}{a\left(e^{\,b\,(V_B - V)} - 1\right)} \quad [18]$$

- この式は、降伏電圧近くでは Miller の式（n = 1）M = 1/(a(V_B − V)) に一致する [18]。
- M ≈ 20〜300 の範囲で測定値をよく表す [18]。

**パラメータ**: S8664-55 のデータシート [9] には、ゲイン曲線が図として載っているだけで、フィット値は載っていない。そこで、同じ浜松の 5×5 mm APD である **S8148**（CMS ECAL 用に開発された APD [20]）について、Musienko が求めたフィット値を使う（**仮定**）。

- V_B = 433.26 V
- a = 3.07 × 10⁻⁴ V⁻¹
- b = 1.69 × 10⁻² V⁻¹

**この仮定の妥当性**

| 確認項目 | 比較 |
|---|---|
| 容量と M | CMS APD の公表値（容量 80 pF、M = 50 で動作電圧 約 380 V）[19] と、S8664-55 のデータシート値（容量 80 pF、表記の M = 50）[9] が一致する |
| 動作電圧 | フィット式から求めた M = 50 の電圧は 389.3 V。CMS の約 380 V [19] と近い |
| 電圧感度 | フィット式から a·50 + b = 3.23 %/V。CMS の 3.15 %/V [19] と一致する |

**温度依存**: 温度による変化は、S8664 シリーズの降伏電圧の温度係数 **0.78 V/℃** [9] で V_B をずらして表す。フィット値の測定温度は文献に記載がないため、25 ℃ と仮定する。

$$V_B(T) = V_B(25\,^\circ\mathrm{C}) + 0.78\,(T - 25) \quad [9]$$

この式から、ゲインの温度係数は (1/M)(dM/dT) = −(aM + b)·0.78 = −2.5 %/℃（M = 50）になる。CMS APD の公表値 −2.2 %/℃ [19] と近い。

![増倍率と逆バイアス電圧](images/fig7_gain_vs_voltage.png)

> **注意**: 実際のゲイン曲線は個体ごとに異なる。精度が必要な場合は、使用する個体のゲイン−電圧特性を測定し、[18] の式で a、b、V_B をフィットし直すこと。

### 3.5 S/N と最適増倍率

浜松ホトニクスの技術資料 [10]（式 2-4）では、負荷抵抗 R_L で受ける場合の S/N を次のように示している。

$$S/N = \frac{I_L^2 M^2}{2q(I_L+I_{dg})BM^2F + 2qBI_{ds} + \dfrac{4kTB}{R_L}} \quad [10]$$

本資料では、分母の 4kTB/R_L を **TIA の雑音**（⑤〜⑧）に置き換える。M には S/N を最大にする最適値 M_opt が存在する [10]（式 2-6）。

### 3.6 TIA の伝達関数とノイズゲイン

TI の SBOA122 [6]（式 2）による閉ループのトランスインピーダンス:

$$\frac{V_O}{I_D} = \frac{-Z_F}{1 + \dfrac{1}{A(s)}\left(1 + \dfrac{Z_F}{Z_G}\right)}, \qquad Z_F = R_F \parallel \frac{1}{sC_F}, \quad Z_G = \frac{1}{sC_S} \quad [6]$$

ノイズゲインは **1 + Z_F/Z_G** である [6]。ADI の MT-049 [7] でも、電圧雑音には信号ゲインではなく「ノイズゲイン」がかかると説明されている。ノイズゲインの零点と極（[6] 式 8, 9）:

$$f_z = \frac{1}{2\pi R_F (C_S + C_F)}, \qquad f_p = \frac{1}{2\pi R_F C_F} \quad [6]$$

高域では NG が 1 + C_S/C_F まで上がる。そのため、e_n と C_S の積で決まる雑音（**e_n·C 雑音**）が支配的になりやすい [6]。S8664-55 は C_d = 80 pF と大きいので、この影響が特に大きい。

### 3.7 帰還容量 C_f の目安

AD8065 データシートの「Wideband Photodiode Preamp」の節 [12] では、位相余裕 45° となる帰還容量と信号帯域を次のように示している。C_S は加算点の総容量（アンプ＋フォトダイオード＋基板浮遊容量）[12]。

$$C_F = \sqrt{\frac{C_S}{2\pi R_F f_{CR}}}, \qquad f_{(45)} = \sqrt{\frac{f_{CR}}{2\pi R_F C_S}} \quad [12]$$

### 3.8 雑音帯域幅（ENBW）

TI の SLVA043B [5] の表 1 によると、ローパスフィルタの雑音等価帯域幅は次のとおり。

| フィルタ次数 | 1 次 | 2 次 | 3 次 | 4 次 |
|---|---|---|---|---|
| ENBW | 1.57 f_c | 1.11 f_c | 1.05 f_c | 1.025 f_c |

本資料では、この係数を使わずにスペクトルを**数値積分**して RMS 値を求める（§5）。

### 3.9 ADC の量子化雑音

理想的な N ビット ADC の量子化雑音は、LSB を q_LSB として次のとおり [13]。

$$v_{q,rms} = \frac{q_{LSB}}{\sqrt{12}} \quad [13]$$

---

## 4. TIA の回路ゲイン（AD8065）

### 4.1 計算条件

| 項目 | 値 | 区分 / 出典 |
|---|---|---|
| R_f | 100 kΩ | 設計値 |
| C_f | **2.0 pF** | 設計値（§4.3 で選定） |
| C_d | 80 pF | [9]（M = 50 での値） |
| C_in | 6.6 pF | [12] |
| C_stray | 0.5 pF | 仮定 |
| C_T（上の 3 つの合計） | **87.1 pF** | — |
| オペアンプの帯域モデル | GBW = 145 MHz の単一極 | G = +1 の −3 dB 帯域 [12] をそのまま使用（ユーザー指定） |
| 開ループゲイン A0 | 113 dB | [12] |

> **注意**: AD8065 データシートの開ループ特性の図では、クロスオーバー周波数を 65 MHz としている [12]。145 MHz は G = +1 で測った閉ループ帯域である。このため両方で計算した（§4.4）。

### 4.2 結果（GBW = 145 MHz、C_f = 2.0 pF）

| 項目 | 値 |
|---|---|
| C_f の目安 √(C_T / 2πR_f·GBW) [12] | 0.98 pF |
| DC のトランスインピーダンス | 100 kΩ（100 dBΩ） |
| **−3 dB 帯域** | **1.00 MHz** |
| ゲインピーキング | なし |
| ループ交差周波数 / 位相余裕 | 3.37 MHz / 約 77° |
| f_z / f_p [6] | 17.9 kHz / 0.80 MHz |
| 高域のノイズゲイン 1 + C_T/C_f | 44.6 倍 |

![TIA 回路ゲイン](images/fig4_tia_gain.png)

![ループゲインとノイズゲイン](images/fig5_noise_gain.png)

### 4.3 C_f の選定（本資料の判断）

| C_f | GBW 145 MHz：帯域 / ピーキング / 位相余裕 | f_CR 65 MHz：帯域 / ピーキング / 位相余裕 |
|---|---|---|
| 0.5 pF（以前の値） | 2.40 MHz / **5.9 dB** / 29° | 1.65 MHz / **9.0 dB** / 20° |
| 1.0 pF | 2.03 MHz / 1.0 dB / 53° | 1.54 MHz / 3.6 dB / 38° |
| 1.5 pF | 1.47 MHz / 0 dB / 69° | 1.35 MHz / 1.0 dB / 53° |
| **2.0 pF（採用）** | **1.00 MHz / 0 dB / 77°** | **1.10 MHz / 0 dB / 65°** |
| 3.0 pF | 0.58 MHz / 0 dB / 84° | 0.66 MHz / 0 dB / 77° |

以前の C_f = 0.5 pF は、C_d = 2 pF の APD を前提に決めた値である。C_d = 80 pF では大きなピーキングが出て、不安定に近くなる。

そこで、オペアンプの帯域が 145 MHz・65 MHz のどちらであってもピーキングがなく、位相余裕が 60° 以上になる **2.0 pF** を採用した。最終的には実測で確認する。

### 4.4 クロスオーバー周波数を 65 MHz にした場合との比較（M = 50）

| 項目 | GBW = 145 MHz | f_CR = 65 MHz |
|---|---|---|
| −3 dB 帯域 | 1.00 MHz | 1.10 MHz |
| 位相余裕 | 約 77° | 約 65° |
| 合計雑音（TIA 出力のまま） | 743 µV | 530 µV |
| 合計雑音（後段 LPF あり） | 292 µV | 322 µV |
| S/N（後段 LPF あり） | 32.3 dB | 31.4 dB |
| M_opt / 最大 S/N（後段 LPF あり） | 156 / 35.0 dB | 162 / 34.2 dB |

---

## 5. 出力雑音スペクトルと最終ノイズ

### 5.1 計算方法

各ノイズ源の出力スペクトル密度を足し合わせ [5]、後段 LPF の応答 |H|² を掛けて、1 Hz〜1 GHz で数値積分する。

$$v_{on,rms} = \sqrt{\int_{1\,\mathrm{Hz}}^{1\,\mathrm{GHz}} \Big\{ |Z_T|^2\Big[|H_k|^2\big(2q(I_p+I_{bg}+I_{dg})M^2F + 2qI_{ds}\big) + \tfrac{4kT}{R_f} + i_n^2 + i_b^2\Big] + e_n^2\,\big|\tfrac{NG}{1+NG/A}\big|^2 \Big\}\,|H_{LPF}|^2\,df}$$

- **Z_T**: 反転入力に入る電流から出力までのトランスインピーダンス（[6] の式）。
- **NG**: ノイズゲイン 1 + Z_f/Z_G。Z_G は、反転入力から GND を見たインピーダンスで、(Z_Cd + Z_k) ∥ (C_in + C_stray) である。
- **H_k = Z_Cd / (Z_Cd + Z_k)**: APD の電流源のうち、TIA の入力に届く割合（本資料の導出）。APD のカソードは、R_b ∥ C_bypass（インピーダンス Z_k）を通して AC 接地されている。そのため、APD 電流の一部は C_d を通って還流し、TIA に届かない。M = 50、10 kHz では 0.8 % が還流する。
- **i_b**: R_b の熱雑音と HV リップルがカソード電圧を揺らし、C_d を通して入る電流（⑧）。

> **改訂の経緯**: 最初の版では H_k = 1（カソードが完全に AC 接地）として計算していた。LTspice の結果と比べたところ、APD 由来の成分だけが 10 kHz 付近で 0.8 % 小さかった。そこで原因を調べ、H_k を加えた（§9.3）。

### 5.2 出力雑音スペクトル（M = 50）

![出力雑音スペクトル](images/fig3_spectrum.png)

- **帯域内**（〜数百 kHz）: 信号光ショット雑音（約 205 nV/√Hz）が主。
- **f_z（17.9 kHz）より上**: e_n·C 雑音が増える。TIA の帯域（1 MHz）付近では、e_n·C 雑音がショット雑音を上回る [6]。
- **帯域外**: TIA 出力のままだと、e_n·C 雑音が 100 MHz 付近まで残る。後段 LPF でこれを大きく減らせる。

### 5.3 累積 RMS（最終ノイズ、M = 50）

![累積 RMS](images/fig6_cumulative.png)

条件: V_R = 389.3 V（M = 50、25 ℃）、P = 10 nW（λ = 420 nm）、後段 LPF は 2 次バタワース f_c = 1.00 MHz

| 要因 | TIA 出力のまま [µV rms] | 後段 LPF 後 [µV rms] | 寄与率（LPF 後） |
|---|---|---|---|
| ⑦ オペアンプ e_n | 700 | 214 | 53.6 % |
| ① 信号光ショット | 227 | 181 | 38.2 % |
| ⑧ HV / R_b | 88 | 70 | 5.8 % |
| ⑤ R_f 熱雑音 | 45 | 36 | 1.5 % |
| ③ バルク暗電流 | 33 | 26 | 0.8 % |
| ④ 表面暗電流 | 3.1 | 2.5 | 0.0 % |
| ⑥ オペアンプ i_n | 0.07 | 0.05 | 0.0 % |
| ② 背景光 | 0 | 0 | 0 %（完全遮光） |
| **合計** | **743** | **292** | |
| 信号（DC） | 12.0 mV | 12.0 mV | |
| **S/N** | **24.2 dB（16 倍）** | **32.3 dB（41 倍）** | |
| 数値積分による ENBW（APD 電流 → 出力） | 1.22 MHz | 0.78 MHz | |
| 一次光電流に換算した雑音 | 149 pA rms | 58 pA rms | |

C_d が大きいため、**e_n·C 雑音が最大の要因**になる。後段 LPF で TIA 帯域外の e_n·C 雑音を落とすと、S/N は約 8 dB 改善する。

⑧ には HV リップル 1 µV/√Hz（仮定）が含まれる。C_d = 80 pF を通して入ってくるので、HV 電源のフィルタリングも重要である。

### 5.4 手計算による検算

R_f の熱雑音（[3][5] の式に、反転入力から出力までの伝達を数値積分した ENBW 1.243 MHz を使う）:

$$\sqrt{4kT/R_f}\cdot R_f\cdot\sqrt{1.243\,\mathrm{MHz}} = 40.7\,\mathrm{nV/\sqrt{Hz}} \times 1115 = 45.4\,\mu\mathrm{V}$$

信号光ショット雑音（[10] 式 2-2、I_p = 2.4 nA、M = 50、F = 2.19。APD 電流から出力までの ENBW 1.223 MHz を使う）:

$$\sqrt{2q\cdot2.4\,\mathrm{nA}\cdot50^2\cdot2.19}\times100\,\mathrm{k\Omega}\times\sqrt{1.223\,\mathrm{MHz}} = 205\,\mathrm{nV/\sqrt{Hz}}\times1106 = 227\,\mu\mathrm{V}$$

どちらも表の値と一致する。

---

## 6. 増倍率 M と S/N

![M と S/N の関係](images/fig2_M_vs_SNR.png)

| 条件 | M_opt | そのときの逆バイアス電圧（25 ℃） | 最大 S/N |
|---|---|---|---|
| TIA 出力のまま | 約 290 | 約 423 V | 31.9 dB |
| **後段 LPF あり** | **約 156** | **約 415 V** | **35.0 dB** |

M_opt は、増倍される雑音（①〜③）と増倍されない雑音（主に ⑦ e_n）がつり合う点で決まる [10]。

S8664-55 では e_n·C 雑音が大きいので、M = 50 より大きい M で S/N が最大になる。ただし、M_opt 付近ではゲインが電圧と温度に敏感になる。

- 電圧感度: (1/M)(dM/dV) = aM + b ≈ 6.5 %/V（M = 156）
- 温度感度: 約 −5 %/℃

このため、使う増倍率は、電源の安定度と温度管理のしやすさも含めて決める必要がある。

---

## 7. 計算の妥当性確認

### 7.1 AD8065 データシートの例題との比較

AD8065 データシートの例題 [12]（R_F = 50 kΩ、C_S = 15 pF、C_F = 2 pF、表 5）を本資料のモデルで計算した。

| 項目 | データシート [12] | 本モデル（f_CR = 65 MHz） | 本モデル（145 MHz） |
|---|---|---|---|
| 信号帯域 | 約 1.6 MHz | 1.9 MHz | 1.7 MHz |
| 合計出力雑音 | 270 µV | 209 µV | 310 µV |

オーダーは一致した。差が出る理由は次の 2 点と考えられる。

- データシートは、ノイズゲインを区間ごとに近似して積分している。
- 本モデルは、オペアンプを単一極で表している。

### 7.2 LTspice との一致

本資料の計算式は、LTspice の回路解析と 0.002 % 以内で一致することを確認した（§9.3）。

### 7.3 計算上の限界

- オペアンプを単一極モデルで表しているため、100 MHz 以上の振る舞いは近似にすぎない。
- e_n の 1/f コーナー（1 kHz）は仮定値である。
- 暗電流を表面成分とバルク成分に分ける比率は仮定である。
- ゲイン−電圧特性は S8148 のフィット値を流用している（§3.4）。
- 端子間容量は、M = 50 での値 80 pF に固定している（実際は電圧で変わる [9]）。

---

## 8. パラメータ一覧（出典付き）

### 8.1 APD：浜松ホトニクス S8664-55 [9]

条件: Typ.、Ta = 25 ℃

| パラメータ | 値 | 条件 | 区分 / 出典 |
|---|---|---|---|
| 受光面サイズ | 5 × 5 mm | — | [9] |
| 感度波長範囲 / 最大感度波長 | 320〜1000 nm / 600 nm | — | [9] |
| 受光感度 R0 | 0.24 A/W | M = 1、λ = 420 nm | [9] |
| 量子効率 | 70 % | M = 1、λ = 420 nm | [9] |
| 増倍率 M | 50 | λ = 420 nm | [9] |
| 過剰雑音指数 x | 0.2 | λ = 420 nm、M = 50 | [9] |
| 暗電流 I_D | 5 nA（最大 50 nA） | M = 50 | [9] |
| 遮断周波数 | 40 MHz | M = 50 | [9] |
| 端子間容量 C_d | 80 pF | M = 50 | [9] |
| 降伏電圧の温度係数 | 0.78 V/℃ | — | [9] |
| イオン化率比 k | 0.0043 | x と [1][10] の式から | 本資料の導出（§3.3） |
| 表面暗電流 I_ds | 2.5 nA | I_D の半分 | **仮定**（[9] に内訳の記載なし） |
| バルク暗電流 I_dg | 50 pA | I_D の半分 ÷ M（I_D = I_ds + I_dg·M [11]） | **仮定** |
| ゲイン式のパラメータ V_B、a、b | 433.26 V、3.07×10⁻⁴ V⁻¹、1.69×10⁻² V⁻¹ | S8148 のフィット値 [18] | **仮定**（§3.4） |

> データシートの抽出テキストでは、x と M の列が全型共通か型名ごとかを判別できなかった。x = 0.2、M = 50（λ = 420 nm）はシリーズ共通の値と判断している。設計時は原本 PDF または納入仕様書で確認すること。

### 8.2 オペアンプ：Analog Devices AD8065 [12]

条件: ±5 V、25 ℃

| パラメータ | 値 | 区分 / 出典 |
|---|---|---|
| −3 dB 帯域（G = +1） | 145 MHz（最小 100 MHz） | [12] |
| 開ループのクロスオーバー周波数 | 65 MHz（開ループ特性図） | [12] |
| 開ループゲイン A0 | 113 dB（最小 100 dB） | [12] |
| 入力電圧雑音 e_n | 7 nV/√Hz @ 10 kHz | [12] |
| 入力電流雑音 i_n | 0.6 fA/√Hz @ 10 kHz | [12] |
| 入力容量 C_in | 6.6 pF（同相 2.1 pF ＋ 差動 4.5 pF） | [12] |
| e_n の 1/f コーナー | 1 kHz | **仮定** |

### 8.3 回路と使用条件

| パラメータ | 値 | 区分 |
|---|---|---|
| R_f / C_f | 100 kΩ / 2.0 pF | 設計値 |
| C_stray | 0.5 pF | 仮定 |
| 入射光 P | 10 nW、λ = 420 nm（I_p = 2.4 nA） | 仮定 |
| 背景光の一次光電流 I_bg | 0（完全遮光） | 条件（ユーザー指定） |
| 逆バイアス V_R | 389.3 V（25 ℃ で M = 50） | 使用条件（[18] の式から計算） |
| R_b / C_bypass / HV リップル | 10 kΩ / 10 nF / 1 µV/√Hz | 仮定 |
| 後段 LPF | 2 次バタワース、f_c = 1.00 MHz | 設計値 |
| 温度 T（熱雑音） | 300.15 K（27 ℃） | LTspice の既定値に合わせる |
| q、k | 1.602176634×10⁻¹⁹ C、1.380649×10⁻²³ J/K | [14] |

---

## 9. LTspice でのモデル化と確認結果

APD の LTspice モデル（サブサーキット `APD_S8664_55`）、シンボル、テストベンチを `ltspice/` フォルダに用意した。中身の解説と使い方は `ltspice/APD_LTspice_model_guide.md` を参照。

### 9.1 モデルの構成

| 要素 | 内容 |
|---|---|
| 増倍率 | パラメータ VR（逆バイアス）と TA（温度）から、Musienko の式 [18] と V_B の温度係数 [9] で計算する |
| 信号電流・暗電流 | B ソースで R0·M·P + I_ds + I_dg·M [10][11] を流す |
| 増倍ショット雑音 2q(I_L + I_dg)M²F [10] | 1 Ω 抵抗の熱雑音 √(4kT) [3] を、線形の G ソースで電流に換算して注入する |
| 表面暗電流の雑音 2qI_ds [10] | 同上 |

テストベンチでは、`.param P=10n`、`.param VR=389.33`、`.param TA=25` を光源・HV 電源・APD で共通に使う。

### 9.2 LTspice の機能（ADI の公式資料に基づく）

- **`.noise` 解析の出力**: 出力雑音密度が `V(onoise)`、入力換算雑音が `V(inoise)` として得られる [16]。入力源を光入力の電圧源にしているので、`V(inoise)` は NEP [W/√Hz] になる。
- **帯域内の RMS 値**: 波形ウィンドウでトレース名を Ctrl + クリックすると表示される [15][16]。
- **自動測定**: `.meas NOISE <名前> INTEG V(onoise)` で積分値を、`.meas NOISE <名前> FIND V(onoise) AT <周波数>` で特定周波数の値を求められる [17]。結果は SPICE Error Log（Ctrl + L）に出る [15]。

### 9.3 確認結果

**モデル化の方法の確認**（2026-11-22、S12023-05 版、LTspice 24.1.0）: 出力雑音の積分値、NEP、出力雑音密度のいずれも、本資料の計算と 0.02 % 以内で一致した。

**S8664-55 版**（2026-11-29、LTspice 24.1.0 for Windows、`APD_TIA.asc`、単一極オペアンプモデル、VR = 389.33 V → M = 50、25 ℃、P = 10 nW）:

| 項目 | LTspice | 本資料の計算（H_k なし、旧） | 本資料の計算（H_k あり、§5.1） |
|---|---|---|---|
| vn_total（1 Hz〜1 GHz） | 737.94 µV rms | 740.9 µV（+0.40 %） | 737.95 µV（0.00 %） |
| nep_10k | 176.14 fW/√Hz | 176.09 fW/√Hz（−0.03 %） | 176.14 fW/√Hz（0.00 %） |
| onoise_10k | 209.72 nV/√Hz | 211.3 nV/√Hz（+0.75 %） | 209.72 nV/√Hz（0.00 %） |

最初の比較では、APD 由来の成分（信号・ショット雑音）だけが LTspice で 10 kHz 付近で 0.8 % 小さかった。各雑音源の寄与を周波数ごとに比べた結果、原因が分かった。LTspice は、APD のカソードがバイアス回路（R_b ∥ C_bypass）を通して接地されている状態を正しく解いている。そのため、APD 電流の一部が C_d を通って還流する分が計算に入っていた。

本資料の計算にこの分流（H_k）を加えたところ、全周波数で各雑音源の寄与が一致し、積分値の差は 0.002 % になった。

なお、テストベンチには HV リップル源がないため、⑧ の値は §5.3 の表と異なる。

AD8065 の実際の特性との差は、ADI 提供の AD8065 SPICE モデルに置き換えて確認する必要がある。

### 9.4 B ソースと G ソース（2026-12-06 追記）

雑音の注入を B ソースで書いても、LTspice の `.noise` 解析では G ソースと同じ結果になる。B ソース版モデルで 7 通りの書き方を比べ、全周波数で完全に一致した（`ltspice/APD_B_source_test.md`）。

違いは、雑音の大きさを決める光量をどこから取るかである。B ソース（V(OPT) を含む式）では動作点での V(OPT) の DC 値、G ソースではパラメータ PDC から取る。光量の与え方を誤ると、どちらでも雑音が小さく見積もられ、S/N は良く見える。

| P（実際の光量） | 正しい S/N | G ソース：PDC = 10 nW のまま | B ソース：V(OPT) の DC 値 = 0 |
|---|---|---|---|
| 1 nW | 4.61 dB | 4.22 dB（−0.39） | 4.65 dB（+0.04） |
| 10 nW | 24.22 dB | 24.22 dB（0） | 24.65 dB（+0.43） |
| 100 nW | 41.55 dB | 44.22 dB（+2.67） | 44.65 dB（+3.10） |
| 1 µW | 54.07 dB | 64.22 dB（+10.15） | 64.65 dB（+10.58） |

条件: M = 50、TIA 出力（LPF なし）、LTspice テストベンチと同じ回路（1/f 雑音・HV リップルなし）。計算は `ltspice/expected_PDC.py`、図は `images/fig13_injection_pitfall.png`。LTspice での確認用に `ltspice/APD_TIA_testbench_PDC.cir` を用意した。

---

## 10. 単体評価とモジュール評価の違い

APD（デバイス）と TIA（回路）を別々に評価すると、S/N と最適な増倍率を見誤る。同じ条件（10 nW、後段 LPF 1 MHz）で、次の 3 通りを比べた（`module_view.py`、図 12）。

![図 12 単体評価とモジュール評価](images/fig12_module_vs_single.png)

| 評価のしかた | 含める雑音 | M = 50 の S/N | 最適な M |
|---|---|---|---|
| デバイス単体 | APD の雑音だけ（アンプは理想） | 36.3 dB | M ≈ 2（F が増えるので、M を上げるほど少しずつ悪化） |
| 回路単体 | アンプの雑音だけ（APD は理想電流源で、容量なし） | 49.5 dB | なし（M を上げるほど良くなる） |
| モジュール | 両方（APD の容量 80 pF を含む） | 32.3 dB | M ≈ 157（35.0 dB） |

- 回路単体の評価では、APD の容量 80 pF が入力に付かないので、e_n·C 雑音が現れない。後段 LPF 後のアンプ雑音は、容量なしで 40 µV、80 pF ありで 228 µV である。容量を入れないと、アンプ雑音を約 1/5.7 に見積もってしまう。
- 最適な増倍率は、増倍される雑音（デバイス側）と増倍されない雑音（回路側）のつり合いで決まる。そのため、デバイスと回路を一緒に扱って初めて求まる。

---

## 11. 参考文献

**論文・学会発表**

- [1] R. J. McIntyre, "Multiplication noise in uniform avalanche diodes," *IEEE Transactions on Electron Devices*, vol. ED-13, no. 1, pp. 164–168, Jan. 1966. doi: [10.1109/T-ED.1966.15651](https://doi.org/10.1109/T-ED.1966.15651)
- [2] W. Schottky, "Über spontane Stromschwankungen in verschiedenen Elektrizitätsleitern," *Annalen der Physik*, vol. 362, no. 23, pp. 541–567, 1918. doi: [10.1002/andp.19183622304](https://doi.org/10.1002/andp.19183622304)
- [3] J. B. Johnson, "Thermal agitation of electricity in conductors," *Physical Review*, vol. 32, pp. 97–109, 1928. doi: [10.1103/PhysRev.32.97](https://doi.org/10.1103/PhysRev.32.97)
- [4] H. Nyquist, "Thermal agitation of electric charge in conductors," *Physical Review*, vol. 32, pp. 110–113, 1928. doi: [10.1103/PhysRev.32.110](https://doi.org/10.1103/PhysRev.32.110)
- [18] Yu. Musienko, "New empirical expression for APD gain versus voltage dependence," poster, Instrumentation for Colliding Beam Physics (INSTR-17), Novosibirsk, 27 Feb.–3 Mar. 2017. <https://indico.inp.nsk.su/event/8/contributions/1656/>
- [19] Q. Ingram et al., "Avalanche Photodiodes for the CMS Electromagnetic Calorimeter," International Europhysics Conference on High Energy Physics (HEP2001), PoS(hep2001)256, 2001. <https://pos.sissa.it/007/256/pdf>
- [20] K. Deiters et al., "CMS ECAL APD quality assurance facility," 6th Workshop on Electronics for LHC Experiments (LEB 2000). <https://ph-collectif-lecc-workshops.web.cern.ch/LEB01_Book/LEB00_Book/rad/singovski.pdf>

**メーカーのアプリケーションノート・技術資料**

- [5] Texas Instruments, *Noise Analysis in Operational Amplifier Circuits*, SLVA043B, 2007. <https://www.ti.com/lit/pdf/slva043>
- [6] X. Ramus, *Transimpedance Considerations for High-Speed Amplifiers*, Texas Instruments, SBOA122, Nov. 2009. <https://www.ti.com/lit/sboa122>
- [7] Analog Devices, *Op Amp Total Output Noise Calculations for Single-Pole System*, MT-049, Rev. 0, Oct. 2008. <https://www.analog.com/media/en/training-seminars/tutorials/MT-049.pdf>
- [10] 浜松ホトニクス, 技術資料「Si APD」, Cat. No. KAPD9007J02, 2025年2月. <https://www.hamamatsu.com/resources/pdf/ssd/si-apd_kapd9007j.pdf>
- [13] W. Kester, *Taking the Mystery out of the Infamous Formula, "SNR = 6.02N + 1.76dB," and Why You Should Care*, Analog Devices, MT-001, Rev. A, Oct. 2008（式 4：rms = q/√12）。日本語版 <https://wcm-cce.cldnet.analog.com/media/jp/training-seminars/tutorials/MT-001_jp.pdf>

**データシート**

- [9] 浜松ホトニクス, データシート「Si APD S8664 シリーズ（短波長タイプ APD）」, Cat. No. KAPD1012J07, 2026年2月. <https://www.hamamatsu.com/content/dam/hamamatsu-photonics/sites/documents/99_SALES_LIBRARY/ssd/s8664_series_kapd1012j.pdf>（英語版 KAPD1012E）
- [11] Excelitas Technologies, *C30902EH and C30921EH Low Noise Reach-Through Avalanche Photodiodes*, datasheet Rev. 2022.02. <https://www.excelitas.com/sites/default/files/assets/product/document/24781.pdf>
- [12] Analog Devices, *AD8065/AD8066 High Performance, 145 MHz FastFET Op Amps*, datasheet Rev. L, Jan. 2019. <https://www.analog.com/media/en/technical-documentation/data-sheets/AD8065_8066.pdf>

**LTspice の使い方（ADI 公式の技術記事）**

- [15] G. Alonso, "LTspice: Integrating Noise Over a Bandwidth," Analog Devices, Technical Article, Dec. 2013. <https://www.analog.com/en/resources/technical-articles/ltspice-integrating-noise-over-a-bandwidth.html>
- [16] 石井 聡, 「TNJ-049：LTspiceでアクティブ・フィルタのノイズ解析（前編）」, アナログ・デバイセズ, 2019年3月. <https://www.analog.com/jp/lp/003/jp-web-lab/tnj-049.html>
- [17] Analog Devices, "Automating LTspice .NOISE Measurements with .STEP and .MEAS Directives: Part 2 of 3," EngineerZone Spotlight, Dec. 2025. <https://ez.analog.com/ez-blogs/b/engineerzone-spotlight/posts/automating-ltspice-noise-measurements-with-step-and-meas-directives---part-2-of-3>

**物理定数**

- [14] NIST, *CODATA Internationally Recommended 2018 Values of the Fundamental Physical Constants*. <https://physics.nist.gov/cuu/Constants/>
