# LTspice 用 APD 雑音モデルの解説

**対象**: Si APD（浜松ホトニクス S8664-55 の Typ. 値）を LTspice の `.noise` 解析で扱うためのサブサーキット `APD_S8664_55`。逆バイアス電圧と温度から増倍率 M を計算する。

**関連資料**: `../APD_TIA_ノイズ解析.md`（回路全体のノイズ解析）。式とパラメータの出典番号 **[n]** はその資料と共通で、末尾の参考文献に対応する。

**改訂**: 2026-11-29、S8664-55 版を追加した（M の電圧・温度依存を含む）。2026-12-06、B ソース版の検証結果を 3.4 節に追記した。以前の S12023-05 版（`APD_S12023-05.lib`）も参考として残している。

---

## 1. ファイル構成

```
ノイズ/ltspice/
├─ APD_S8664-55.lib          APD モデル本体（サブサーキット APD_S8664_55、M(V,T) 付き）
├─ APD_S8664-55.asy          回路図用シンボル（ピン K / A / OPT）
├─ APD_S12023-05.lib / .asy  旧版（S12023-05、M は固定値）。参考として残す
├─ OPAMP_1POLE_NOISE.lib     比較用の単一極オペアンプ（AD8065 の値、雑音源付き）
├─ OPAMP_1POLE_NOISE.asy     比較用オペアンプのシンボル（ピン INP / INN / OUT）
├─ APD_TIA.asc               APD ＋ TIA の回路図（LTspice の GUI で開く）
├─ APD_TIA_testbench.cir     APD ＋ TIA のテスト用ネットリスト（APD_TIA.asc と同じ回路）
├─ expected.py               テストベンチの期待値を計算する Python スクリプト
├─ APD_S8664-55_B.lib / .asy B ソース版（雑音の書き方を NMODE 0〜6 で切り替える検証用）
├─ APD_TIA_B.asc             B ソース版の回路図（NMODE を .step で掃引）
├─ APD_TIA_testbench_B.cir   B ソース版のネットリスト
├─ APD_TIA_testbench_PDC.cir 光量（PDC、V(OPT) の DC 値）を誤ったときの確認用
├─ expected_B.py / expected_PDC.py  上の 2 つの期待値
├─ BG_source_noise_test.cir  APD を使わない最小の B / G 比較回路
├─ APD_B_source_test.md      B ソース版の検証手順と結果
└─ APD_LTspice_model_guide.md   本資料
```

SPICE ファイルのコメントは英語（ASCII のみ）で書いている。LTspice のバージョンによっては日本語コメントが文字化けするためである。

---

## 2. なぜ専用モデルが必要か

LTspice の標準ダイオードモデルに含まれる雑音は、通常のショット雑音 2qI だけである。APD に特有の次の 3 点は表現できない。

- **増倍**: 光電流とバルク暗電流が M 倍される。
- **過剰雑音**: 増倍過程の揺らぎで、雑音がさらに F 倍される。
- **電圧・温度依存**: M が逆バイアス電圧と温度で大きく変わる。

浜松ホトニクスの技術資料 [10]（式 2-2）は、APD の雑音電流を次の式で表している。

$$I_n^2 = 2q\,(I_L + I_{dg})\,B\,M^2 F + 2q\,I_{ds}\,B \quad [10]$$

この式と、M の電圧・温度依存を SPICE で再現するのが本モデルの目的である。

---

## 3. モデルの中身

### 3.1 等価回路

```
            K (カソード)
            │
   ┌────────┼────────┬─────────┬──────────┐
   │        │        │         │          │
 Bsig      Gn1      Gn2        Cd        Dpn
 信号＋    増倍      表面      端子間    接合
 暗電流    ショット  暗電流    容量      ダイオード
 (DC/AC)   雑音      雑音      80 pF     (順方向用)
   │        │        │         │          │
   └────────┼────────┴─────────┴──────────┘
            │
            A (アノード)

   OPT ──[Ropt 1 GΩ noiseless]── GND     V(OPT) [V] = 光パワー [W]
   n1 ──[Rn1 1 Ω]── GND    ← Gn1 用の雑音源（熱雑音 √(4kT) V/√Hz）
   n2 ──[Rn2 1 Ω]── GND    ← Gn2 用の雑音源
   mon_gain, mon_f         ← M と F を確認するためのモニタ電圧（.op で表示）
```

### 3.2 増倍率の計算（VR、TA → GAIN）

Musienko の実験式 [18] で、逆バイアス電圧 VR から M を計算する。温度 TA の影響は、降伏電圧の温度係数 0.78 V/℃ [9] で V_B をずらして表す。

$$V_B(T_A) = V_{B25} + 0.78\,(T_A - 25), \qquad M = \frac{b}{a\left(e^{\,b\,(V_B - V_R)} - 1\right)} \quad [9][18]$$

```spice
.param VBT={VB25 + DVBDT*(TA-25)}
.param GAIN={BM/(AM*(exp(BM*(VBT-VR)) - 1))}
```

- **パラメータ値**: V_B25 = 433.26 V、a = 3.07×10⁻⁴ V⁻¹、b = 1.69×10⁻² V⁻¹。同じ浜松の 5×5 mm APD である S8148（CMS ECAL 用 [20]）のフィット値 [18] を使っている（**仮定**）。この仮定の妥当性は、解析資料 §3.4 で確認している。
- **代表的な値**（25 ℃）:

| VR | 360 V | 389.33 V | 405 V | 415.33 V | 425 V |
|---|---|---|---|---|---|
| M | 22 | 50 | 90 | 156 | 367 |

- **温度の影響**（VR = 389.33 V）: 0 ℃ では M = 108、40 ℃ では M = 35 になる。
- **適用範囲**: 実験式が測定値をよく表すのは M ≈ 20〜300 である [18]。

**M を電圧ノードではなくパラメータ VR から計算する理由**: 雑音の大きさ（G ソースのゲイン）はパラメータでしか決められない（§3.4）。そのため、信号と雑音で同じ M を使うには、M をパラメータで決める必要がある。

テストベンチでは `.param VR=389.33` を HV 電源（`Vhv = {VR}`）と APD（`VR={VR}`）の両方に使って値を一致させている。バイアス抵抗 R_b での電圧降下（APD 電流 125 nA × 10 kΩ = 1.25 mV）は無視している。

### 3.3 信号電流と暗電流（Bsig）

```spice
Bsig K A I=R0*GAIN*V(OPT) + IDS + IDG*GAIN
```

光電流は I_L·M = R0·P·M [10]、暗電流は I_D = I_ds + I_dg·M [11] で表される。B ソースの電流は K から A の向きに流れる。これは逆バイアス時の APD の電流の向きと同じである。

**OPT ピン**は、光パワーを電圧で表すための入力である（1 V = 1 W）。

- **DC**: 入射光パワーを与える（例: `10n` = 10 nW）。
- **AC**: `AC 1` を与えると、V(out)/V(OPT) が光から電圧への変換利得 [V/W] になる。

### 3.4 雑音の注入方法（Gn1、Gn2）

LTspice には「指定した大きさの白色雑音電流源」という部品がない。そこで、**1 Ω 抵抗の熱雑音**を種にして、線形の電圧制御電流源（G ソース）で必要な大きさの電流に換算する。

1 Ω 抵抗の開放端の熱雑音電圧 [3]:

$$e_{n1} = \sqrt{4kT \cdot 1\,\Omega} = 1.287 \times 10^{-10}\ \mathrm{V/\sqrt{Hz}} \quad (T = 300.15\ \mathrm{K})$$

G ソースの伝達コンダクタンスを、目標の雑音電流 ÷ e_n1 に設定する。

$$g_{n1} = \frac{\sqrt{2q(R0\cdot P_{DC} + I_{dg})\,M^2 F}}{\sqrt{4kT}}, \qquad g_{n2} = \frac{\sqrt{2q\,I_{ds}}}{\sqrt{4kT}}$$

```spice
.param GN1={sqrt(2*QE*(R0*PDC + IDG)*GAIN*GAIN*FX)/EN1}
Rn1 n1 0 1
Gn1 K A n1 0 {GN1}
```

**この方法で雑音だけが加わる理由**

- Rn1 には直流電流が流れないので、V(n1) の DC 値は 0 である。
- そのため、Gn1 は動作点（.op）にも信号経路にも影響しない。
- `.noise` 解析では、Rn1 の熱雑音が g 倍されて APD と並列の電流雑音として現れる。

**光量パラメータ PDC**: G ソースのゲインは定数なので、ショット雑音の大きさはパラメータ PDC で決まる。テストベンチでは `.param P=10n` を、Vopt の DC 値と XAPD の `PDC` の両方に使っている。

> **B ソースでもよいか（2026-12 に LTspice で確認）**: 雑音の注入は B ソースでも書ける。B ソース版モデル `APD_S8664-55_B.lib` で 7 通りの書き方（G ソース、B ソース × 定数、sqrt()、ノード電圧との積、V(OPT) を含む式など）を比べた結果、LTspice の `.noise` 解析の出力雑音は全周波数で G ソースと完全に一致した（10 kHz で 209.72 nV/√Hz、積分値 737.95 µV）。詳細は `APD_B_source_test.md` を参照。
>
> 最初の版で APD 雑音が出なかった原因は、B ソースの書き方ではない。最有力の候補は、テストベンチで V(OPT) の DC 値を与えていなかったことである。`.noise` 解析は動作点（DC）で線形化するので、B ソースの雑音は V(OPT) の DC 値で決まる。一方、信号の大きさ（AC）は DC 値に関係しない。そのため、DC 値が 0 だと信号は正しく、雑音だけが消える。旧テストベンチは残っていないため、この原因は確定していない。
>
> **B ソースと G ソースの使い分け**
>
> | | B ソース（V(OPT) を含む式） | G ソース（定数利得、本モデル） |
> |---|---|---|
> | 雑音の大きさを決めるもの | V(OPT) の DC 値（動作点） | パラメータ PDC |
> | 光量を変えたとき | 自動で追従する | PDC も変える必要がある |
> | 典型的な失敗 | Vopt に DC 値を書き忘れる → 雑音が I_dg 分だけになる | PDC を据え置く → 雑音が古い光量のまま |
>
> どちらの失敗でも S/N は良く見える（光 100 nW・M = 50 で約 +2.7〜3.1 dB）。本モデルは、雑音の大きさがパラメータで明示される G ソースを標準とし、テストベンチでは `.param P` を Vopt と PDC の両方に使って誤りを防いでいる。確認用に `APD_TIA_testbench_PDC.cir` を用意した。

### 3.5 過剰雑音係数（FX）と k

McIntyre の式 [1]（浜松ホトニクス技術資料 [10] の式 2-3）:

$$F(M) = k\,M + (1-k)\left(2 - \frac{1}{M}\right) \quad [1][10]$$

S8664 シリーズの過剰雑音指数は x = 0.2（λ = 420 nm、M = 50）[9] で、F ≈ M^x である [10]。モデル内では、M = MSPEC（= 50）で両方の式が一致するように k を計算する。

```spice
.param KION={(pow(MSPEC,X) - (2-1/MSPEC))/(MSPEC - (2-1/MSPEC))}   ; = 0.0043
.param FX={KION*GAIN + (1-KION)*(2-1/GAIN)}
```

M を変えると F も McIntyre の式に沿って変わる（例: M = 50 で 2.19、M = 156 で 2.66）。

### 3.6 その他の要素

| 要素 | 内容 | 出典 / 理由 |
|---|---|---|
| Cd | 端子間容量 80 pF（M = 50 での値。電圧依存は入れていない） | [9] |
| Dpn | 順方向にバイアスされた場合の振る舞い用の接合ダイオード（Is = 1 fA） | モデル上の便宜 |
| Ropt | OPT ノードが浮かないための 1 GΩ。`noiseless` 指定で雑音を出さない | モデル上の便宜 |
| Vmg、Vmf | M と F の値をそれぞれ電圧として出すモニタ（`V(xapd:mon_gain)`、`V(xapd:mon_f)`） | 確認用 |
| QE、KB | 電気素量、ボルツマン定数（CODATA 2018） | [14] |

---

## 4. パラメータ一覧

| パラメータ | 意味 | 既定値 | 出典 / 区分 |
|---|---|---|---|
| VR | APD にかかる逆バイアス電圧 [V] | 389.33（25 ℃ で M = 50） | 使用条件 |
| TA | APD の温度 [℃] | 25 | 使用条件 |
| PDC | ショット雑音の計算に使う DC 光パワー [W]（V(OPT) の DC 値と一致させる） | 10 nW | 使用条件 |
| R0 | 受光感度（M = 1）[A/W] | 0.24 | [9] λ = 420 nm |
| X | 過剰雑音指数 x | 0.2 | [9] λ = 420 nm、M = 50 |
| MSPEC | データシートで x、I_D、C_t が規定されている増倍率 | 50 | [9] |
| IDS | 表面暗電流（増倍されない） | 2.5 nA | **仮定**: [9] の I_D = 5 nA の半分 |
| IDG | バルク暗電流（増倍される） | 50 pA | **仮定**: I_D の半分 ÷ MSPEC |
| CD | 端子間容量 | 80 pF | [9] |
| VB25、AM、BM | Musienko 式のパラメータ V_B（25 ℃）、a、b | 433.26 V、3.07e-4、1.69e-2 | [18]（S8148 の値を流用、**仮定**） |
| DVBDT | 降伏電圧の温度係数 [V/℃] | 0.78 | [9] |
| TK | 雑音発生用抵抗の温度 [K] | 300.15 | LTspice の既定値（27 ℃） |

---

## 5. 使い方

### 5.1 回路図（GUI）で動かす：APD_TIA.asc

1. `ltspice/` フォルダのファイルを同じフォルダに置いたまま、LTspice で `APD_TIA.asc` を開く。
2. 回路図の左下にある 3 つのパラメータで条件を変える。
   - `.param P=10n`: 光量（λ = 420 nm）
   - `.param VR=389.33`: 逆バイアス
   - `.param TA=25`: 温度
3. Run を押すと `.noise` が実行される。

```
 Vhv({VR})─[Rb 10k]─┬─ k ──────┐
                    Cbyp 10n   APD (XAPD: VR, TA, PDC)  ← OPT ← Vopt ({P} AC 1)
                    GND         │ A
                                ├── inm ──┬──[Rf 100k]──┬── out
                              Cstray     ├──[Cf 2p]────┤
                              0.5p       └─(−) XU1 ────┘
                                GND        (+)─GND
```

- **結果の確認**:
  - 出力雑音密度: `V(onoise)`
  - 入力換算雑音: `V(inoise)` [16]。入力源が光（Vopt）なので NEP [W/√Hz] になる。
  - 帯域内の RMS 値: トレース名を Ctrl + クリックすると表示される [15][16]。
  - `.meas NOISE` の結果（`vn_total`、`nep_10k`、`onoise_10k`）[17]: SPICE Error Log（Ctrl + L）に出る [15]。
- **解析の切り替え**: LTspice は一度に 1 種類の解析しか実行できない。`.ac` や `.op` を使うときは、そのテキストを SPICE directive に切り替え、`.noise` をコメントに戻す。
- **M と F の確認**: `.op` を実行すると、`V(xapd:mon_gain)` が M、`V(xapd:mon_f)` が F として表示される。

### 5.2 バイアス電圧・温度を振る

- **バイアス電圧**: `.step param VR list 360 389.33 405 415.33 425` を有効にすると、M = 22〜367 の範囲で雑音を比較できる。
- **温度**: `.step param TA list 0 25 40` とすると、同じ電圧で温度だけを変えたときの M の変化（ゲインドリフト）を確認できる。

### 5.3 自分の回路図で使う

1. `APD_S8664-55.asy` と `APD_S8664-55.lib` を、回路図（.asc）と同じフォルダに置く。
2. 部品を配置するとき（F2）、フォルダを指定して `APD_S8664-55` を選ぶ。
3. ピンを次のようにつなぐ。
   - **K**: バイアス抵抗経由で高電圧に
   - **A**: TIA の反転入力に
   - **OPT**: 光源の電圧源に
4. SpiceLine を `VR={VR} TA={TA} PDC={P}` とし、`.param` で値を与える。HV 電源の値も `{VR}` にする。

### 5.4 AD8065 の実モデルに置き換える

XU1（単一極モデル）を、ADI 提供の AD8065 SPICE モデルに置き換えると、より実機に近い結果になる。

- 手順はテストベンチ内のコメントのとおり。
- ピン順と電源ピンは、モデルファイルの `.subckt` 行に合わせる。

---

## 6. 期待値（このモデルが正しく動いているかの確認用）

テストベンチと同じ条件を Python の計算モデル（`expected.py`）で計算した値。

**共通条件**: P = 10 nW（λ = 420 nm）、R_f = 100 kΩ、C_f = 2 pF、単一極オペアンプ（1/f 雑音なし）、HV リップルなし、積分範囲 1 Hz〜1 GHz。APD のカソードが R_b ∥ C_bypass を通して接地されていることによる分流も含めて計算している。

| VR / TA | M | F | `.op` の V(out) | onoise_10k | nep_10k | vn_total |
|---|---|---|---|---|---|---|
| **389.33 V / 25 ℃** | **50.0** | **2.19** | **−12.50 mV** | **209.7 nV/√Hz** | **176.1 fW/√Hz** | **737.9 µV** |
| 360 V / 25 ℃ | 22.5 | 2.04 | −5.76 mV | 98.5 nV/√Hz | 184.1 fW/√Hz | 708.5 µV |
| 405 V / 25 ℃ | 89.9 | 2.37 | −22.28 mV | 386.9 nV/√Hz | 180.7 fW/√Hz | 822.1 µV |
| 415.33 V / 25 ℃ | 155.5 | 2.66 | −38.36 mV | 705.7 nV/√Hz | 190.5 fW/√Hz | 1053.0 µV |
| 425 V / 25 ℃ | 367.5 | 3.57 | −90.28 mV | 1930.8 nV/√Hz | 220.7 fW/√Hz | 2263.4 µV |
| 389.33 V / 0 ℃ | 107.7 | 2.45 | −26.64 mV | 470.1 nV/√Hz | 183.3 fW/√Hz | 874.3 µV |
| 389.33 V / 40 ℃ | 35.3 | 2.12 | −8.89 mV | 148.6 nV/√Hz | 176.9 fW/√Hz | 719.2 µV |

基準条件（1 行目）の積分値の内訳:

| 要因 | µV rms |
|---|---|
| オペアンプ e_n（e_n·C 雑音） | 700.0 |
| APD 増倍成分 | 229.1 |
| R_f の熱雑音 | 45.4 |
| APD 表面暗電流 | 3.1 |
| R_b | 1.1 |
| オペアンプ i_n | 0.07 |

LTspice の結果がこれらと数 % 以内で一致すれば、モデルは意図どおりに動いている。`.noise` の結果では各素子の寄与を個別に表示できる。Gn1 の寄与は Rn1 の雑音として表示される。

### LTspice での確認結果

- **S12023-05 版**（2026-11-22、LTspice 24.1.0 for Windows）: vn_total 1826.4 µV（期待値 1826.7 µV）、nep_10k 159.92 fW/√Hz（同 159.92）、onoise_10k 799.45 nV/√Hz（同 799.61）。いずれも 0.02 % 以内で一致し、雑音の注入方法と TIA の伝達関数が正しいことを確認した。
- **S8664-55 版**（2026-11-29、LTspice 24.1.0 for Windows、`APD_TIA.asc`、基準条件）:

| 項目 | LTspice | 期待値（上の表） | 差 |
|---|---|---|---|
| vn_total | 737.94 µV rms | 737.95 µV rms | 0.00 % |
| nep_10k | 176.14 fW/√Hz | 176.14 fW/√Hz | 0.00 % |
| onoise_10k | 209.72 nV/√Hz | 209.72 nV/√Hz | 0.00 % |

各雑音源（Rn1、Rn2、Rf、Rne、Rni、Rb）の寄与も、1 Hz〜100 MHz の全周波数で比が 1.0000 になった。これにより、M(V) の計算を含む S8664-55 モデルが正しく動いていることを確認した。

> 最初の期待値はカソードを完全な AC 接地として計算していたため、LTspice と 0.4〜0.75 % ずれた。C_bypass（10 nF）経由で APD 電流の一部が C_d に還流する分流を計算に加えたところ、上のとおり一致した。

---

## 7. 制限事項

| 項目 | 内容 |
|---|---|
| ゲイン−電圧特性 | S8148 のフィット値 [18] を流用している。個体差があるので、精度が必要なら実測してフィットし直す。 |
| 実験式の適用範囲 | M ≈ 20〜300 [18] |
| バイアスの変化 | M はパラメータ VR から計算する。R_b の電圧降下や HV のリップルによる M の変調は含まない。 |
| 端子間容量の電圧依存 | 固定値 80 pF（M = 50 のときの値）[9] |
| 時間領域の雑音 | `.noise` 解析専用。`.tran` には雑音が出ない。 |
| APD 自体の周波数特性 | 遮断周波数 40 MHz [9] はモデル化していない。TIA 帯域（約 1 MHz）より十分高いので、今回の用途では影響は小さい。 |
| 暗電流の内訳 | 表面成分とバルク成分の比率は仮定（データシートには合計値のみ記載）。 |
| 温度 | TA は M（V_B）にだけ反映される。暗電流の温度依存は含まない。熱雑音の温度は TK と `.temp` で別に指定する。 |

---

## 参考文献（`APD_TIA_ノイズ解析.md` と共通の番号）

- [1] R. J. McIntyre, "Multiplication noise in uniform avalanche diodes," *IEEE Trans. Electron Devices*, vol. ED-13, no. 1, pp. 164–168, 1966. doi: [10.1109/T-ED.1966.15651](https://doi.org/10.1109/T-ED.1966.15651)
- [3] J. B. Johnson, "Thermal agitation of electricity in conductors," *Phys. Rev.*, vol. 32, pp. 97–109, 1928. doi: [10.1103/PhysRev.32.97](https://doi.org/10.1103/PhysRev.32.97)
- [9] 浜松ホトニクス, データシート「Si APD S8664 シリーズ（短波長タイプ APD）」, Cat. No. KAPD1012J07, 2026年2月. <https://www.hamamatsu.com/content/dam/hamamatsu-photonics/sites/documents/99_SALES_LIBRARY/ssd/s8664_series_kapd1012j.pdf>
- [10] 浜松ホトニクス, 技術資料「Si APD」, Cat. No. KAPD9007J02, 2025年2月. <https://www.hamamatsu.com/resources/pdf/ssd/si-apd_kapd9007j.pdf>
- [11] Excelitas Technologies, *C30902EH and C30921EH Low Noise Reach-Through Avalanche Photodiodes*, datasheet Rev. 2022.02. <https://www.excelitas.com/sites/default/files/assets/product/document/24781.pdf>
- [12] Analog Devices, *AD8065/AD8066 High Performance, 145 MHz FastFET Op Amps*, datasheet Rev. L, Jan. 2019. <https://www.analog.com/media/en/technical-documentation/data-sheets/AD8065_8066.pdf>
- [14] NIST, *CODATA Internationally Recommended 2018 Values of the Fundamental Physical Constants*. <https://physics.nist.gov/cuu/Constants/>
- [15] G. Alonso, "LTspice: Integrating Noise Over a Bandwidth," Analog Devices, Technical Article, Dec. 2013. <https://www.analog.com/en/resources/technical-articles/ltspice-integrating-noise-over-a-bandwidth.html>
- [16] 石井 聡, 「TNJ-049：LTspiceでアクティブ・フィルタのノイズ解析（前編）」, アナログ・デバイセズ, 2019年3月. <https://www.analog.com/jp/lp/003/jp-web-lab/tnj-049.html>
- [17] Analog Devices, "Automating LTspice .NOISE Measurements with .STEP and .MEAS Directives: Part 2 of 3," EngineerZone Spotlight, Dec. 2025. <https://ez.analog.com/ez-blogs/b/engineerzone-spotlight/posts/automating-ltspice-noise-measurements-with-step-and-meas-directives---part-2-of-3>
- [18] Yu. Musienko, "New empirical expression for APD gain versus voltage dependence," poster, INSTR-17, Novosibirsk, 2017. <https://indico.inp.nsk.su/event/8/contributions/1656/>
- [20] K. Deiters et al., "CMS ECAL APD quality assurance facility," 6th Workshop on Electronics for LHC Experiments (LEB 2000). <https://ph-collectif-lecc-workshops.web.cern.ch/LEB01_Book/LEB00_Book/rad/singovski.pdf>
