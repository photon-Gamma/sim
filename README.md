# APD + TIA 読み出しノイズ・S/N 解析一式

| ファイル | 内容 |
|---|---|
| `APD_TIA_ノイズ解析.md` | 連続光に対するノイズ解析と S/N（雑音源・ゲイン・出典） |
| `APD_TIA_パルスSN解析.md` | 光子 1 個（デルタ入力）に対するパルス S/N（増倍率・帯域・APD 容量 5 pF の比較） |
| `noise_calc.py` | 連続光のノイズ・S/N 計算（図 1〜7 を出力） |
| `pulse_snr.py` | 光子 1 個のパルス S/N 計算（図 8〜10 を出力） |
| `cd_compare.py` | APD 容量 80 pF / 5 pF の比較（図 11 を出力） |
| `tia_gain_plots.py` | C_d・C_f ごとの TIA 回路ゲインとノイズゲイン（`images/tia_gain/` に出力） |
| `module_view.py` | モジュールレベル評価の追加計算：単体評価とモジュール評価の S/N 比較（図 12）、雑音注入で光量の与え方を誤ったときの S/N（図 13）、発表用の TIA ゲイン図（図 14） |
| `pulse_slide_fig.py` | 発表用の光子 1 個の S/N 図と出力波形（図 15・16、`pulse_snr.py` を読み込む） |
| `bw_slide_fig.py` | 発表用：回路の帯域（C_f、GBW）と光子 1 個の S/N（図 17、`pulse_snr.py` を読み込む） |
| `bw_gbw_tied_fig.py` | 発表用：GBW ごとに C_f を位相余裕 60° に合わせて帯域を伸ばしたときの光子 1 個の S/N と波形（図 19） |
| `bw_gbw_tied_cd.py` | 上の計算の C_d 80 pF と 5 pF の比較（図 20） |
| `rf_sweep.py` / `rf_sweep_fig.py` | 付録：信号ゲイン R_f（10〜500 kΩ）と光子 1 個の S/N。C_d 5 pF、帯域 1 MHz（図 21、`rf_sweep.json`） |
| `zt_gbw10.py` | 信号ゲイン・開ループゲイン・ノイズゲイン（R_f 100 kΩ、GBW 10 MHz、図 22） |
| `apd_fc_fig.py` | S8664 シリーズの遮断周波数と CR 時定数の比較（図 23） |
| `noise_bw_fig.py` | 雑音の周波数依存性と帯域による S/N の最大（C_d 5 pF、図 24、`noise_bw.json`） |
| `input_noise_fig.py` | 入力換算の雑音電流密度（電流性 vs e_n·C 雑音、コーナー周波数、図 25） |
| `module_view.py` の図 18 | ノイズゲインと APD 容量（発表用） |
| `images/` | 図 1〜25。`fig1_noise_block.drawio` は図 1（ノイズのブロック図）の draw.io 版で、編集できる |
| `images/tia_gain/` | TIA 回路ゲイン・ノイズゲインの図（C_d 2 通り × C_f 7 通りの個別図 14 枚と、C_d ごとのまとめ図 2 枚） |
| `ltspice/` | LTspice 用 APD モデル（S8664-55、S12023-05）、オペアンプモデル、回路図 `APD_TIA.asc`、テストベンチ、期待値スクリプト、モデル解説 |
| `ltspice/APD_B_source_test.md` | B ソース版 APD モデル（`APD_S8664-55_B.lib`、NMODE 0〜6）で、B ソースの雑音が出なかった原因を切り分けた手順と結果（7 通りすべて G ソースと一致）。回路図 `APD_TIA_B.asc`、ネットリスト `APD_TIA_testbench_B.cir`。光量の与え方を誤ったときの確認用 `APD_TIA_testbench_PDC.cir` |

実行環境: Python 3、numpy、matplotlib（日本語フォント: Noto Sans JP / Hiragino Sans / Noto Sans CJK JP / Yu Gothic / Meiryo のいずれか）。
各スクリプトは、このフォルダをカレントディレクトリにして実行する（`cd_compare.py` と `pulse_slide_fig.py` は `pulse_snr.py` を読み込む）。
