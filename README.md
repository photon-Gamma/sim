# APD + TIA 読み出しノイズ・S/N 解析一式

| ファイル | 内容 |
|---|---|
| `APD_TIA_ノイズ解析.md` | 連続光に対するノイズ解析と S/N（雑音源・ゲイン・出典） |
| `APD_TIA_パルスSN解析.md` | 光子 1 個（デルタ入力）に対するパルス S/N（増倍率・帯域・APD 容量 5 pF の比較） |
| `noise_calc.py` | 連続光のノイズ・S/N 計算（図 1〜7 を出力） |
| `pulse_snr.py` | 光子 1 個のパルス S/N 計算（図 8〜10 を出力） |
| `cd_compare.py` | APD 容量 80 pF / 5 pF の比較（図 11 を出力） |
| `tia_gain_plots.py` | C_d・C_f ごとの TIA 回路ゲインとノイズゲイン（`images/tia_gain/` に出力） |
| `images/` | 図 1〜11。`fig1_noise_block.drawio` は図 1（ノイズのブロック図）の draw.io 版で、編集できる |
| `images/tia_gain/` | TIA 回路ゲイン・ノイズゲインの図（C_d 2 通り × C_f 7 通りの個別図 14 枚と、C_d ごとのまとめ図 2 枚） |
| `ltspice/` | LTspice 用 APD モデル（S8664-55、S12023-05）、オペアンプモデル、回路図 `APD_TIA.asc`、テストベンチ、期待値スクリプト、モデル解説 |

実行環境: Python 3、numpy、matplotlib（日本語フォント: Noto Sans JP / Hiragino Sans / Noto Sans CJK JP / Yu Gothic / Meiryo のいずれか）。
各スクリプトは、このフォルダをカレントディレクトリにして実行する（`cd_compare.py` は `pulse_snr.py` を読み込む）。
