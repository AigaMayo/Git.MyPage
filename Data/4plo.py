import pandas as pd
import matplotlib.pyplot as plt

# --- 設定（ここを変更してください） ---
csv_path = 'E:\\Local.E\\102125.3.csv'  # CSVファイルのパス
n = 1  # 横軸に使う列番号（1列目は1, 2列目は2...）
m_list = [31, 32, 33, 34]  # 縦軸に使う列番号
custom_labels = ["FcwS", "FcwC", "FccwS", "FccwC"]
# --------------------------------------

# CSVを読み込み
try:
    df = pd.read_csv(csv_path)
except FileNotFoundError:
    print(f"エラー: ファイルが見つかりません: {csv_path}")
    exit()

# 列数チェック (省略しない)
num_columns = len(df.columns)
if not (1 <= n <= num_columns):
    raise ValueError(f"n={n} は、CSVの列数 {num_columns} に収まりません。")
for m in m_list:
    if not (1 <= m <= num_columns):
        raise ValueError(f"m={m} は、CSVの列数 {num_columns} に収まりません。")

# x軸データ
x = df.iloc[:, n - 1]

# --- 変更箇所: 1つのグラフを作成 ---
# fig: グラフ全体, ax: 描画領域
fig, ax = plt.subplots(figsize=(10, 6))

# 4つのデータセットを一つのaxにプロット
# m_listとcustom_labelsの順序 [31, 32, 33, 34] のままプロットします
for m, label in zip(m_list, custom_labels):
    y = df.iloc[:, m - 1]
    
    # ax.plot() を呼び出し
    ax.plot(x, y, label=label)

# グラフの設定
ax.set_xlabel("Time counter")
ax.set_ylabel("Mismatch-Values")
ax.set_title("Mismatch-Values (F-components) vs. Time counter")

# 凡例を表示して、どの線がどのデータか識別できるようにする
ax.legend() 
ax.grid(True)
# --------------------------------------

plt.tight_layout()
plt.show()