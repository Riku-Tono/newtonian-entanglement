# ニュートン重力と量子もつれの対数発散

[**v1.0.0**](https://github.com/Riku-Tono/newtonian-entanglement/releases/tag/v1.0.0) [![DOI 10.5281/zenodo.25857766](https://zenodo.org/badge/DOI/10.5281/zenodo.25857766.svg)](https://doi.org/10.5281/zenodo.25857766) · [全バージョン共通DOI](https://doi.org/10.5281/zenodo.25857765)

[English](README.md) · **日本語** · [第II部のPDF](ja/output/pdf/phase.pdf) · [再現用ZIP](releases/entanglement-repro-ja.zip?raw=true) · [SHA-256](releases/SHA256SUMS.txt)

初めにもつれていない二粒子を、ニュートン引力のもとで時間発展させます。各粒子の波束の位置、運動量、重みをそろえても、**位相だけで、後のもつれの増え方をどこまで変えられるでしょうか。**

[第II部の改訂稿](ja/multiscale/phase.md)では、対数発散の係数として **0から1までのすべての値** を実現できる波束配置を構成します。初期状態の古典極限は、どの位相でも同じ標準ガウス分布です。

> 2027年1月1日付の研究稿です。専門家による査読、形式検証、先取性の確認は未実施です。付属コードで再現できるのは有限模型と古典軌道などの検算です。

## 何を固定し、何を変えたか

三次元で区別できる二粒子を考え、各質量と重力定数を1とします。短距離補正を加えず、純粋な積状態から始めます。無次元のプランク定数を $h$、時刻 $t$ における粒子1の縮約状態のフォン・ノイマンエントロピーを $S_1(h,t)$ ビットとします。

$$
c=\lim_{h\downarrow 0}\frac{S_1(h,t)}{\log_2(1/h)}.
$$

- **固定するもの**　正の時刻 $t$ を一つ選びます。その時刻に合わせて、各 $h$ で使う波束中心と規格化前の等しいラベル重みを決め、すべての目標値で共用します。
- **変えるもの**　目標値 $c$ と $h$ に応じて、各粒子の波束の位相だけを選びます。初期状態は積のままです。
- **結果**　第II部 §8 の式 (11) では、この配置で実現できる極限値の集合が $[0,1]$ になります。初期Husimi確率の全変動距離はどの二つの位相選択の間でも $O(h^\infty)$ です。有限の $h$ では分布に差があり得ます。

係数0から分かるのは $S_1=o(\log_2(1/h))$ までです。もつれが有界かどうかは別の問いです。この構成は観測時刻に依存し得ます。六体での同じ結論や、発散の閾値が計算不能であることは主張していません。

## 数値検算を再現する

ZIPを展開し、[reproduce.py](reproduce.py) のあるディレクトリで実行します。確認環境は **Python 3.14.11、NumPy 2.5.5、SciPy 1.18.1** です。依存パッケージは [requirements.txt](requirements.txt) で固定しています。インストール後の計算に外部データや通信は不要です。

**Windows · PowerShell**

```powershell
py -3.14 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -B reproduce.py
```

**macOS · Linux**

```bash
python3.14 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -B reproduce.py
```

最後に `PASS  3/3` と表示されれば、3本の内部検査と参照出力の照合が完了しています。数値は丸め誤差を許して比較します。検査を無効にする `-O` は使用しないでください。

| 検算コード | 確認する例 | 参照出力 |
|---|---|---|
| [有限模型](multiscale/finite_checks.py) | 法127の一様入力で、位相一定なら0ビット、粒子1に二次位相を加えると6.988685ビット | [全出力](multiscale/finite-results.txt) |
| [検証ノートの計算](log/verification/entropy_checks.py) | 六体の短時間評価、古典流の変分、円軌道、有限行列の位相平均 | [全出力](log/verification/entropy-results.txt) |
| [独立計算](review/independent_checks.py) | 古典流を複素ステップ微分で再計算し、位相平均を別法で0.5469854933と確認 | [全出力](review/independent-results.txt) |

有限模型は $(x,y)\mapsto(x+y,x-y)$ という写像で位相の効果を切り分けます。ランダム位相はシード `20270101` で各サイズ32回です。表のビット値と連続系の係数 $c$ は異なる量です。プログラムは量子ニュートン系の時間発展や $h\to0$ の極限を直接計算しません。

## 研究稿の読み方

| 読みたい内容 | 資料 |
|---|---|
| 位相だけで係数を変える構成 | [第II部](ja/multiscale/phase.md) · [PDF](ja/output/pdf/phase.pdf) · [改訂箇所と全体像](ja/multiscale/README.md)。§1 に定理、§8 に主証明、§9 に別の配置での比較定理があります。 |
| 尺度ごとの情報量から分かる上下界と典型的な位相 | [第I部](ja/multiscale/law.md)。局所的な時間発展の評価には検証ノートを使います。 |
| 二体と六体の仮定、反例、短時間の評価 | [検証ノート](ja/log/verification/entropy-audit.md) · [PDF](ja/log/verification/entropy-audit.pdf) · [独立点検と補足](ja/review/audit-review.md) |
| 六体の発散速度と計算不能性の関係 | [文献調査](ja/literature.md) · [ガウス古典極限に関する補足計算](ja/rate-note.md) |

英訳と日本語原稿の解釈が分かれる場合は、日本語原稿を参照してください。
