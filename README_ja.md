# ニュートン重力と量子もつれの対数発散

**日本語** · [English](README.md) · [第II部 PDF](ja/output/pdf/phase.pdf) · [第III部 PDF](ja/output/pdf/noise.pdf) · [再現用ZIP](releases/entanglement-repro-ja.zip?raw=true) · [SHA-256](releases/SHA256SUMS.txt)

初めにもつれていない二粒子が、ニュートン引力のもとでどれだけもつれるかを調べます。初期波束の位置、運動量、重みをそろえたまま、**位相だけで、もつれの増え方をどこまで変えられるでしょうか。**

[第II部](ja/multiscale/phase.md)では、対数発散の係数として **0から1までのすべての値** を実現できる波束配置を構成します。初期状態の古典極限は、どの位相でも同じ標準ガウス分布です。[第III部](ja/multiscale/noise.md)では、その位相に独立なガウス誤差を加え、発散係数が変わる場合と、係数は同じでもエントロピーが一定のビット数だけ増える場合を調べます。

> 2027年1月1日付の研究稿です。専門家による査読、形式検証、先取性の確認は未実施です。付属コードは有限模型や古典軌道を検算します。連続系の極限は原稿で解析的に扱います。

**版について**　v1.1.0 は第I部から第III部までを収録しています。この版の引用には、下のバッジに表示されたDOIをお使いください。

[**v1.1.0**](https://github.com/Riku-Tono/newtonian-entanglement/releases/tag/v1.1.0) [![DOI 10.5281/zenodo.25858813](https://zenodo.org/badge/DOI/10.5281/zenodo.25858813.svg)](https://doi.org/10.5281/zenodo.25858813) · [全バージョン共通DOI](https://doi.org/10.5281/zenodo.25857765)

## 何を固定し、何を変えたか

三次元で区別できる二粒子を考え、各質量と重力定数を1とします。短距離補正を加えず、純粋な積状態から始めます。無次元のプランク定数を $h$、時刻 $t$ における粒子1の縮約状態のフォン・ノイマンエントロピーを $S_1(h,t)$ ビットとします。

$$
c=\lim_{h\downarrow 0}\frac{S_1(h,t)}{\log_2(1/h)}.
$$

- **固定するもの**　正の時刻 $t$ を一つ選びます。その時刻に合わせて、各 $h$ で使う波束中心と規格化前の等しいラベル重みを決め、すべての目標値で共用します。
- **変えるもの**　目標値 $c$ と $h$ に応じて、各粒子の波束の位相だけを選びます。初期状態は積のままです。
- **結果**　第II部 §8 の式 (11) では、この配置で実現できる極限値の集合が $[0,1]$ になります。初期Husimi確率の全変動距離はどの二つの位相選択の間でも $O(h^\infty)$ です。有限の $h$ では分布に差があり得ます。

係数0から分かるのは $S_1=o(\log_2(1/h))$ までです。もつれが有界かどうかは別の問いです。この構成は観測時刻に依存し得ます。六体での同じ結論や、発散の閾値が計算不能であることは主張していません。

## 設計した位相に誤差があるとき

[第III部](ja/multiscale/noise.md)では、誤差を知る前に位相を決め、両粒子の各波束に、平均0、標準偏差 $\sigma$ ラジアンの独立なガウス誤差を加えます。各実現の純粋状態でエントロピーを求めてから統計を取ります。$L=\log_2(1/h)$ とすると、次の極限が平均絶対誤差の意味で得られます。

- 固定した $\sigma$ では、係数 $c$ は $1-(1-c)e^{-2\sigma^2}$ に移ります。例えば $\sigma=0.5$ のとき、係数0は約0.393469になります。
- $\sigma=h^\alpha$ なら、全ての $\alpha>0$ で無雑音時とのビット差が0に近づきます。
- $\sigma=a/\sqrt L$ なら、係数は保たれ、増分は $2a^2(1-c)$ ビットに近づきます。$c=0$、$a=1/2$ なら **半ビット** です。

§8 では $c<1$ のとき、任意の非負の $f(h)=o(L)$ に対し、雑音の強度を事前に調整して**無雑音時からの増分**を平均絶対誤差 $o(1)$ ビットで $f(h)$ に合わせます。無雑音時のエントロピーは別に残ります。

## 数値検算を再現する

ソース一式または展開した ZIP 内で、[reproduce.py](reproduce.py) のあるディレクトリから実行します。確認環境は **Python 3.14.11、NumPy 2.5.5、SciPy 1.18.1** です。依存パッケージは [requirements.txt](requirements.txt) で固定しています。インストール後の計算に外部データや通信は不要です。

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

最後に `PASS  4/4` と表示されれば、4本の内部検査と参照出力の照合が完了しています。数値は丸め誤差を許して比較します。検査を無効にする `-O` は使用しないでください。旧版 v1.0.0 のZIPでは `PASS  3/3` が正常です。

| 検算コード | 確認する例 | 参照出力 |
|---|---|---|
| [位相ノイズ](multiscale/noise_checks.py)（第III部） | 法9の全 $9^4$ 長方形で平均純度の式を照合。法25、81、225でエントロピー比を検算し、増分の母平均の上下界と標本値を比較 | [全出力](multiscale/noise-results.txt) |
| [有限模型](multiscale/finite_checks.py) | 法127の一様入力で、位相一定なら0ビット、粒子1に二次位相を加えると6.988685ビット | [全出力](multiscale/finite-results.txt) |
| [検証ノートの計算](log/verification/entropy_checks.py) | 六体の短時間評価、古典流の変分、円軌道、有限行列の位相平均 | [全出力](log/verification/entropy-results.txt) |
| [独立計算](review/independent_checks.py) | 古典流を複素ステップ微分で再計算し、位相平均を別法で0.5469854933と確認 | [全出力](review/independent-results.txt) |

**出力の読み方**　有限模型は写像 $(x,y)\mapsto(x+y,x-y)$ を使います。第III部の検算では乱数シードを `20270101` とし、36条件で各32回試行します。例えば法225、$d=1$、$a=1/2$ の行では、増分の標本平均は **0.772241ビット** です。半ビットは極限での予測値です。このサイズでは両者に差があり、所定の精度に必要な $h$ も未確定です。

### 第III部の補足検算

以下の3本は標準の4件とは別に実行できます。上で作った仮想環境の Python に、表の引数を続けてください。

| 引数 | 内容 |
|---|---|
| `-B multiscale/review_checks_III.py` | [独立計算](multiscale/review_checks_III.py)と[参照出力](multiscale/review-results-III.txt)。乱数を使う部分は各48試行です。 |
| `-B multiscale/integrated_bound.py` | [§5.3 の積分下界](multiscale/integrated_bound.py)を147例で検算します。 |
| `-B log/verification/phase_noise.py` | [片側だけに誤差を加える模型](ja/log/verification/phase_noise.md)の[全84条件](log/verification/phase_noise.csv)をCSV形式で出力します。 |

CSVは数値として比較してください。今回の再計算では全84条件で、保存値との絶対差は最大 $1.78\times10^{-15}$ でした。

## 研究稿の読み方

| 読みたい内容 | 資料 |
|---|---|
| 位相誤差による係数とビット数の変化 | [第III部](ja/multiscale/noise.md) · [PDF](ja/output/pdf/noise.pdf) · [改訂記録](ja/multiscale/noise-revision.md)。§1 に定理、§5.3 に誤差の上界、§7 に有限模型の検算、§8 に増分の設計があります。 |
| 位相だけで係数を変える構成 | [第II部](ja/multiscale/phase.md) · [PDF](ja/output/pdf/phase.pdf) · [改訂箇所と全体像](ja/multiscale/README.md)。§1 に定理、§8 に主証明、§9 に別の配置での比較定理があります。 |
| 尺度ごとの情報量から分かる上下界と典型的な位相 | [第I部](ja/multiscale/law.md)。局所的な時間発展の評価には検証ノートを使います。 |
| 二体と六体の仮定、反例、短時間の評価 | [検証ノート](ja/log/verification/entropy-audit.md) · [PDF](ja/log/verification/entropy-audit.pdf) · [独立点検と補足](ja/review/audit-review.md) |
| 六体の発散速度と計算不能性の関係 | [文献調査](ja/literature.md) · [ガウス古典極限に関する補足計算](ja/rate-note.md) |

英訳と日本語原稿の解釈が分かれる場合は、日本語原稿を参照してください。
