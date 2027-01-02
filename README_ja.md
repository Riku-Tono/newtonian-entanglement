# ニュートン重力と量子もつれの対数発散

**日本語** · [English](README.md) · [再現用ZIP](releases/entanglement-repro-ja.zip?raw=true) · [実行手順](#数値検算を再現する) · [SHA-256](releases/SHA256SUMS.txt) · [第I〜XI部の案内](ja/multiscale/README.md)

初めにもつれていない二粒子が、ニュートン引力のもとでどれだけもつれるかを調べます。初期波束の位置、運動量、重みをそろえたまま、**位相だけで、もつれの増え方をどこまで変えられるでしょうか。**

[第II部](ja/multiscale/phase.md)では、正の時刻を先に選ぶと、対数発散の係数として **0から1までのすべての値** を実現できる波束配置を構成します。どの位相でも初期状態の古典極限は同じ標準ガウス分布です。続く各部では、位相に誤差を加えたり、観測時刻、力の種類、粒子数を変えたりして、この結論がどこまで成り立つかを調べます。

**2027年1月2日の更新**　[三体の補証 P・N](ja/review/three-way-revisions.md) に、対数因子と共有する親に関する二つの証明を追加しました。[HP-All](island/HP-All/HP-All.md) と [HP-Next](island/HP-Next/HP-Next.md) では、$\cos(2\tau)=4/5$ のとき、固定 Clifford 測定で2〜11回は出力2・3、適応測定で1〜8回は出力1が優位です。適応9回の上下界は重なります。

**[三つの散歩道を歩く](trails/README_ja.md)**　[青の道で到達域](trails/images/blue-ja.png)、[緑の道で典型性](trails/images/green-ja.png)、[赤の道で予測](trails/images/red-ja.png)をたどれます。三つの道が合流する天文台には[三体の補証](ja/review/README.md)、島には[情報回収の模型](island/README_ja.md)があります。

[![量子もつれの研究地図。位相の広場から三色の道をたどり、天文台と島へ。](trails/images/overview-ja.png)](trails/README_ja.md)

> 査読前の研究草稿です。検算は有限模型や古典軌道などを対象とします。連続極限の証明は原稿で扱い、専門家による独立の査読・形式検証は未実施です。

## 問いから選ぶ

| 問い | 研究稿 | PDF |
|---|---|---|
| 初期の位置と運動量をどれだけ細かく読めば、もつれを予測できるか | [第I部　尺度別の情報量](ja/multiscale/law.md) | — |
| 同じ配置から位相だけでどこまで変えられるか | [第II部　ニュートン二体](ja/multiscale/phase.md) | [本文](ja/output/pdf/phase.pdf) |
| 消えていく位相誤差が半ビットの差を残すのはいつか | [第III部　ガウス誤差](ja/multiscale/noise.md) | [本文](ja/output/pdf/noise.pdf) |
| 一度準備した状態で、どの時刻でも係数を0に保てるか | [第IV部　調和二体](ja/multiscale/harmonic.md) · [補遺4](ja/multiscale/harmonic-return.md) | [本文](ja/output/pdf/harmonic.pdf) · [最新の下界](ja/output/pdf/harmonic-return.pdf) |
| 力の種類や向きが変わると、係数の上限はどう変わるか | [第V部　古典流のランク](ja/multiscale/universality.md) | [改訂稿](ja/output/pdf/universality.pdf) |
| 三粒子のうち一つだけ係数を0にできるか | [第VI部　多粒子の分割](ja/multiscale/many.md) · [補遺](ja/multiscale/many-symmetric.md) | [本文・補遺](ja/output/pdf/many.pdf) |
| 無作為な位相で係数が1から下がる確率はどれくらいか | [第VII部　典型位相と大偏差](ja/multiscale/typicality.md) · [中心誤差の補遺](ja/multiscale/typicality-centers.md) | [本文](ja/output/pdf/typicality.pdf) · [補遺](ja/output/pdf/typicality-centers.pdf) |
| どの波束どうしの位相差を残せば予測できるか | [第VIII部　係数の予測に必要な位相情報](ja/multiscale/information.md) | [本文](ja/output/pdf/information.pdf) |
| 波束配置を指定せずに、どんな情報があれば予測できるか | [第IX部　一般の初期純粋状態と予測の必要十分条件](ja/multiscale/universal.md) | [本文](ja/output/pdf/universal.pdf) |
| 衝突に集中するとき、古典流からどこまで読めるか | [第X部　衝突に集中する状態の予測と古典流の限界](ja/multiscale/kepler.md) | [本文](ja/output/pdf/kepler.pdf) |
| 有限個の尺度別統計だけで全ての純粋状態を予測できるか | [第XI部　有限個の初期統計で予測できるか](ja/multiscale/obstruction.md) | [本文](ja/output/pdf/obstruction.pdf) |
| 係数ゼロでも発散は避けられないか | [第VI部補遺2〜5](ja/multiscale/gaussian-swap.md) · [発散速度](ja/multiscale/gaussian-slow.md) | [構成](ja/output/pdf/gaussian-swap.pdf) · [発散](ja/output/pdf/gaussian-divergence.pdf) |
| 到達域、典型値、予測の幅はどう違うか | [統合稿](ja/multiscale/three-way.md) | [本文](ja/output/pdf/three-way.pdf) |
| 抽選結果を見てから残り二人が入力を選べるか | [純度評価](ja/review/three-way-purity.md) · [点検と回答](ja/review/three-way-response.md) | [補証 P](ja/output/pdf/three-way-purity.pdf) |
| 交換に必要な非共鳴が破れる振幅はあるか | [非共鳴と例外振幅](ja/review/three-way-nonresonance.md) | [補証 N](ja/output/pdf/three-way-nonresonance.pdf) |
| 状態の回収と係数の予測に適した受信先は同じか | [HP-Newton から HP-Next まで](island/README_ja.md) | [最新稿](island/HP-Next/HP-Next.md) |

<details>
<summary>研究の出発点を描いたピクニックマップ</summary>

![研究の出発点を描いたピクニックマップ](ja/picnic-map.png)

緑の道が第VII部、赤い道が第VIII〜XI部です。図の番号は研究を始めた頃のものです。

</details>

## 公開版と引用

- [v1.7.0](https://github.com/Riku-Tono/newtonian-entanglement/releases/tag/v1.7.0) 三体の補証改訂と11コピーまでの予測誤差 · [DOI 10.5281/zenodo.25884967](https://doi.org/10.5281/zenodo.25884967)
- [v1.6.0](https://github.com/Riku-Tono/newtonian-entanglement/releases/tag/v1.6.0) 三体の補証と情報回収の模型
- [v1.5.0](https://github.com/Riku-Tono/newtonian-entanglement/releases/tag/v1.5.0) 到達域・典型性・予測情報の統合 · [DOI 10.5281/zenodo.25884450](https://doi.org/10.5281/zenodo.25884450)
- [v1.4.0](https://github.com/Riku-Tono/newtonian-entanglement/releases/tag/v1.4.0) 三体のもつれと発散速度 · [DOI 10.5281/zenodo.25884434](https://doi.org/10.5281/zenodo.25884434)
- [v1.3.0](https://github.com/Riku-Tono/newtonian-entanglement/releases/tag/v1.3.0) 典型位相と予測の限界 · [DOI 10.5281/zenodo.25884410](https://doi.org/10.5281/zenodo.25884410)
- [v1.2.1](https://github.com/Riku-Tono/newtonian-entanglement/releases/tag/v1.2.1) 第I〜VI部・第V部改訂 · [DOI 10.5281/zenodo.25864580](https://doi.org/10.5281/zenodo.25864580)

[全版共通 DOI](https://doi.org/10.5281/zenodo.25857765) · [v1.2.0](https://doi.org/10.5281/zenodo.25863122) · [v1.1.0](https://doi.org/10.5281/zenodo.25858813)

## 到達域・典型性・予測情報　同じ波束配置で三つの問いを比べる

[統合稿](ja/multiscale/three-way.md)　·　[PDF](ja/output/pdf/three-way.pdf)　·　[比較図](ja/multiscale/three-way-map.png)　·　[有限検算](multiscale/three_way_checks.py)　·　[参照出力](multiscale/three-way-results.txt)

初期情報をどこまで固定するかで、もつれの対数発散係数の範囲が変わります。§§2–4 の証明案では、古典極限を固定すると範囲は $[0,3]$、両粒子の尺度別情報量曲線も $6(\alpha-1/3)_+$ に固定すると $[0,1]$ です。対象は三次元ニュートン二体で、初期二次モーメントが一様有界な純粋積入力を考えます。古典軌道は、先に選んだ正の時刻までほとんど確実に正則と仮定します。

§§5–11 では等質量三体の純粋積入力で、標準ガウス極限と同じ曲線を保つように、各粒子に同数の波束を配置します。

| 問い | この配置での答え |
|---|---|
| 位相の選び方でどこまで動くか | 三つの係数は単位立方体内で三角不等式を満たす全点に届きます。 |
| 位相を独立一様に引くとどうなるか | 典型値は $(1,1,1)$ です。$(1,1,1/2)$ と $(1/2,1/2,1/2)$ は互いに異なりますが、大偏差率は一致します。 |
| 位相の自己相関でどこまで予測できるか | 波束の各群で全てのずれに対する自己相関が同じまま、$(1,1,z)$ の $z$ を $0$ から $1$ まで変えられます。 |

非対称方向の大偏差下界には第VI部補遺2の同時交換補題を使います。衝突軌道に正の質量がある二体での正確な上端や、四体以上の非対称な係数の全領域は未解決です。

## 第VI部補遺2〜5　係数がゼロでも、もつれは発散するのか

等質量の三粒子を純粋な積状態からニュートン重力で発展させ、先に選んだ正の時刻に観測します。各粒子の初期分布は標準ガウスに収束し、尺度別の情報量曲線は第II部と同じです。粒子 $i$ と残り二粒子のもつれを $S_i$ ビット、$L=\log_2(1/h)$ とすると、補遺2と3の証明案を合わせて次が得られます。

$$
\frac{(S_1,S_2,S_3)}{L}\longrightarrow(1,1,0),\qquad S_3\longrightarrow\infty.
$$

| 問い | 原稿と結論 |
|---|---|
| 第三粒子だけ係数をゼロにできるか | [補遺2](ja/multiscale/gaussian-swap.md)（[PDF](ja/output/pdf/gaussian-swap.pdf)）では、中心と重みをそろえた一つの配置で、位相だけを変えて実現します。 |
| 第三粒子のもつれを有界にできるか | [補遺3](ja/multiscale/gaussian-divergence.md)（[PDF](ja/output/pdf/gaussian-divergence.pdf)）は、上の初期条件なら補遺2の構成を使わなくても発散することを示します。 |
| どこまで遅く発散させられるか | [補遺4](ja/multiscale/gaussian-slow.md)（[付録付きPDF](ja/output/pdf/gaussian-slow.pdf)）の定理Aが扱う整数箱構成では、$S_3\le L/(\log_2 L)^{100}$ は実現できても、$S_3\le\sqrt L$ は実現できません。 |
| 第三粒子の発散速度だけを指定するとどうなるか | [補遺5](ja/multiscale/gaussian-arith.md)（[付録付きPDF](ja/output/pdf/gaussian-arith.pdf)）は、[補遺4の付録D §6](ja/multiscale/gaussian-slow-common.md) と合わせて、任意に遅い発散の可否を、初期点・終点・古典流の微分に代数的条件を課した配列の稠密性に帰着します。 |

補遺2の検証ノートは[全組に共通の交換補題](ja/review/gaussian-swap-audit.md)（[PDF](ja/output/pdf/gaussian-swap-audit.pdf)）と[有限桁から三体発展への移行](ja/review/gaussian-tail-audit.md)（[PDF](ja/output/pdf/gaussian-tail-audit.pdf)）を扱います。

**未解決の点**　[近似に必要な次数と高さ](ja/multiscale/gaussian-box-quant.md)と[散乱軌道上の位置成分の代数的独立性](ja/multiscale/gaussian-box-scattering.md)を調べても、固定時刻で次数・高さを制限しない稠密性は未決定です。一般の積入力で $(1,1,0)$ と任意に遅い発散を両立できるかも未解決です。

## 第VII〜XI部　位相を選ぶ、抽選する、記録する

第II部で係数を0から1まで動かせる配置を考えます。[第VII部](ja/multiscale/typicality.md)では独立一様な位相で係数が1に集中し、そこから外れる確率がどれほど小さくなるかを調べます。位置・運動量のずれは[補遺](ja/multiscale/typicality-centers.md)で扱います。

[第VIII部](ja/multiscale/information.md)では、各粒子で位相の自己相関が全てのずれで一致しても、係数は0から1まで変わり得ます。[第IX部](ja/multiscale/universal.md)は配置を指定せず、正則な古典極限で予測に必要な二点間のコヒーレンスを調べます。

[第X部](ja/multiscale/kepler.md)の衝突例では同じ古典極限でも係数0から1/2までを実現します。この区間が最大かは未確定です。[第XI部](ja/multiscale/obstruction.md)では記録方法ごとに予測誤差の下限を求めます。一時刻専用の任意の非線形共同統計は §8 で区別します。

## 第II部で何を固定し、何を変えたか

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

## 第IV部　いつ観測するか

二粒子をばねで結び、初期状態を一度だけ準備します。[第IV部の定理1](ja/multiscale/harmonic.md)では、例えば **0を除くすべての有理時刻で、同じ初期状態族から係数0を実現** できます。有理数の集合は長さがゼロです。同じ状態族でも、ほとんどすべての時刻には正の下界がかかります。

三次元、等質量、外部トラップなしの調和二体で、初期純粋積と一様有界な二次モーメントを仮定します。各粒子の初期Husimi分布を一辺 $h^\alpha$ のセルに分け、セル番号のエントロピーを $L$ で割った極限を情報量曲線と呼びます。

| 両粒子の情報量曲線 | 先に指定した可算個の非零時刻で共通に選べる係数 | 状態族を固定したときのほぼ全時刻での下界 |
|---|---|---|
| 第II部と同じ $6(\alpha-1/3)_+$ | $[0,1]$ | $13/36$ |
| 最大情報量 $6\alpha$ | $[0,3]$ | **$13/12$** |

右列は [補遺4 §§1, 8](ja/multiscale/harmonic-return.md) が与える **二進列での下極限** $\liminf_{n\to\infty} S_1(2^{-n},t)/n$ の下界です。例外となる零集合を除き、通常の極限があれば同じ下界が従います。最良の下界、全実数 $h\downarrow0$ での下極限、ニュートン重力での同様の評価は未解決です。

**補遺4の改訂（2027年1月1日）**　ClaudeによるAIレビューを受け、[改訂稿](ja/multiscale/harmonic-return.md)と[PDF](ja/output/pdf/harmonic-return.pdf)に証明を補いました。下界と式番号 (1)–(26) は変わりません。§5.2 では、出力を固定して入力の候補を数える手順と、入出力を固定して時間の割合を求める手順を分けました。§6.1 と §8 では、尺度を変えた後のすべての積に同じ定数で式 (25) を使える理由を示しました。[改訂箇所と検算の範囲](ja/multiscale/README.md)も参照してください。

第IV部の本文PDFは補遺の追記前の版です。最大情報量での下界を追うには [本文](ja/output/pdf/harmonic.pdf) → [補遺1](ja/output/pdf/harmonic-midpoint.pdf) → [補遺2](ja/output/pdf/harmonic-gram.pdf) → [補遺3](ja/output/pdf/harmonic-endpoint.pdf) → [補遺4・改訂稿](ja/output/pdf/harmonic-return.pdf) の順にお読みください。

## 第V部と第VI部　力の向きと粒子数

**一軸だけをばねで結ぶとどうなるか。** [第V部](ja/multiscale/universality.md)では、標準ガウスの古典極限と第II部の情報量曲線を固定し、§1の正則性やモーメントの条件の下で、古典流の微分から係数の上限を求めます。一軸のばねでは相対運動の半周期後に $2/3$、一周期後に $1/3$ です。三軸を同じばねで結ぶと両方とも1です。ニュートン重力、クーロン力、等方的な調和力、湯川型の力では、非零の相互作用と各固定時刻 $t\ne0$ に対し、位相だけで $[0,1]$ を実現する配置があります。

**相手の情報がすべて伝われば、もつれは増えるか。** [第V部の改訂稿](ja/multiscale/universality.md)の §15 では、等質量の二粒子が、位置の一定のずれを除いて自由運動後の位置・運動量を交換する例を示します。正のガウス測度をもつ領域で交差ブロックは可逆でも、自己ブロックがゼロなので、その領域の上端への寄与はゼロです。異質量なら §13 の通り、交差ブロックのランクだけで上端を求められます。

**三粒子で $(1,1,0)$ を作れるか。** [第VI部](ja/multiscale/many.md)では、各粒子と残り二粒子の間の係数を並べます。正の時刻を先に選び、十分に離れた三粒子が一直線上で静止するある古典初期点に集中させます。粗い尺度の条件 $(H_s)$、$0<s\le1$ の下で、同じ配置から位相だけで $[0,s]^3$ 内の三角不等式を満たすすべての点を実現します。$s=1$ なら $(1,1,0)$ もその一つです。標準ガウスの古典極限での構成は補遺2で扱います。[一般の粒子数の補遺](ja/multiscale/many-symmetric.md)は正則性と微分条件の下で、全分割の上限の同時達成と、置換対称な係数の範囲を扱います。

## 数値検算を再現する

ソース一式または展開した ZIP 内で、[reproduce.py](reproduce.py) のあるディレクトリから実行します。確認環境は **Python 3.14.11、NumPy 2.5.5、SciPy 1.18.1、SymPy 1.14.0、mpmath 1.3.0** です。依存パッケージは [requirements.txt](requirements.txt) で固定しています。インストール後の計算に外部データや通信は不要です。

**Windows · PowerShell**

```powershell
py -3.14 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -B reproduce.py
```

`py -3.14` がPythonを見つけられない場合は、1行目の `py -3.14` を `& "Python 3.14のpython.exeのフルパス"` に置き換えてください。

**macOS · Linux**

```bash
python3.14 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -B reproduce.py
```

最後に `PASS  28/28` と表示されれば、28件の内部検査と参照出力の照合が完了しています。浮動小数点数は丸め誤差を許して比較します。検査を無効にする `-O` は使用しないでください。旧版のZIPでは v1.1.0 が `PASS  4/4`、v1.0.0 が `PASS  3/3` で正常です。

**追加の検算**　同じ Python で `-B island/quick_check.py` を実行すると、[情報回収模型の簡易検算14件](island/README_ja.md)を確認できます。大規模な列挙や C++20 の検算、[統合稿の別実装](ja/review/README.md)は別途実行します。

第IV部の二つの列では、微小な量で割る際の丸め誤差を考慮します。 階数の検算では、線形代数ライブラリにより候補の整数行列が異なり得るため、各証明書の残差の上界が1未満になることを照合します。

| 検算コード | 確認する例 | 参照出力 |
|---|---|---|
| [VII](multiscale/typicality_checks.py) | 位相の大偏差と有限Weyl模型 | [全出力](multiscale/typicality-results.txt) |
| [VIII](multiscale/information_checks.py) | 相対位相と自己相関 | [全出力](multiscale/information-results.txt) |
| [IX](multiscale/universal_checks.py) | 局所復元と予測の幅 | [全出力](multiscale/universal-results.txt) |
| [X](multiscale/kepler_checks.py) | ケプラー軌道と回転積分 | [全出力](multiscale/kepler-results.txt) |
| [XI](multiscale/obstruction_checks.py) | 縮約状態と統計の限界 | [全出力](multiscale/obstruction-results.txt) |
| [VI.2](multiscale/gaussian_swap_checks.py) | 三体の位相構成 | [全出力](multiscale/gaussian-swap-results.txt) |
| [VI.2a](review/gaussian_swap_audit.py) | 同時交換と微分 | [全出力](review/gaussian-swap-audit-results.txt) |
| [VI.2b](review/gaussian_tail_audit.py) | 有限桁とエントロピーの評価 | [全出力](review/gaussian-tail-audit-results.txt) |
| [VI.3](multiscale/gaussian_divergence_checks.py) | 第三粒子のエントロピーの発散 | [全出力](multiscale/gaussian-divergence-results.txt) |
| [VI.4](multiscale/gaussian_slow_checks.py) | 整数箱での遅い発散 | [全出力](multiscale/gaussian-slow-results.txt) |
| [VI.4D](multiscale/gaussian_slow_rigidity.py) | 共通基底の階数証明 | [全出力](multiscale/gaussian-slow-rigidity-results.txt) |
| [VI.5](multiscale/gaussian_arith_rank.py) | 代数的な両端点の階数証明 | [全出力](multiscale/gaussian-arith-rank-results.txt) |
| [VI.5a](multiscale/gaussian_arith_checks.py) | 消去式の恒等式 | [全出力](multiscale/gaussian-arith-check-results.txt) |
| [P §8](review/three_way_log_check.py) | 自由な重み、変位積分と調和数 | [出力](review/three-way-log-results.txt) |
| [N §9](review/three_way_rotation_check.py) | 回転による行列の階数と小行列式の有理数検算 | [出力](review/three-way-rotation-results.txt) |
| [補証 P・N](review/three_way_proof_checks.py) | 純度の求積、有限 Weyl 系、直和、特性多項式と周波数差 | [全出力](review/three-way-proof-results.txt) |
| [Synthesis / 統合稿](multiscale/three_way_checks.py) | 三体の領域と位相の確率コスト | [全出力](multiscale/three-way-results.txt) |
| [第IV部](multiscale/harmonic_checks.py) | ガウス状態の純度を2通りで計算し、有限模型で位相を全探索 | [全出力](multiscale/harmonic-results.txt) |
| [補遺1](multiscale/harmonic_midpoint_checks.py) | 二時刻の変位と差分の誤差 | [全出力](multiscale/harmonic-midpoint-results.txt) |
| [補遺2](multiscale/harmonic_gram_checks.py) | 有限Weyl模型、三時刻の相関と特異値 | [全出力](multiscale/harmonic-gram-results.txt) |
| [補遺3](multiscale/harmonic_endpoint_checks.py) | 対称行列上のガウス平均と格子点の数え上げ | [全出力](multiscale/harmonic-endpoint-results.txt) |
| [補遺4](multiscale/harmonic_return_checks.py) | シュミット成分の重なりと下界に使う指数の計算 | [全出力](multiscale/harmonic-return-results.txt) |
| [第V部](multiscale/universality_checks.py) | 古典流12例に加え、一軸ばねの別のランク低下時刻と等質量での反射を検算 | [全出力](multiscale/universality-results.txt) |
| [第VI部](multiscale/many_checks.py) | 有限模型で $(1,1,0)$ に対応するランク $(25,25,1)$ を確認。格子上の34,481個の許容点を再構成 | [全出力](multiscale/many-results.txt) |
| [位相ノイズ](multiscale/noise_checks.py)（第III部） | 法9の全 $9^4$ 長方形で平均純度の式を照合。法25、81、225でエントロピー比を検算し、増分の母平均の上下界と標本値を比較 | [全出力](multiscale/noise-results.txt) |
| [有限模型](multiscale/finite_checks.py) | 法127の一様入力で、位相一定なら0ビット、粒子1に二次位相を加えると6.988685ビット | [全出力](multiscale/finite-results.txt) |
| [検証ノートの計算](log/verification/entropy_checks.py) | 六体の短時間評価、古典流の変分、円軌道、有限行列の位相平均 | [全出力](log/verification/entropy-results.txt) |
| [独立計算](review/independent_checks.py) | 古典流を複素ステップ微分で再計算し、位相平均を別法で0.5469854933と確認 | [全出力](review/independent-results.txt) |

**出力の読み方**　有限模型は写像 $(x,y)\mapsto(x+y,x-y)$ を使います。第III部の検算では乱数シードを `20270101` とし、36条件で各32回試行します。例えば法225、$d=1$、$a=1/2$ の行では、増分の標本平均は **0.772241ビット** です。半ビットは極限での予測値です。このサイズでは両者に差があり、所定の精度に必要な $h$ も未確定です。

### 第IV部 補遺4の独立検算

標準28件とは別に、仮想環境の Python で `-B multiscale/review_checks_IV_4.py` を実行してください。最後に `All assertions passed.` と表示されます。[検算コード](multiscale/review_checks_IV_4.py)と[参照出力](multiscale/review-results-IV-4.txt)を両ZIPに収録しています。

ガウス状態5例、法13の有限Weyl模型8状態、短時間の幾何7条件（各200標本）などを調べます。式 (13) の連続系での一様上界と、ほぼ全時刻での下界は解析的な証明に依存します。

### 第III部の補足検算

以下の3本は標準の28件とは別に実行できます。上で作った仮想環境の Python に、表の引数を続けてください。

| 引数 | 内容 |
|---|---|
| `-B multiscale/review_checks_III.py` | [独立計算](multiscale/review_checks_III.py)と[参照出力](multiscale/review-results-III.txt)。乱数を使う部分は各48試行です。 |
| `-B multiscale/integrated_bound.py` | [§5.3 の積分下界](multiscale/integrated_bound.py)を147例で検算します。 |
| `-B log/verification/phase_noise.py` | [片側だけに誤差を加える模型](ja/log/verification/phase_noise.md)の[全84条件](log/verification/phase_noise.csv)をCSV形式で出力します。 |

CSVは数値として比較してください。今回の再計算では全84条件で、保存値との絶対差は最大 $1.78\times10^{-15}$ でした。

## 第I〜III部の詳しい読み方と関連資料

| 読みたい内容 | 資料 |
|---|---|
| 位相誤差による係数とビット数の変化 | [第III部](ja/multiscale/noise.md) · [PDF](ja/output/pdf/noise.pdf) · [改訂記録](ja/multiscale/noise-revision.md)。§1 に定理、§5.3 に誤差の上界、§7 に有限模型の検算、§8 に増分の設計があります。 |
| 位相だけで係数を変える構成 | [第II部](ja/multiscale/phase.md) · [PDF](ja/output/pdf/phase.pdf) · [改訂箇所と全体像](ja/multiscale/README.md)。§1 に定理、§8 に主証明、§9 に別の配置での比較定理があります。 |
| 尺度ごとの情報量から分かる上下界と典型的な位相 | [第I部](ja/multiscale/law.md)。局所的な時間発展の評価には検証ノートを使います。 |
| 二体と六体の仮定、反例、短時間の評価 | [検証ノート](ja/log/verification/entropy-audit.md) · [PDF](ja/log/verification/entropy-audit.pdf) · [独立点検と補足](ja/review/audit-review.md) |
| 六体の発散速度と計算不能性の関係 | [文献調査](ja/literature.md) · [ガウス古典極限に関する補足計算](ja/rate-note.md) |

英訳と日本語原稿の解釈が分かれる場合は、日本語原稿を参照してください。
