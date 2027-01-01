# ニュートン六体のもつれは半古典極限でどれだけ速く発散するか

2027年1月1日調査。対象は ニュートン六体のもつれの発散速度。$h$ は固定した作用の単位で無次元化したプランク定数とし、エントロピーはビットで測る。

**同じ六体の設定で発散の速さまで決めた続報は、今回の検索では見つからなかった。** ただし「古典極限をガウス分布にする」という指定だけでは、波動関数を $h$ ごとにどう準備するかが残る。今回の[補足計算](rate-note.md)では、この自由度が対数則の係数に影響する例を検討した。補足は文献の主張と区別して読む必要がある。

## 1　原典の到達点

OpenAI の [Paper V](https://github.com/openai/math/tree/main/preprints/Newtonian-explosions-and-superlinear-escape-in-the-semiclassical-limit-December-29-2026) は2026年12月29日付のプレプリントで、[公開履歴](https://github.com/openai/math/blob/main/history.md)の12月31日欄に掲載されている。以下は論文の記述の確認であり、シリーズ全体の証明を独立に検証したものではない。

- [§12.5、定理12.3](https://github.com/openai/math/blob/main/preprints/Newtonian-explosions-and-superlinear-escape-in-the-semiclassical-limit-December-29-2026/build/main.tex#L6435-L6552) は、平面または三次元で $N\ge6$、質量は任意の正値。実験室系の所定の体積に対し、初期 Husimi 分布の極限が至る所正の連続密度を持つと仮定する。純粋状態なら、$0$ を含まない任意の空でないコンパクトな時間集合 $J$ 上で、全ての非自明な粒子二分割について一様に
  $$
  \lim_{h\downarrow0}\inf_{t\in J}\min_A S_A(h,t)=+\infty,\qquad
  S_A=-\operatorname{Tr}\rho_A\log_2\rho_A .
  $$
  二粒子だけを残して他を捨てた状態のもつれや、六体が必要最小数という主張は含まない。
- [§1.2](https://github.com/openai/math/blob/main/preprints/Newtonian-explosions-and-superlinear-escape-in-the-semiclassical-limit-December-29-2026/build/main.tex#L287-L300) と [§12.5 の初期状態の例](https://github.com/openai/math/blob/main/preprints/Newtonian-explosions-and-superlinear-escape-in-the-semiclassical-limit-December-29-2026/build/main.tex#L6553-L6579) では、三次元の等質量六体の位置と速度が独立な標準ガウスになるよう、各粒子で複数のコヒーレント波束を重ね、粒子間で積を取る。$S_A(h,0)=0$ で、各 $h>0$、各有限時刻のエントロピーが有限になるよう選べる。単一の最小不確定波束は古典極限で一点に集中するため、この例とは異なる。
- [系12.4の直後](https://github.com/openai/math/blob/main/preprints/Newtonian-explosions-and-superlinear-escape-in-the-semiclassical-limit-December-29-2026/build/main.tex#L6632-L6644) の原文に “Neither argument gives a rate of divergence in $1/h$.” とある。二つの論証で速度が出ないという記述で、他の方法でも速度が求まらないことを示したわけではない。

### 証明のどこで速度が失われるか

[Paper IV](https://github.com/openai/math/tree/main/preprints/Universal-computation-and-algorithmic-randomness-in-Newtonian-gravity-December-29-2026) の命題4.4を使い、**全時間にわたって存在する**古典軌道の集団を選ぶ。二人の観測者が、それぞれ自分の粒子の位置の一成分を固定幅で読んで、同じ長いビット列を復号できる。観測結果全体の中にこの一致事象が少し含まれるだけで、相互情報量の下界になる。

[Paper V の式 (12.4) とその前後](https://github.com/openai/math/blob/main/preprints/Newtonian-explosions-and-superlinear-escape-in-the-semiclassical-limit-December-29-2026/build/main.tex#L6480-L6552) では $j$ を先に固定し、$n_j=4^j$ ビット、重み $w_j=c\,2^{-j-2}$ と取れる。十分小さい $h$ で

$$
2S_A(h,t)\ \ge I(Y_i;Y_l)\ \ge w_j n_j-1 .
$$

右辺は $j$ とともに発散する。だが、各 $j$ の全ての語について同時に確率下界を保証する $h_j$ がどれほど小さいかは評価されていない。したがって $j$ を $\log(1/h)$ などで置き換える根拠がない。さらに、位置の読み取りから得た相互情報量が与えるのは、もつれエントロピーの下界だけである。

### 計算不能性の対象

| 箇所 | 対象 | 結論 |
|---|---|---|
| [系12.4](https://github.com/openai/math/blob/main/preprints/Newtonian-explosions-and-superlinear-escape-in-the-semiclassical-limit-December-29-2026/build/main.tex#L6580-L6644) | 固定精度での積ベクトルの和による近似 | $h\to0$ で必要となる Schmidt ランクを、精度だけの計算可能関数で一律に抑えることへの障害 |
| [定理13.1](https://github.com/openai/math/blob/main/preprints/Newtonian-explosions-and-superlinear-escape-in-the-semiclassical-limit-December-29-2026/build/main.tex#L6696-L6736) | 半古典極限を取った後、生存確率を指定精度まで得る検出窓 | 標準ガウス六体の例で、十分な窓サイズを全精度について与えることは停止問題と同等 |
| 未解決の問い C | 全ての $0<h<h_*(K)$ で $S_A(h,t)>K$ とする閾値 | 上のどちらからも計算不能性は導かれない。初期族の与え方や収束の有効性も指定する必要がある |

## 2　近い先行研究

| 原典 | 調べた対象 | 六体の問いとの違い |
|---|---|---|
| [Jacquod (2004)](https://arxiv.org/abs/quant-ph/0308099)、[Petitjean–Jacquod (2006)](https://arxiv.org/pdf/quant-ph/0510157#page=2) | 積状態から出発する二体系で縮約純度の時間変化、カオスとリアプノフ指数 | 主変数は時間。純度の減衰率と、時刻を固定した $S_A$ の $h$ 依存性は区別が必要 |
| [Angelo–Furuya (2005)](https://arxiv.org/pdf/quant-ph/0410103) | 初期コヒーレント状態、線形エントロピーの短時間展開と長時間の挙動 | 線形エントロピー $1-\operatorname{Tr}\rho_A^2$ は有界。広がりのある古典初期分布も仮定していない |
| [Matzkin (2011)、式 (3)–(4)](https://arxiv.org/pdf/1101.5937#page=4) | 粒子と回転体の散乱で古典写像を保ちながら有効プランク定数を変える | $h$ への依存を直接問う近い例。指標は規格化した線形エントロピーで、散乱チャネルの占有分布に近似を使う |
| [Ambrosio–Friesecke–Giannoulis (2010)](https://arxiv.org/abs/0907.1205) | 反発性の核間クーロン相互作用を含む分子動力学の古典極限 | 極限分布の輸送が主題。引力による有限時間発散や縮約密度の固有値分布を決める結果ではない |
| [Mussardo–Viti (2022)](https://arxiv.org/pdf/2112.06840#page=2) | 一次元外場中の固有状態を空間領域とその外に分けたエントロピーの有限極限 | 粒子ラベルで分ける時間発展問題とは異なる |
| [Kumar ほか (2023)、式 (8)、(52)–(53)](https://arxiv.org/pdf/2206.12897#page=3) | 一次元の等質量二体、ニュートン重力を変位の二次まで展開したガウス状態の共分散とエントロピー | 既知式から下記の対数則を得られる。特異な六体ポテンシャルと非退化なガウス古典極限は扱わない |

「Gravitational entanglement with Gaussian states」という資料は [2019年の米国物理学会の講演要旨](https://meetings-archive.aps.org/mar/2019/h27/2/) にある。捕捉された球と自由落下する球を扱う。発散速度を比較するため、以下では共分散とエントロピーの両方が明記された Kumar ほかを使う。

### 二体の既知式を使った確認

次は [Kumar ほかの共分散](https://arxiv.org/pdf/2206.12897#page=3) と[付録 C](https://arxiv.org/pdf/2206.12897#page=10) に今回代入した結果。原著が六体の発散則として提示したものではない。物理単位の $\hbar$ と無次元の $h$ は固定定数倍とする。初期位置幅を $\sigma$、質量を $m$、重力結合から決まる周波数を $\omega>0$ とすると $\omega_0=\hbar/(2m\sigma^2)$。一粒子の共分散ブロックを $\alpha$ と書く。

固定した $t>0,\sigma>0$ では

$$
\det\alpha\ \longrightarrow\ \frac{m^2\sigma^4\omega^2}{4}\sinh^2(\omega t)>0 .
$$

式 (52)–(53) は $S_A=f(\sqrt{\det\alpha}/\hbar)$ で、$f(x)=\log_2 x+O(1)$。したがってこの二次模型では $S_A=\log_2(1/h)+O(1)$。一方、$\sigma\propto\sqrt{\hbar}$ なら $\omega_0$ が一定で $\alpha\propto\hbar$ となり、$S_A=O(1)$。前者では初期運動量幅がゼロに向かい、後者では位置幅もゼロに向かう。どちらも Paper V の位置と速度に同時に広がりを持つ古典分布とは異なる。

## 3　次の研究で何を指定するか

1. **波動関数の準備法。** ガウス分布に近づける点の数、間隔、重み、位相を $h$ の関数として明示する。特定の族で上下界をそろえる問題と、全ての族に共通の法則を求める問題を分ける。
2. **観測量。** 全もつれのほかに、定理12.3の固定幅の位置読み取りから得られる情報量の速度を問うと、微細な位置差だけで生じる寄与と区別できる。
3. **比較の条件。** 短距離補正を調べるなら、初期波動関数と時刻をそろえて補正長だけを変える。二体の二次模型でも対数発散が起こり得るため、対数発散の観測だけで爆発や計算不能性に帰属させることはできない。

調査範囲は公式リポジトリの本文・公開履歴、arXiv と公開ウェブでの論文名、Newtonian six-body entanglement、semiclassical limit、entropy divergence、purity、gravitational entanglement 等の検索。掲載直後の未収載資料や非公開原稿は捕捉できず、先取性は断定できない。
