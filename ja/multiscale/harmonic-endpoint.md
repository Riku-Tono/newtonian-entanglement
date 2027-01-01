# 第IV部 補遺3　調和二体系のほとんど全ての時刻での下界 1

2027年1月1日　[研究草稿 PDF](../output/pdf/harmonic-endpoint.pdf)　[第IV部](harmonic.md)・[補遺2](harmonic-gram.md)　専門家による査読・形式検証は未実施。

## 1　定理

三次元の区別できる等質量の二粒子を考える。質量を1とし、外部トラップを入れない。
$$
 H_h=-\frac{h^2}{2}(\Delta_1+\Delta_2)+\frac{k}{2}|x_1-x_2|^2,\quad
 k>0,\quad L=\log_2(1/h),\quad \delta=\sqrt h .
$$
各 $h$ で規格化された純粋積 $\psi_{1,h}\otimes\psi_{2,h}$ を一つ固定する。初期状態を観測時刻に応じて選び直さない。$S_1(h,t)$ は発展 $e^{-itH_h/h}$ 後の粒子1の縮約のフォン・ノイマンエントロピー（ビット）。初期 Husimi 確率の一辺 $h^\alpha$ の半開立方体の番号を $X_i^\alpha$ と書く。

**定理。** 両粒子で
$$
 \langle |x|^2+|-ih\nabla|^2\rangle_{\psi_{i,h}}=O(1),
 \qquad H(X_i^{1/2})=3L+o(L),\qquad i=1,2 \tag{1}
$$
を仮定する。このとき Lebesgue ほとんど全ての時刻で
$$
 \boxed{\displaystyle \liminf_{n\to\infty}
 \frac{S_1(2^{-n},t)}{n}\ \ge\ 1 .} \tag{2}
$$
従って通常の極限 $c(t)=\lim_{h\downarrow0} S_1(h,t)/L$ が存在し $c(t)<1$ となる時刻の集合は零集合である。最大情報量曲線 $6\alpha$ は (1) を満たす。§9 では一般の $0<s\le3$ に対して下界 $s/3$ を示す。

**証明の考え方。** 補遺2で $9/10$ を与えた時間窓をここでは使わない。調和系の行列 $K_t$ はトレースが0で、その全体は三次元の線形空間に入る。この空間で純度に現れる非負関数を積分すると二つの入力変位 $x,y$ に対する三つの実数条件が現れる。これらを幅 $O(h)$ で同時に満たす質量を $h^{3-o(1)}$ 以下に抑える。時刻曲線に戻る費用は $h^{-2}$ であり、差し引き $h^{1-o(1)}$ が残る。

以下 $A\lesssim_* B$ は任意の $\epsilon>0$ に対し $A\le C_\epsilon h^{-\epsilon} B$ の意。$\lesssim$ はこの損失を含まない。全ての行列のノルム $|\cdot|$ は特記しない限り Frobenius ノルムとする。

## 2　量子状態から二つの正定値測度へ

### 2.1　近似入力と局所質量

$z=(q,p)$ とし、Weyl 変位と Husimi 測定を次で規格化する。
$$
 \begin{aligned}
 D(z)f(u)&=e^{ip\cdot(u-q/2)/h}f(u-q),\qquad
 g_z=D(z)g_0,\quad g_0(u)=(\pi h)^{-3/4}e^{-|u|^2/(2h)},\\
 dm_h(z)&=(2\pi h)^{-3}dz,\quad W\psi(z)=\langle g_z,\psi\rangle,\quad Q_\psi=|W\psi|^2 .
 \end{aligned}
$$
$W$ は等長、Husimi 確率は $Q_\psi dm_h$ である。大きい固定半径 $M$ を取り、各粒子をノルム1以下の $\phi=W^*\mathbf 1_E W\psi$ で近似する。$E$ は $|z|\le M$ 内で、質量が $h^{3-\epsilon_h}$ 以下の $\delta$ セルに属する部分である。$\epsilon_h\downarrow0$ を十分遅く選べば
$$
 \|\psi-\phi\|\le C/M+o(1),\qquad \sup Q_\phi\lesssim_*h^3. \tag{3}
$$
実際、セル中心 $z_j$ に対して $h^3 e^{-|z_j|^2}$ に比例する基準確率との相対エントロピーは、二次モーメントと (1) から $o(L)$。負の項の絶対値の和は有界なので大質量セルを合わせても確率 $o(1)$ となる。球外の確率は $O(M^{-2})$。第二式は各セルで Cauchy–Schwarz を使い、$|\langle g_z,g_w\rangle|=e^{-|z-w|^2/(4h)}$ を格子上で足して得る。

$F_\phi(z)=|\langle\phi,D(z)\phi\rangle|^2$ とし、
$$
 F=F_{\phi_1},\quad G=F_{\phi_2},\qquad d\mu=F\,dm_h,\qquad d\nu=G\,dm_h
$$
と置く。両測度の質量は1以下。$\sigma(z,y)=p_z\cdot q_y-q_z\cdot p_y$ とすると
$$
 F(z)=\int e^{i\sigma(z,x)/h}d\mu(x),\qquad
 G(z)=\int e^{i\sigma(z,y)/h}d\nu(y). \tag{4}
$$
実際、$\rho=|\phi\rangle\langle\phi|$ に対する $\operatorname{Tr}(\rho D(z)\rho D(z)^*)$ を Weyl 係数の Plancherel で書けばよい。従って $\mu,\nu$ の密度は非負かつ正定値である。

ガウスで平滑化した $F$ は (4) より原点で最大になる。さらに原点での積分 $\int e^{-|z|^2/(2h)}F(z)dm_h(z)$ は $\int Q_{\phi_1}^2dm_h$ に等しい。これはガウスの Weyl 係数 $e^{-|z|^2/(4h)}$ と Plancherel による。$G$ でも同様で、ある $Z=Z(h)\ge1$ について
$$
 \sup_w\{\mu(B(w,\delta))+\nu(B(w,\delta))\}\le Z\delta^6,
 \qquad Z\lesssim_*1 . \tag{5}
$$
両測度とも $|z|>2M+1$ の質量は $O(h^\infty)$。波束積分の係数の $L^1(dm_h)$ ノルムは $O_M(h^{-3/2})$、二中心の差へのガウス減衰があるためである。**正定値性を用いる際は測度自体を切断しない。**

### 2.2　行列空間と純度

変位を $2\times3$ 行列と見て、第一行を位置、第二行を運動量とする。$\omega=\sqrt{2k}$ とし、逆時間の重心と相対モードから
$$
 \begin{aligned}
 F_t^0&=\begin{pmatrix}1&-t\\0&1\end{pmatrix},\quad
 O_t=\begin{pmatrix}\cos(\omega t)&-\sin(\omega t)/\omega\\
                 \omega\sin(\omega t)&\cos(\omega t)\end{pmatrix},\\
 A_t&=(F_t^0+O_t)/2,\qquad B_t=(F_t^0-O_t)/2,\qquad K_t=B_t A_t^{-1}
 \end{aligned}
$$
を作る。$\det A_t$ は実解析的で原点で1。零点を除いた小閉区間 $I$ で議論する。二次発展は粒子1の変位 $D(v)$ を $D(A_tv)\otimes D(B_tv)$ に引き戻す。積状態の期待値が分離するため、近似出力の縮約の二乗トレースは Plancherel と $x=A_tv$ によって
$$
 \widetilde P_h(t)=|\det A_t|^{-3}\int G(K_t x)\,d\mu(x). \tag{6}
$$
$V_t=O_t(F_t^0)^{-1}$ は行列式1。$K_t=2(I_2+V_t)^{-1}-I_2$ だから二次行列の逆行列公式より $\operatorname{tr} K_t=0$。また $V'_t=\omega^2 O_te_2e_1^\top(F_t^0)^{-1}$ は階数1であり $K'_t\ne0$。

$J=\left(\begin{smallmatrix}0&-1\\1&0\end{smallmatrix}\right)$ と置く。トレース0の行列は対称行列 $S$ を用いて一意に $JS$ と書ける。対称行列空間に Frobenius 内積とそれによる Lebesgue 測度を入れる。$S_t=J^\top K_t$ とし
$$
 P(S)=\int G(JSx)d\mu(x),\qquad
 \mathcal B(x,y)=\tfrac12(xy^\top+yx^\top)
$$
と定義する。$\sigma(JSx,y)=\langle S,\mathcal B(x,y)\rangle$ なので (4) は次の表示を与える。
$$
 \boxed{\displaystyle
 0\le P(S)=\iint e^{i\langle S,\mathcal B(x,y)\rangle/h}\,d\mu(x)d\nu(y)\le1.} \tag{7}
$$
左の非負性は $G\ge0$ による。$S$ 全体は積分のための補助変数で、物理的な時刻に対応するのは曲線 $S_t$ 上である。$x,y$ の二行をそれぞれ $x_1,x_2$ と $y_1,y_2$ と書けば、$\mathcal B$ の独立な三成分は $x_1\cdot y_1$、$x_2\cdot y_2$、$(x_1\cdot y_2+x_2\cdot y_1)/2$。これらが同時に小さい組の質量を評価する。各成分の確率的な独立性は仮定しない。

## 3　行列式を割らずに半径を縮める

**補題1。** $\lambda=\mu$ または $\nu$ とする。原点対称な有界凸体 $C\subset\mathbb R^6$ と任意の $z$ に対して
$$
 \lambda(z+C)\le C_6\lambda(C). \tag{8}
$$
実際、$g=\mathbf1_{C/2}*\mathbf1_{C/2}$ は非負、台は $C$ 内で Fourier 変換も非負。従って $\int g(w-z)d\lambda(w)$ は $z=0$ で最大である。$g\le |C/2|$ であり、$w\in C/2$ では $w/2+C/4$ が重なりに入るので $g(w)\ge |C/4|$。これで $\lambda(z+C/2)\le2^6\lambda(C)$ となる。$C$ は $C/2$ の平行移動で次元だけに依る個数で覆える。例えば互いに素な $C/4$ の平行移動を中心が $C$ 内となるよう極大に選び、$5C/4$ との体積比を使えばよい。$\square$

**縮小の規則。** $R=br$、$b\ge8$ とする。$E$ は原点対称な凸制約の共通部分で、$C_R=E\cap\{|x|\le R\}$ と書く。ある直交座標で $C_R$ の $6-j$ 方向の幅が定数倍の $r$ 以下なら
$$
 \lambda(C_R)\le C b^j\lambda(C_r). \tag{9}
$$
一辺 $r/\sqrt6$ の立方体 $O(b^j)$ 個で覆う。各立方体の $C_R$ 内の一点を引くと、残る差は $2E\cap B(0,r)\subset2C_r$ に入る。$2C_r$ を有界個の $C_r$ の平行移動で覆い、(8) を使う。重要なのは**制約 $E$ の許容幅を変えない**ことである。$C$ は幅の定数と次元だけに依り、$b$ には依らない。

### 3.1　評価する三つの積分

**補題2。** 固定した $R_0>0$ と $a\ge1$ に対して
$$
 \boxed{\displaystyle
 (\mu\otimes\nu)\{|x|,|y|\le R_0,\ |\mathcal B(x,y)|\le ah\}
 \lesssim_* h^3 .} \tag{10}
$$
証明は §§4–6 で行う。$b\ge8$ を十分大きい固定数とし、$\tau=ah$、$H=5b\tau$ と置く。半径 $R$ の一段下を $r=R/b$ とし
$$
 d_R=H/r,\qquad d_r=b d_R
$$
とする。$s(x)$ は $2\times3$ 行列 $x$ の二つの特異値の小さい方。以後、$\int_R$ は $|x|,|y|\le R$ での $d\mu(x)d\nu(y)$ 積分とする。次の三量を上から抑える。
$$
 \begin{aligned}
 I_1(R)&=\int_R \mathbf1_{\{|\mathcal B(x,y)|\le\tau\}},\\
 I_2(R)&=\int_R \mathbf1_{\{|xy^\top|\le H\}},\\
 I_3(R)&=\int_R \mathbf1_{\{|xy^\top|\le H\}}W_R(x)W_R(y).
 \end{aligned} \tag{11}
$$
重み $W_R$ は §5 で定義する。$s(x)\le d_R$ なら $W_R(x)\gtrsim1$ であり、$s(x)>2d_R$ では消える。通常の三条件、積の四条件、両行列がほぼ階数1のときの四条件を順に扱う。

## 4　三条件から四条件へ

以下では $R\ge5ab^3\delta$ の段を扱う。これで $r\ge\delta$ と $d_r=5ab^3h/R\le\delta$ が保証される。同じ量に戻る項の定数 $C$ は $b$ に独立とし、$C_{a,b}$ は $a,b$ に依存してよい。

### 4.1　対称部分の三条件

$y$ を固定し、両行列の左から同じ直交行列、右から同じ直交行列を掛け、$y$ の特異値を $s_1\ge s_2$ として対角形にする。両制約のノルムは変わらない。座標は幅を判定するためだけに使う。$\mu,\nu$ の回転不変性は不要である。対称部分の独立な三成分は
$$
 s_1x_{11},\qquad s_2x_{22},\qquad
 (s_2x_{12}+s_1x_{21})/2 .
$$
$s(y)=s_2\ge\tau/r$ なら互いに直交する三方向の幅は $O(r)$。従って (9) で $x$ の半径を $r$ に縮める費用は $Cb^3$ 以下となる。

一方、$s(y)<\tau/r$ なら $y=y_0+e$、$\operatorname{rank}y_0\le1$、$|e|<\tau/r$ と分けられる。階数1以下の二次行列 $U$ では $|\operatorname{sym} U|^2\ge |U|^2/2$ だから、$|x|\le R$ で
$$
 |xy^\top|\le \sqrt2\big(|\mathcal B(x,y)|+R|e|\big)+R|e|
 \le (\sqrt2(1+b)+b)\tau\le H \tag{12}
$$
が $|\mathcal B|\le\tau$ の下で従う。同じことが $x,y$ を逆にしても成立する。

まず $s(y)<\tau/r$ の部分を (12) へ送り、残りで $x$ を縮める。縮小後に $s(x)<\tau/r$ となった部分も (12) により $I_2(R)$ へ送る。残りは $y$ も費用 $Cb^3$ で縮められる。先に使った $y$ の特異値の下限は、$y$ を縮める前に外してよい。よって
$$
 I_1(R)\le C b^6 I_1(r)+C_{a,b} I_2(R). \tag{13}
$$

### 4.2　積の四条件

$|xy^\top|\le H$ を考える。同じ座標で $s(y)\ge d_R=H/r$ なら直交する四方向の幅が $O(r)$、$|y|\ge d_R$ だけなら少なくとも二方向の幅が $O(r)$ である。後者では $s_1\ge |y|/\sqrt2$ を使う。

**$s(y)\ge d_R$ の部分。** $x$ を費用 $C b^2$ で縮める。縮小後 $|x|\ge d_R$ なら $y$ を費用 $C b^4$ で縮める。$|x|<d_R$ の部分は $d_R\le\delta$ と (5) より、最初の費用を除けば高々 $C Z^2\delta^6 R^6$。実際、半径 $R\ge\delta$ の球の質量は $\lesssim ZR^6$ である。

**$s(y)<d_R$ の部分。** $|y|<d_R$ は同じ中心の評価で除く。残りで $x$ を費用 $C b^4$ で縮める。新しい $x$ が $s(x)\ge d_R$ を満たせば $y$ は費用 $C b^2$ で縮められる。満たさなければ両行列とも小さい特異値が $d_R$ 未満なので、§5 の重みの下限を使って $I_3(R)$ へ送る。従って
$$
 I_2(R)\le C b^6 I_2(r)
       +C_{a,b}\big(I_3(R)+Z^2\delta^6R^6\big). \tag{14}
$$
いずれの枝でも、$y$ を縮める直前に非負性を使って $y$ の特異値・ノルムによる枝分け条件を外す。(9) は球と積のノルムによる凸制約に適用する。同じ段階に戻る項の費用は $b^2 b^4$ または $b^4 b^2$ となる。

## 5　両方がほぼ階数1の場合

$\theta$ を単位円上の単位ベクトル、$d\theta$ を規格化弧長とする。次の重みで、同じ行列が異なる方向の帯に含まれる重複を数える。
$$
 W_R(x)=\frac{R}{d_R}\int_{\mathbb S^1}
             \mathbf1_{\{|\theta^\top x|\le2d_R\}}\,d\theta . \tag{15}
$$
$|x|\le R$ で以下が成り立つ。
$$
 \begin{aligned}
 W_R(x)&\le C\frac{R}{\max(|x|,d_R)}
             \mathbf1_{\{s(x)\le2d_R\}},\\
 s(x)\le d_R\quad&\Longrightarrow\quad
 W_R(x)\ge c\frac{R}{\max(|x|,d_R)} .
 \end{aligned} \tag{16}
$$
上界は大きい特異値が $|x|/\sqrt2$ 以上であることから従う。下界は小さい特異値に対応する左特異ベクトルから角度 $c\min(1,d_R/|x|)$ 以内を取ればよい。$x=0$ では直接従う。

### 5.1　中心での重複

$\lambda=\mu,\nu$ のどちらでも、(5) と $R/d_R=R^2/(bH)\le R^2/\delta^2$ から
$$
 \int_{|x|\le\delta} W_R(x)d\lambda(x)
       \lesssim ZR^2\delta^4,\qquad
 \int_{|x|\le R} W_R(x)d\lambda(x)
       \lesssim ZR^4\delta^2 . \tag{17}
$$
第二式では、$\delta\le |x|\asymp u\le O(R)$ の各帯で $s(x)\le2d_R\le2\delta$ の行列が、階数1以下の行列の $2\delta$ 近傍にあることを使う。後者の中心は $\theta v^\top$、$|v|=O(u)$ と書け、角度を $\delta/u$、三成分を $\delta$ で刻むと $O((u/\delta)^4)$ 個の $O(\delta)$ 球で足りる。重みは $O(R/u)$ なので総和は $\lesssim ZR^4\delta^2$。中心も第一式で収まる。

特に二つの変位の一方が $\delta$ 球内なら、他方の全重み付き質量を使っても寄与は $O(Z^2\delta^6R^6)$。小さい方に現れる重複 $R/d_R$ を、もう一方もほぼ階数1という制約で吸収した。両測度の単なる球の質量だけを用いると、この重複の分を失う。

### 5.2　角度を固定して縮める

$|y|\ge\delta$ を固定し、(15) で $\theta$ も固定する。$x=\theta v^\top+\theta^\perp w^\top$ と分解する。制約
$$
 |\theta^\top x|\le2d_R,\qquad |xy^\top|\le H
$$
は $x$ に関して原点対称な凸制約である。$|v|\le2d_R$ なので三方向が既に幅 $O(r)$。さらに $|y w|\le H$ と $|y|\ge\delta$ から、$w$ の少なくとも一方向は $O(H/\delta)=O(r)$。従って自由な方向は高々二つであり (9) の費用は $C b^2$ 以下である。角度積分に戻せば
$$
 \int_{|x|\le R}\mathbf1_{\{|xy^\top|\le H\}} W_R(x)\,d\mu(x)
 \le C b^2\int_{|x|\le r}\mathbf1_{\{|xy^\top|\le H\}} W_R(x)\,d\mu(x). \tag{18}
$$
右辺で $|x|\le\delta$ の部分は (17) で別に扱う。それ以外では $d_r=b d_R\le\delta$ と (16) より
$$
 W_R(x)\le Cb\,W_r(x)\qquad(\delta\le|x|\le r). \tag{19}
$$
実際、$W_R(x)>0$ なら $s(x)\le2d_R\le d_r$ なので、新しい重みに下界が使える。従って片側の費用は $C b^3$。

最初に $|y|\le\delta$ を (17) で除き、(18)–(19) を $x$ に適用する。今度は $\delta\le |x|\le r$ を固定して $y$ に同じ操作を行う。その前に $y$ の下限は外してよい。二度目の縮小後の中心では、$y$ の重み付き中心質量 $O(ZR^2\delta^4)$ に $x$ の全重み付き質量 $O(Zr^4\delta^2)$ を掛ければ足りる。以上より
$$
 I_3(R)\le C b^6 I_3(r)+C_{a,b}Z^2\delta^6R^6 . \tag{20}
$$

## 6　反復の損失

$U_j(R)=I_j(R)/(\delta^6R^6)$ とする。(13), (14), (20) を割ると
$$
 \begin{aligned}
 U_3(R)&\le C U_3(r)+C_{a,b}Z^2,\\
 U_2(R)&\le C U_2(r)+C_{a,b}(U_3(R)+Z^2),\\
 U_1(R)&\le C U_1(r)+C_{a,b}U_2(R).
 \end{aligned} \tag{21}
$$
対角の $C\ge2$ は $b$ に依存しない。$R=R_0$ から $b$ で割っていき、初めて $R<5ab^3\delta$ となる段で停止する。停止半径は固定した $a,b$ の下で $\delta$ と同程度である。各球の質量は $O_{a,b}(Z\delta^6)$、重みも $O_{a,b}(1)$ なので、ここで $U_j\le C_{a,b}Z^2$ である。

段数を $N$ とする。第一式を先に解き、第二式、第三式の順に代入すれば
$$
 U_1(R_0)\le C_{a,b,R_0}Z^2(1+N)^2 C^N,\qquad
 N\le \log_b(1/\delta)+O_{a,b,R_0}(1). \tag{22}
$$
段階を移る項の大きな定数は各経路で高々二度しか掛からない。$C^N$ の $h$ に関する損失指数は $\log C/(2\log b)$。任意の $\epsilon>0$ に対し先に $b$ を十分大きく固定し、次いで $h\downarrow0$ とする。(5) の $Z$ は各段階で乗算されていない。これで $\delta^6=h^3$ より補題2が従う。$\square$

## 7　三次元の積分から時間平均へ

対称行列空間に正規直交座標 $S_1,S_2,S_3$ を入れる。この節の添字は行列の座標を表す。時刻曲線 $S_t$ の固定近傍を含む有界球 $\mathcal D$ を取る。十分小さい固定 $c>0$ で
$$
 w(S)=\prod_{j=1}^3\left(\frac{\sin(c S_j)}{c S_j}\right)^2
$$
は $\mathcal D$ 上で正の下限を持つ。各因子は区間上の一様分布の特性関数の二乗である。従って通常の Fourier 変換 $\widehat w$ は有界かつ非負で、台は $[-2c,2c]^3$ に入る。(7) と Fubini より、固定した十分大きい $a\ge1$ に対して
$$
 \begin{aligned}
 \int_{\mathcal D}P(S)\,dS
 &\lesssim \int w(S)P(S)\,dS\\
 &=\iint \widehat w(-\mathcal B(x,y)/h)\,d\mu(x)d\nu(y)\\
 &\lesssim (\mu\otimes\nu)\{|\mathcal B|\le ah\}
 \lesssim_* h^3 .
 \end{aligned} \tag{23}
$$
最後は $R_0=2M+1$ とした (10) とその外の尾の評価である。通常の変換には指数 $e^{-i\langle S,\xi\rangle}$ と測度 $dS$ を使った。

**時間曲線への制限。** (7) の周波数 $h^{-1}\mathcal B$ は、全質量 $O(h^\infty)$ の例外を除き $|\mathcal B|\le R_0^2$ に由来する。この球で1となる滑らかなコンパクト台の関数を $\zeta$ とし、通常の Fourier 変数 $\xi$ に乗数 $\zeta(h\xi)$ を挿入する。逆変換の急減衰と $P\ge0$ から、任意に大きい $N$ について
$$
 P(S_t)\le C_N h^{-3}\int
 (1+|S_t-S|/h)^{-N}P(S)\,dS+O(h^\infty). \tag{24}
$$
$\mathcal D$ の外は $P\le1$ と曲線からの正の距離により、$N$ を大きくして例えば $O(h^4)$ にできる。$S'_t\ne0$ なので $I$ を十分短く取れば、一つの固定方向への射影速度が区間全体で正の定数以上になる。この座標で積分すれば一様に
$$
 \sup_S\int_I(1+|S_t-S|/h)^{-N}\,dt\lesssim h .
$$
従って (6), (23), (24) と $\inf_I|\det A_t|>0$ より
$$
 \boxed{\displaystyle
 \int_I\widetilde P_h(t)\,dt
 \lesssim h^{-2}\int_{\mathcal D}P(S)\,dS+O(h^4)
 \lesssim_* h .} \tag{25}
$$
$h^{-2}$ は三次元の平均を一次元の曲線に戻す費用である。二時刻間の距離に応じた窓幅の調整はここで不要となる。

## 8　エントロピーの下界

(25) は近似状態についての評価である。固定した $0<\beta<\alpha<1$ に対し $h=2^{-n}$ と置くと
$$
 |\{t\in I:\widetilde P_h(t)>h^\alpha\}|
 \le C_\epsilon h^{1-\alpha-\epsilon}
$$
となり、$0<\epsilon<1-\alpha$ なら $n$ に関する和は有限。Borel–Cantelli によりほとんど全ての時刻で、十分大きい $n$ に対して $\widetilde P_h(t)\le h^\alpha$ となる。

真の縮約を $\rho_1$、近似した縮約を $\widetilde\rho_1$ とし、$\rho_1$ の固有値が $h^\beta$ より大きい部分への射影を $\Pi$ と置く。$\operatorname{rank}\Pi\le h^{-\beta}$ で、(3)、ユニタリ性、部分跡の縮小性より
$$
 \begin{aligned}
 \operatorname{Tr}(\Pi\rho_1)
 &\le\|\rho_1-\widetilde\rho_1\|_1+
       \sqrt{\operatorname{rank}\Pi\,\widetilde P_h(t)}\\
 &\le C/M+o(1)+h^{(\alpha-\beta)/2}.
 \end{aligned}
$$
残る固有値は全て $h^\beta$ 以下。従って $S_1(h,t)\ge\beta L(1-\operatorname{Tr}(\Pi\rho_1))$。正則時刻の可算個の区間被覆、整数 $M$、有理数 $\beta<\alpha<1$ に共通の全測度集合で $n\to\infty$ の下極限を取る。さらに $M\to\infty$、$\beta\uparrow1$ として (2) が得られる。$\square$

## 9　一般の初期情報量と結論の範囲

**系。** $0<s\le3$、$\alpha_0=1/2-s/6$ とする。両粒子の二次モーメント条件を保ち、両方で
$$
 H(X_i^{\alpha_0})=o(L),\qquad H(X_i^{1/2})=sL+o(L)
$$
なら、ほとんど全ての時刻で
$$
 \boxed{\displaystyle \liminf_n \frac{S_1(2^{-n},t)}{n}\ge\frac{s}{3}.} \tag{26}
$$
特に第II部と同じ初期情報量曲線 $6(\alpha-1/3)_+$ を持つ調和系では $1/3$ である。

**証明。** [補遺2 §9](harmonic-gram.md) の拡大を用いる。$\ell=h^{\alpha_0}$ とし、$\ell$ セルの確率が $h^{\eta_h}$ 以上のものを残す。$\eta_h\downarrow0$ を十分遅く選べば捨てる質量は $H(X_i^{\alpha_0})/(\eta_h L)=o(1)$。残る $h^{-o(1)}$ 個の粗いセルに交わる細かいセルは高々 $h^{-s-o(1)}$ 個である。

固定 $\epsilon>0$ で確率 $h^{s-\epsilon}$ を超える細かいセルは高々 $h^{-s+\epsilon}$ 個。そのうち残した領域の質量を $u$ とすると、エントロピーを群別に抑えて $s-o(1)\le u(s-\epsilon)+(1-u)(s+o(1))$。ここで捨てた確率 $p=o(1)$ の群の寄与は、セル番号の条件付き二次モーメントが $O(1/(ph))$ なので格子ガウスとの比較で $O(p\log(C/(ph)))=o(L)$。従って $u=o(1)$ である。$\epsilon$ を十分遅く0に近づけてもよい。

残る各粗いセルの部分 $E_j$ ごとに $\phi_j=W^*\mathbf1_{E_j}W\psi$ とする。和は元の状態とノルムで $o(1)$ しか違わない。各項はノルム1以下、$\sup Q_{\phi_j}\lesssim_*h^s$。セル中心を変位で原点へ移し、$x=\ell X$ で等長に拡大する。波束中心は位置と運動量がともに $\ell$ で割られて固定有界領域に入る。有効な半古典パラメータは $\widehat h=h/\ell^2=h^{s/3}$、$h^s=\widehat h^3$ である。よって (3) の局所上界以降を各項に一様に適用できる。二次斉次性から時間は同じで、中心変位は発展後も粒子別のユニタリである。

積の展開の項数は $N=h^{-o(1)}$。各項の出力の係数核を $Y_j(t)$ とすれば、縮約の二乗トレースは Schatten ノルムの $\|Y_j(t)\|_4^4$ である。三角不等式、Hölder と (25) から
$$
 \int_I\Big\|\sum_jY_j(t)\Big\|_4^4 dt
 \le N^3\sum_j\int_I\|Y_j(t)\|_4^4dt
 \lesssim_* \widehat h=h^{s/3}.
$$
中心を移すのは各項のノルム評価だけで、和は元の座標で取る。§8 の指数1を $s/3$ に、近似誤差を $o(1)$ に替えればよい。$\square$

**射程。** 例外集合は固定した初期状態族に依存する。あらかじめ指定した可算個の時刻で係数を0にできる第IV部の構成と両立する。全ての実数 $h\downarrow0$ に沿う下極限、係数1を正測度で達成する入力、下界1の最適性、ニュートン相互作用での同じ下界はここでは示していない。

## 10　有限検算

[検算コード](../../multiscale/harmonic_endpoint_checks.py)を作業フォルダで `python -B multiscale/harmonic_endpoint_checks.py` として実行できる。[参照出力](../../multiscale/harmonic-endpoint-results.txt)には次を収めた。

- 調和流の7例でトレース、対称性、速度を照合した。(7) の位相を検算し、対称行列を標準ガウスで平均した場合の値を $32^3$ 点の求積と比較した。(23) では Fourier 側の台を有限にするため別の重みを使った。
- (12) の上界を4096組で検査し、三段階の縮小と時間曲線への制限の指数を有理数で照合した。
- 格子幅 $1/3,1/5,1/7,1/9$ で対称部分が小さい組を数えた。これは有限の数え上げ模型で、純粋状態の実現は仮定しない。対数因子などを含み得るため、(10) の定数が $h$ に一様という主張もしていない。

以上は式の有限検査である。連続系の極限の根拠は §§2–9 の解析にある。
