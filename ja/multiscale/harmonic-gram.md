# 第IV部 補遺2　三時刻の相関と調和二体系の下界

2027年1月1日　[研究草稿 PDF](../output/pdf/harmonic-gram.pdf)　[第IV部](harmonic.md)・[二時刻の補遺](harmonic-midpoint.md)　専門家による査読・形式検証は未実施。

## 1　結論

前補遺の $2/3$ は同じ仮定で **$3/4$** に改善できる。さらに、二時刻の行列差の小さい特異値まで使うと **$9/10$** が得られる。§6 で $3/4$ の評価を完結させ、§7 で強める。エントロピーへの移行は両者に共通である。

三次元の区別できる等質量の二粒子を考える。質量を1とし、外部トラップを入れない。
$$
 H_h=-\frac{h^2}{2}(\Delta_1+\Delta_2)+\frac{k}{2}|x_1-x_2|^2,\quad
 k>0,\qquad L=\log_2(1/h),\qquad \delta=\sqrt h .
$$
各 $h$ で観測時刻に依存しない規格化純粋積 $\psi_{1,h}\otimes\psi_{2,h}$ を固定する。$S_1(h,t)$ は発展 $e^{-itH_h/h}$ 後の粒子1の縮約のフォン・ノイマンエントロピー（ビット）。初期 Husimi 測定の位相空間を一辺 $h^\alpha$ の半開立方体に分け、その番号を $X_i^\alpha$ とする。

**定理。** 両粒子 $i=1,2$ について
$$
 \langle |x|^2+|-ih\nabla|^2\rangle_{\psi_{i,h}}=O(1),
 \qquad H(X_i^{1/2})=3L+o(L) \tag{1}
$$
とする。Lebesgue ほとんど全ての $t$ で
$$
 \boxed{\displaystyle \liminf_{n\to\infty}
 \frac{S_1(2^{-n},t)}{n}\ \ge\ \frac9{10}\ >\ \frac34 .} \tag{2}
$$
従って通常の極限 $c(t)=\lim_{h\downarrow0}S_1(h,t)/L$ が存在して $c(t)<9/10$ となる時刻の集合は零集合である。最大情報量曲線 $6\alpha$ は (1) を満たす。一般の曲線については §9 で述べる。

**三時刻の役割。** 同じ入力変位に対し、時刻 $t,s,u$ に対応する三つの階数1作用素を順に掛ける。中央の $s$ で左右をまとめると、非負の三重積分値が得られる。これを評価する核には二時刻の変位の**差**が現れる。三時刻が独立な三つの幾何条件を与えるという仮定は要らない。同じ上界は Gram 作用素のノルムから直接にも従う。従ってこの証明から時刻数 $n$ と下界 $n/(n+1)$ の一般則は導けない。

以下、$A\lesssim_* B$ は任意の $\epsilon>0$ に対して $A\le C_\epsilon h^{-\epsilon}B$ の意。$\lesssim$ ではこの損失はない。定数は固定した切断半径と正則な小閉区間に依存してよい。

## 2　入力の切断と交差曖昧度関数

### 2.1　近似入力

内積は第二変数で線形とする。$z=(q,p)$ に対し
$$
 \begin{aligned}
 D(z)f(x)&=e^{ip\cdot(x-q/2)/h}f(x-q),\qquad
 g_z=D(z)g_0,\quad g_0(x)=(\pi h)^{-3/4}e^{-|x|^2/(2h)},\\
 d\nu(z)&=(2\pi h)^{-3}dz,\quad W\psi(z)=\langle g_z,\psi\rangle,
 \qquad Q_\psi=|W\psi|^2 .
 \end{aligned}
$$
$W$ は運動量についての Plancherel とガウス積分により等長。$Q_\psi d\nu$ が Husimi 確率である。

各因子について $\delta$ セルの確率を $p_j$、中心を $z_j$ と書く。$q_j$ を $h^3 e^{-|z_j|^2}$ に比例する確率とする。規格化定数は上下から正定数で抑えられる。Husimi 測定が各座標の二次モーメントに加える量は $h/2$ なので、(1) から
$$
 D_{\rm KL}(p\Vert q)=3L-H(p)+O(1)=o(L).
$$
相対エントロピー和の負部分の絶対値は $1/(e\ln 2)$ 以下である。従って $\epsilon_h\downarrow0$ を十分遅く取れば、$p_j>h^{3-\epsilon_h}$ のセルの総質量は $o(1)$ となる。

大きい固定半径 $M$ を取り、残ったセルの合併と $|z|\le M$ の共通部分を $E$ とする。各粒子で規格化せず $\phi=W^*\mathbf1_E W\psi$ と置く。すると
$$
 \|\phi\|\le1,\qquad
 \|\psi-\phi\|\le C/M+o(1),\qquad
 \sup Q_\phi\lesssim_* h^3 . \tag{3}
$$
最初の二つは等長性と二次モーメントから従う。最後は $|\langle g_z,g_w\rangle|=e^{-|z-w|^2/(4h)}$ を使い、各セルで Cauchy–Schwarz を適用してガウスの格子和を取る。各セルの $\nu$ 体積は一定である。

### 2.2　任意の試験ベクトルに一様な評価

$\|\xi\|\le1$ を任意に取り、$C_{\xi,\phi}(z)=|\langle\xi,D(z)\phi\rangle|^2$ と置く。$Q$ を一辺 $h$ の格子立方体とすると、固定した $C_0$ について
$$
 \begin{aligned}
 \sup_w\int_{B(w,C_0\delta)} C_{\xi,\phi}\,d\nu&\lesssim_* h^3,\\
 \sup_w\sum_{Q\cap B(w,C_0\delta)\ne\varnothing}
                  \sup_{z\in Q} C_{\xi,\phi}(z)&\lesssim_*1 .
 \end{aligned}\tag{4}
$$
ここで $\xi$ に局在性やモーメント条件は課さない。この一様性を §4 で使う。

**証明。** $\chi_\eta(w)=\langle\eta,D(w)\eta\rangle$ とする。Weyl 係数の Plancherel は、作用素核 $T(x+q/2,x-q/2)$ を $x$ から $p$ に Fourier 変換して得られる。特に $\int C_{\xi,\phi}\,d\nu=\|\xi\|^2\|\phi\|^2$。$\sigma(w,z)=p_w\cdot q_z-q_w\cdot p_z$ とし、変換を $\widehat H(w)=\int e^{i\sigma(w,z)/h}H(z)\,d\nu(z)$ とする。二つの階数1作用素の Hilbert–Schmidt 内積に同じ公式と変位共役の式を使うと $\widehat C_{\xi,\phi}=\chi_\xi\overline{\chi_\phi}$ を得る。$\chi_{g_0}(w)=e^{-|w|^2/(4h)}$ だから
$$
 \int C_{\xi,\phi}(z)e^{-|z-w|^2/(2h)}d\nu(z)
 =\int Q_\xi(y)Q_\phi(y-w)d\nu(y)\lesssim_* h^3 . \tag{5}
$$
これで第一式を得る。

$\phi$ の波束積分の係数の $L^1(d\nu)$ ノルムは $O_M(h^{-3/2})$。従って $|w|>2M+1$ で $|\chi_\phi(w)|$ は $O_M(h^{-3})e^{-(|w|-2M)^2/(4h)}$ 以下であり、積分した尾も $O(h^\infty)$ である。$|\chi_\xi|\le1$ なので、Fourier 側で半径 $2M+1$ まで1となる滑らかな固定コンパクト台の切断を挿入できる。その逆変換で畳み込み、任意に大きい $N$ について
$$
 C_{\xi,\phi}(z)\le C_{M,N}h^{-6}
 \int (1+|z-y|/h)^{-N} C_{\xi,\phi}(y)\,dy+O(h^\infty).
$$
各細かいセルで上限を取って足す。$|y-w|\le(C_0+2)\delta$ で減衰因子の和は有界、第一式よりその範囲の $C_{\xi,\phi}\,dy$ の質量は $\lesssim_*h^6$。外側は $\delta/h=h^{-1/2}$ と全質量上界から任意のべきで小さくできる。これで (4) が従う。$\square$

特に曲線 $z(t)$ が直径 $O(\delta)$ の球内にあり、固定単位ベクトル方向の速度が区間を通して $c\beta$ 以上なら、区間内の任意の可測部分集合 $D_0$ 上で
$$
 \int_{D_0} |\langle\xi,D(z(t))\phi\rangle|^2dt\lesssim_* h/\beta . \tag{6}
$$
一つの $h$ セルにいる時間が $O(h/\beta)$ だからである。

## 3　調和系から得る曲線

$\omega=\sqrt{2k}$ とする。一軸の重心と相対モードの逆時間の行列から
$$
 \begin{aligned}
 F_t&=\begin{pmatrix}1&-t\\0&1\end{pmatrix},\quad
 O_t=\begin{pmatrix}\cos(\omega t)&-\sin(\omega t)/\omega\\
 \omega\sin(\omega t)&\cos(\omega t)\end{pmatrix},\\
 A_t&=(F_t+O_t)/2,\qquad B_t=(F_t-O_t)/2,\qquad K_t=B_t A_t^{-1}
 \end{aligned}
$$
を作る。$\det A_t$ は実解析的で $\det A_0=1$。零点を除いた小閉区間 $I$ で議論する。変位 $x\in\mathbb R^6$ は $2\times3$ 行列と見て、各行列を左から作用させる。ノルムには Frobenius ノルムを用いる。

$G=C_{\phi_2,\phi_2}$、$d\mu=C_{\phi_1,\phi_1}d\nu$ とする。二次発展で粒子1の変位 $D(v)$ を引き戻すと $D(A_tv)\otimes D(B_tv)$ となる。これは Heisenberg 方程式を二モードに分けて解き、線形形式を指数化すれば分かる。積状態で期待値を取り、縮約の Weyl 係数に Plancherel を使い、$x=A_tv$ と置く。近似入力を発展させた縮約 $\widetilde\rho_1$ の二乗トレースは
$$
 \widetilde P_h(t)=\operatorname{Tr}\widetilde\rho_1^2
 =|\det A_t|^{-3}\int G(K_tx)\,d\mu(x). \tag{7}
$$
$\mu$ の質量は1以下で、§2.2 より $|x|>2M+1$ の尾は $O(h^\infty)$。以後は $\mu$ をこの固定球内に制限する。

**二方向の回転。** $Z_t=(I_2+O_tF_t^{-1})^{-1}$ とし、標準基底を $e_1,e_2$ と書く。$K_t=2Z_t-I_2$ と $(O_tF_t^{-1})'=\omega^2 O_te_2e_1^\top F_t^{-1}$ から
$$
 K'_t=a_t b_t^\top,\qquad
 a_t=Z_t O_t e_2,\qquad b_t^\top=-2\omega^2 e_1^\top F_t^{-1}Z_t . \tag{8}
$$
$Z'_tO_te_2$ は $a_t$ と平行で $O'_te_2=-O_te_1$ なので、$\det(a_t,a'_t)=\det Z_t\ne0$。また $\det(O_tF_t^{-1})=1$ から二次行列の逆行列公式で $\operatorname{tr}Z_t=1$。従って $\operatorname{tr}K'_t=b_t^\top a_t=0$。両ベクトルは非零で直交し、$\det(b_t,b'_t)\ne0$ も従う。$I$ を短く取ると
$$
 |\det(a_t,a_s)|\gtrsim |t-s|,\qquad
 |\det(b_t,b_s)|\gtrsim |t-s|\qquad(t,s\in I). \tag{9}
$$
各行列と必要な導関数は少し広い正則区間で有界とする。

## 4　三時刻の積を中央で分ける

### 4.1　速度帯と時間窓

$v_t(x)=|b_t^\top x|$ と置く。$|K'_tx|\asymp v_t(x)$ であり、$\beta\ge\delta$ に対し
$$
 \mu\{v_t(x)\le C\beta\}\lesssim_*\beta^3 . \tag{10}
$$
三方向の幅が $O(\beta)$、残り三方向が有界の箱を $\delta$ 球で覆い (4) を使った。$v_t(x)<\delta$ の寄与は $G\le1$ から $\lesssim_*\delta^3$。残りは $\beta=\delta,2\delta,\ldots$ と有界な速度まで分け、
$$
 p_\beta=\int d\mu(x)\int_I
 \mathbf1_{\{\beta\le v_t(x)<2\beta\}}G(K_tx)\,dt
$$
を評価する。

時間窓の上限 $R_*$ は後で指定する。$R=c_0\min(\beta,R_*)$ とし、$I$ を長さ $R$ の窓 $J$ に分割する。最後だけ短くてよい。$D_J(x)$ を $J$ 内でこの速度帯に入る時刻の集合とする。$c_0$ を十分小さく取ると、$D_J(x)$ が空でないとき $J$ 全体で $v_t(x)\asymp\beta$。さらに $K'_t x$ は固定方向に $\gtrsim\beta$ の射影を持つ。いずれも $|x|$ と導関数の有界性から従う。(10) を窓の中央に使えば
$$
 \sum_J\mu\{x:D_J(x)\ne\varnothing\}\lesssim_*\beta^3/R. \tag{11}
$$

### 4.2　三時刻相関

$x,J$ を固定し、$D_J(x)$ 上で $w_t=D(K_tx)\phi_2$、$(T\xi)(t)=\langle w_t,\xi\rangle$ と置く。
$B=T^*T=\int |w_t\rangle\langle w_t|\,dt$、$\Gamma=TT^*$、$f=T\phi_2$ と書く。このとき $p=\|f\|_2^2=\int_{D_J(x)}G(K_tx)dt$ である。$\|\phi_2\|\le1$ より、$B$ のスペクトル測度の不足質量を0に置き、非負軸上の凸関数 $r^3$ を使うと
$$
 \begin{aligned}
 p^3&\le\langle\phi_2,B^3\phi_2\rangle\\
 &=\iiint_{D_J(x)^3}\overline{f(t)}
   \Gamma(t,s)\Gamma(s,u)f(u)\,dt\,ds\,du
 =\|\Gamma f\|_2^2 .
 \end{aligned} \tag{12}
$$
$\Gamma(t,s)=\langle w_t,w_s\rangle$。三重積分の被積分関数は一般に複素数である。中央の時刻 $s$ に対して左右を共役な組にした後に非負性を使う。Weyl 関係により
$$
 |\Gamma(t,s)|^2=G((K_s-K_t)x). \tag{13}
$$
前補遺の同時寄与 $G(K_tx)G(K_sx)$ と異なり、ここで数える対象は差変位である。

### 4.3　近い時刻と離れた時刻

$J$ を左から長さ $\delta/\beta$ の小区間に切る。末尾は短くてよい。各小区間と $D_J(x)$ の共通部分への $T$ の制限を $T_i$ とする。軌跡の直径は $O(\delta)$ なので、任意の試験ベクトルに対する (6) から $\|T_i\|^2\lesssim_*h/\beta$。$\Gamma$ のうち $|i-j|\le1$ のブロック $T_i T_j^*$ を残した作用素を $N$、残りを $F$ と書く。各行・各列に高々三ブロックなので $\|N\|\lesssim_*h/\beta$。

$F$ の Hilbert–Schmidt ノルムを $q_J(x)$ とする。(12) の右辺を $p(\|N\|+q_J(x))^2$ で抑えれば、$p>0$ では $p$ を消して $p\le\|N\|+q_J(x)$。$p=0$ でも成り立つ。$F$ には $\delta/\beta\le |s-t|\le R$ の対だけが入る。(11) と Cauchy–Schwarz で
$$
 \boxed{\displaystyle
 p_\beta\lesssim_* \frac{h\beta^2}{R}
 +\left(\frac{\beta^3}{R}\,\mathcal E_\beta\right)^{1/2},
 \qquad \mathcal E_\beta=\sum_J \int q_J(x)^2\,d\mu(x).} \tag{14}
$$
$R<\delta/\beta$ なら第二項は0となる。速度の小さい帯にも同じ式が使える。

## 5　差変位を数える三つの量

(13) により $\mathcal E_\beta$ は差変位での $G$ の積分である。$s>t$ 側を取り、$m=(s+t)/2$、$u=s-t$、$U\le u<2U$ とする。$U$ は $\delta/\beta$ から $R$ まで2倍刻みで、$u\le R$ に制限する。逆側は対称である。$dt\,ds=dm\,du$。以下の変位を考える。
$$
 D_{m,u}=K_{m+u/2}-K_{m-u/2}
       =u a_m b_m^\top+u^3 E(m,u),\qquad y=D_{m,u}x . \tag{15}
$$
$E$ とその一階導関数は中点展開から一様有界。$v_m(x)\asymp\beta$、$U\le c_0\beta$ である。

この帯で取り得る $y$ を半径 $O(\delta)$ の球 $\mathcal N_U$ 個で覆う。一つの $h$ セル $Q$ を固定して、$y\in Q$ を実現できる $x$ の $\mu$ 質量の一様上界を $\mathcal M_U$、さらに $x$ も固定したときの $(m,u)$ の面積の一様上界を $\mathcal A_U$ とする。この帯の寄与は
$$
 \mathcal E_{\beta,U}\lesssim_*
          \mathcal N_U\,\mathcal M_U\,\mathcal A_U . \tag{16}
$$
実際、各 $Q$ の費用は $\sup_Q G$ と後二者の積以下であり、各粗い球内で (4) を使える。異なる窓の時刻対は互いに素なので、全区間 $I$ で一度だけ数える。ここに窓数を掛ける必要はない。

### 5.1　出力の被覆

$D_*=\max(\delta,U^3)$ と置く。$U\beta\ge\delta$ かつ $U\lesssim\beta$ なので $D_*\lesssim U\beta$。$m$ を幅 $D_* /(U\beta)$ で分ける。各片の中心 $m_0$ で $a_{m_0}$ に平行な三成分は $O(U\beta)$、垂直な三成分は $O(D_*)$。これは (15) の主項の方向の変化と剰余の上界による。従って
$$
 \mathcal N_U\lesssim
 \frac{U\beta}{D_*}\left(\frac{U\beta}{\delta}\right)^3
 \left(\frac{D_*}{\delta}\right)^3
 =\left(\frac{U\beta}{\delta}\right)^4
 \max\left(1,\frac{U^3}{\delta}\right)^2 . \tag{17}
$$

### 5.2　入力を固定したときの時刻対の面積

三列のどれか $j$ で $\ell(m)=b_m^\top x_j$ が $|\ell(m)|\gtrsim\beta$ を満たす。列ごとに分け、$d=u\ell(m)$ と置く。$y$ の第 $j$ 列は $d a_m+u^3 E(m,u)x_j$ で、$|d|\asymp U\beta$。任意の二組の差を $\Delta$ で表すと、(9) より
$$
 |d a_m-\widetilde d a_{\widetilde m}|
 \gtrsim |\Delta d|+U\beta|\Delta m| .
$$
$a_m$ との行列式を取れば第二項、次に $a_m$ の Lipschitz 性で第一項が従う。さらに
$$
 \begin{aligned}
 |\Delta u|&\lesssim (|\Delta d|+U|\Delta m|)/\beta,\\
 |\Delta(u^3 E x_j)|&\lesssim U^2|\Delta u|+U^3|\Delta m| .
 \end{aligned}
$$
従って剰余の差は主項の差の $O(U^2/\beta+U^2/\beta^2)$ 倍。$\beta$ は有界なので固定した $c_0$ を十分小さくして吸収できる。同じ $Q$ に入る組の $m$ は幅 $O(h/(U\beta))$ の区間に入り、各 $m$ で $u$ の幅は $O(h/\beta)$ である。三列を合わせて
$$
 \mathcal A_U\lesssim \frac{h^2}{U\beta^2}. \tag{18}
$$
局所的なヤコビアンの下界だけに頼らず、同じセルに入る全ての組を比較した。

### 5.3　入力も動かしたときの中点の制限

同じ $Q$ に入る実現を一つ $(m_0,u_0,x_0)$ として取る。他の実現の $y$ を左から $a_{m_0}$ に垂直な方向へ射影する。(15) の主項の射影の長さは (9) から $\gtrsim U\beta|m-m_0|$。二つの剰余は $O(U^3)$、二つの $y$ の差は $O(h)$ なので
$$
 |m-m_0|\lesssim \frac{h/U+U^2}{\beta}. \tag{19}
$$
この式は $x$ が異なる場合にも成立する。(18) の証明で得た、同じ $x$ に対する幅とは使い分ける。

## 6　第一段階　下界 3/4

$R_*=\delta^{1/2}$ とする。このとき $U^2\le\delta$ かつ $h/U\le\delta\beta$ なので (19) の右辺は $O(\delta/\beta)$。$z_0=b_{m_0}^\top x_0$ とし、(15) の二つの値の差を右から $z_0$ に直交する二次元部分空間へ射影すると
$$
 \operatorname{dist}(b_m^\top x,\mathbb R z_0)
 \lesssim h/U+U^2 .
$$
$m$ を $m_0$ に戻すと右辺は $O(\delta/\beta)$ に増える。$|b_{m_0}^\top x|\lesssim\beta$ も成り立つ。実際、遠い対があるとき $\delta/\beta\le R\le c_0\beta$ である。従って $b_{m_0}^\top x$ の三成分の幅は、適切な座標で $O(\beta),O(\delta/\beta),O(\delta/\beta)$。他の三成分は有界である。$\delta$ 球の被覆と (4) より
$$
 \mathcal M_U\lesssim_* \beta(\delta/\beta)^2=\delta^2/\beta . \tag{20}
$$
$\beta$ の上限は固定されているので、幅が $\delta$ より小さければ定数倍の範囲で $\delta$ に広げてよい。

$U^3\le\delta$ だから (16)–(18), (20) から
$$
 \mathcal E_{\beta,U}\lesssim_*
 \left(\frac{U\beta}{\delta}\right)^4
 \frac{\delta^2}{\beta}\frac{h^2}{U\beta^2}
 =\frac{h^2 U^3\beta}{\delta^2}.
$$
$U$ を足し (14) に入れると
$$
 p_\beta\lesssim_* \frac{h\beta^2}{R}
                +\frac{hR\beta^2}{\delta}\lesssim_* h^{3/4}. \tag{21}
$$
実際 $R=c_0\min(\beta,\delta^{1/2})$ で、第一項は $O(h\beta+h\beta^2/\delta^{1/2})$、第二項は $O(h\beta^2/\delta^{1/2})$。速度帯数は $O(L)$ なので、(7) より
$$
 \boxed{\displaystyle \int_I\widetilde P_h(t)\,dt\lesssim_*h^{3/4}.} \tag{22}
$$
ここで §8 に進めば $3/4$ が従う。次節では (20) をさらに改善する。

## 7　第二段階　小さい特異値から下界 9/10 へ

### 7.1　行列差の二つの尺度

今度は $R_*=\delta^{1/5}$ と取る。これ以降は §6 の $U^2\le\delta$ を使わない。(15) の行列差の特異値はそれぞれ $U$ と $U^3$ に上下から定数倍で比較できる。実際、$D_{m,u}$ は $a_r b_r^\top$ の区間 $[m-u/2,m+u/2]$ 上の積分なので
$$
 \det D_{m,u}
 =\frac12\iint \det(a_r,a_s)\det(b_r,b_s)\,dr\,ds
 =\frac{u^4}{12}\det(a_m,a'_m)\det(b_m,b'_m)+O(u^6). \tag{23}
$$
第一式は二列の行列式を展開して $r,s$ を対称化したもの。第二式は中点での Taylor 展開で、奇数次は消える。(9) によって絶対値は $U^4$ と同程度である。最大特異値は (15) から $U$ と同程度だから、小さい方は $U^3$ と同程度になる。

### 7.2　一つの細かい出力セルと両立する入力の質量

次の評価が改善の中心である。
$$
 \boxed{\displaystyle \eta=\min\{1,\max(\delta,h/U^3)\},
 \qquad \mathcal M_U\lesssim_*\delta^2\eta^2 .} \tag{24}
$$
$h$ セル $Q$ を固定する。§5.3 の (19) で得た $m$ の区間と $u\in[U,2U]$ を、それぞれ次の刻みで区切る。
$$
 \lambda_m=\frac{\max(h/U,\delta U^2)}{\beta},\qquad
 \lambda_u=U\delta . \tag{25}
$$
$m$ の区画数は $O(1/\eta)$。これは $(h/U+U^2)/\max(h/U,\delta U^2)\lesssim1/\eta$ による。$u$ の区画数は $O(1/\delta)$。また $U\beta\ge\delta$ と $U\lesssim\beta$ から $\lambda_m\lesssim\delta$。

空でない各区画の代表を $(m_1,u_1,x_1)$、$D_1=D_{m_1,u_1}$ とする。$P$ は $\mathbb R^2$ で $a_{m_1}$ 方向の単位行ベクトル、$P^\perp$ はその直交方向の単位行ベクトルとする。出力の各列に対して作用させる。同一区画の全実現について
$$
 \begin{aligned}
 |D_1(x-x_1)|&\lesssim U\delta,\\
 |P^\perp D_1(x-x_1)|&\lesssim h+\delta U^3 .
 \end{aligned} \tag{26}
$$
第一式は $|D_{m,u}x-D_1x_1|\lesssim h$ と、(15) の変化が $O(U\lambda_m+\lambda_u)$ であることから従う。$h\le U\beta\delta\lesssim U\delta$ を使った。

第二式では、$P^\perp$ が代表の主項を消す。他の主項の射影は $|b_m^\top x|\lesssim\beta$ から $O(U\beta\lambda_m)$。行列を変えるときは同じ $x$ に作用させるので、剰余の変化は $O(U^3\lambda_m+U^2\lambda_u)$。従って第二式の左辺は
$$
 \lesssim h+U\beta\lambda_m+U^3\lambda_m+U^2\lambda_u
 \lesssim h+\delta U^3 .
$$
ここで単に剰余そのものを $O(U^3)$ とするより、区画内での変化を使う効果が出る。

行をそれぞれの尺度で割った二次行列
$$
 H_1=\begin{pmatrix}U^{-1}P D_1\\ U^{-3}P^\perp D_1\end{pmatrix}
$$
は (15) から有界で、(23) から行列式の絶対値が正の定数以上。逆も一様有界である。(26) と $x$ の有界性から、$H_1(x-x_1)$ の上段三成分は $O(\delta)$、下段三成分は $O(\eta)$。従って各区画の入力は $O((\eta/\delta)^3)$ 個の $\delta$ 球で覆える。(4) による質量上界は $O_*(\delta^3\eta^3)$。これに区画数 $O(1/(\delta\eta))$ を掛けると (24) が得られる。

### 7.3　指数の計算

(16)–(18), (24) を組み合わせると
$$
 \mathcal E_{\beta,U}\lesssim_* h^2\beta^2
 \underbrace{\frac{U^3}{\delta^2}\eta^2
 \max(1,U^3/\delta)^2}_{\displaystyle \Lambda(U)} .
$$
$h=\delta^2$ より、三領域での値は
$$
 \Lambda(U)=
 \begin{cases}
 U^3/\delta^2 & U^3\le h,\\
 \delta^2/U^3 & h\le U^3\le\delta,\\
 U^9/\delta^2 & \delta\le U^3 .
 \end{cases}
$$
最初の二つは1以下。最後は $R^9/\delta^2$ 以下である。帯数の対数を吸収し、(14) に戻すと
$$
 \begin{aligned}
 \mathcal E_\beta&\lesssim_*h^2\beta^2(1+R^9/\delta^2),\\
 p_\beta &\lesssim_* \frac{h\beta^2}{R}
       +\frac{h\beta^{5/2}}{\sqrt R}
       +\frac{h\beta^{5/2}R^4}{\delta}.
 \end{aligned}\tag{27}
$$
$R=c_0\min(\beta,\delta^{1/5})$ である。$\beta\ge\delta^{1/5}$ なら右辺は $O_*(h/\delta^{1/5})$。$\beta<\delta^{1/5}$ なら最初の二項は $O(h\beta+h\beta^2)$、最後の項も $O(h/\delta^{1/5})$。従って (7) と速度帯の和より
$$
 \boxed{\displaystyle\int_I\widetilde P_h(t)\,dt
 \lesssim_*h/\delta^{1/5}=h^{9/10}.} \tag{28}
$$
速度が定数程度のとき、(27) の第一項と第三項が $R^5\asymp\delta$ で釣り合う。ここで指数 $9/10$ が決まる。

## 8　元の状態のエントロピー

(22) または (28) の指数を $\gamma$ と書き、$0<b<a<\gamma$ を固定する。$h=2^{-n}$ で、任意の $0<\epsilon<\gamma-a$ に対し
$$
 |\{t\in I:\widetilde P_h(t)>h^a\}|
 \le C_\epsilon h^{\gamma-a-\epsilon}.
$$
右辺の $n$ に関する和は有限。Borel–Cantelli により、ほとんど全ての時刻で十分大きい $n$ について $\widetilde P_h(t)\le h^a$ となる。

真の縮約を $\rho_1$ とし、固有値が $h^b$ より大きい部分への射影を $\Pi$ とする。$\operatorname{rank}\Pi\le h^{-b}$。(3)、発展のユニタリ性、部分跡の縮小性から
$$
 \begin{aligned}
 \operatorname{Tr}(\Pi\rho_1)
 &\le\|\rho_1-\widetilde\rho_1\|_1+
 \sqrt{\operatorname{rank}\Pi\ \widetilde P_h(t)}\\
 &\le C/M+o(1)+h^{(a-b)/2}.
 \end{aligned}
$$
ここで二つのベクトルのノルムが1以下なら、その外積の差のトレースノルムはベクトル差のノルムの2倍以下である。残りの固有値は全て $h^b$ 以下なので
$$
 S_1(h,t)\ge bL(1-\operatorname{Tr}(\Pi\rho_1)).
$$
正則な時刻の可算個の区間被覆、整数 $M$、有理数 $b<a<\gamma$ に共通の全測度集合を取る。$n\to\infty$ の下極限の後、$M\to\infty$、$b\uparrow\gamma$ とすれば (2) が従う。無限次元でのエントロピーの無条件な連続性は用いていない。$\square$

## 9　他の初期情報量曲線

**系。** 三次元で $0<s\le3$、$\alpha_0=1/2-s/6$ とし、(1) の二次モーメント条件を保つ。両粒子で
$$
 H(X_i^{\alpha_0})=o(L),\qquad H(X_i^{1/2})=sL+o(L)
$$
ならば、ほとんど全ての時刻で
$$
 \boxed{\displaystyle \liminf_n \frac{S_1(2^{-n},t)}{n}\ge\frac{3s}{10}.} \tag{29}
$$
§6 までの評価だけなら $s/4$。特に第II部と同じ曲線 $6(\alpha-1/3)_+$ をもつ**調和系**では、前補遺の $2/9$ から $1/4$ を経て $3/10$ に上がる。

**証明。** 前補遺 §8 の拡大を確認する。$\ell=h^{\alpha_0}$ とし、確率が $h^{\eta_h}$ 以上の $\ell$ セルを残す。$\eta_h\downarrow0$ を十分遅く選ぶと、捨てる確率は $H(X_i^{\alpha_0})/(\eta_h L)=o(1)$。残る $h^{-o(1)}$ 個の粗いセルに交わる細かいセルは高々 $h^{-s-o(1)}$ 個である。

一辺 $\delta$ の細かいセルのうち確率 $h^{s-\epsilon}$ を超えるものは高々 $h^{-s+\epsilon}$ 個。残した範囲に入るその質量を $u$ とする。捨てた確率 $p=o(1)$ の群は条件付きエントロピーに $p$ を掛けても $o(L)$ である。実際、細かいセル番号の条件付き二次モーメントは $O(1/(ph))$ で、格子上のガウス確率との相対エントロピーからこの群の寄与は $O(p\log(C/(ph)))$ 以下。群番号も加えてエントロピーを抑えれば
$$
 s-o(1)\le u(s-\epsilon)+(1-u)(s+o(1)).
$$
従って $u=o(1)$。$\epsilon$ を十分遅く0に下げれば、全体で確率 $1-o(1)$ を残して細かいセルの質量上限を $h^{s-o(1)}$ にできる。

残した部分と各粗いセルの共通部分 $E_j$ ごとに $\phi_j=W^*\mathbf1_{E_j}W\psi$ とする。和は元の状態とノルムで $o(1)$ しか違わない。各項はノルム1以下、$\sup Q_{\phi_j}\lesssim_*h^s$。粗いセルの中心を Weyl 変位で原点に移し、$x=\ell X$ で等長に拡大する。位置と運動量の中心はともに $\ell$ で割られ、波束中心は固定有界領域に入る。有効な半古典パラメータは
$$
 \widehat h=h/\ell^2=h^{s/3},\qquad h^s=\widehat h^3 .
$$
従って §2.2 からの評価を各項に一様に使える。二次斉次性により同じ時刻で $\widehat h$ の発展に移り、中心変位も発展後に粒子別のユニタリとなる。

積を展開した各項の発展後の係数核を $Y_j(t)$ と書けば、その縮約の二乗トレースは Schatten ノルムの $\|Y_j(t)\|_4^4$。項数 $N=h^{-o(1)}$ なので、三角不等式と Hölder から
$$
 \int_I\Big\|\sum_jY_j(t)\Big\|_4^4dt
 \le N^3\sum_j\int_I\|Y_j(t)\|_4^4dt
 \lesssim_*\widehat h^\gamma=h^{s\gamma/3}.
$$
中心を移すのは右辺の各ノルムを評価するときだけで、左辺は元の座標で足す。§8 を指数 $s\gamma/3$ と近似誤差 $o(1)$ で適用すればよい。$\square$

## 10　検算と射程

[検算コード](../../multiscale/harmonic_gram_checks.py)は[前補遺の行列計算](../../multiscale/harmonic_midpoint_checks.py)を読み込む。作業フォルダで `python -B multiscale/harmonic_gram_checks.py` を実行すると[参照出力](../../multiscale/harmonic-gram-results.txt)と比較できる。

- 法43の有限 Weyl 模型で、24時刻の重み付き三重和を行列の三乗と照合した。(12) の両側の不等式と (13) も検算した。
- 行列指数から求めた差で、中点展開の剰余、時刻対のヤコビアン、小さい特異値を調べた。小さい特異値を $u^3$ で割った量は (23) から求めた主係数と整合した。
- $h=\delta^2$ として、二つの窓幅に対応する指数を有理数演算で点検した。有限個の検算が対象であり、連続系に対する下界の根拠は §§2–9 の解析である。

例外時刻の集合は固定した初期状態族に依存する。指定した可算個の時刻で係数0を実現する第IV部の構成とは両立する。全ての実数 $h\downarrow0$ に沿った下極限、$9/10$ の最適性、係数1の普遍下界、ニュートン相互作用への拡張はここでは未解決である。
