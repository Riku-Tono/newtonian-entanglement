# 第IV部 補遺4　短時間のシュミット成分の重なりと下界 13/12

2027年1月1日　[研究草稿 PDF](../output/pdf/harmonic-return.pdf)　[第IV部](harmonic.md)・[補遺3](harmonic-endpoint.md)　専門家による査読・形式検証は未実施。

## 1　下界 1 は最適ではない

三次元の区別できる等質量の二粒子を考える。質量を1とし、重心に外力を加えない。
$$
 H_h=-\frac{h^2}{2}(\Delta_1+\Delta_2)+\frac{k}{2}|x_1-x_2|^2,\quad k>0,
 \qquad V(t)=e^{-itH_h/h},\qquad L=\log_2(1/h).
$$
各 $h$ で規格化した純粋積 $\psi_{1,h}\otimes\psi_{2,h}$ を一つ固定する。初期状態を観測時刻に合わせて選び直さない。$S_1(h,t)$ は発展後の粒子1の縮約のフォン・ノイマンエントロピー（ビット）。初期 Husimi 測定の位相空間を一辺 $h^\alpha$ の半開立方体に分け、セル番号を $X_i^\alpha$ とする。

**定理。** 両粒子で
$$
 \langle |x|^2+|-ih\nabla|^2\rangle_{\psi_{i,h}}=O(1),\qquad
 H(X_i^{1/2})=3L+o(L) \tag{1}
$$
を仮定する。このとき Lebesgue ほとんど全ての時刻について
$$
 \boxed{\displaystyle\liminf_{n\to\infty}
 \frac{S_1(2^{-n},t)}{n}\ \ge\ \frac{13}{12}>1 .} \tag{2}
$$
従って通常の極限 $c(t)=\lim_{h\downarrow0}S_1(h,t)/L$ が存在して $c(t)<13/12$ となる時刻の集合は零集合である。最大情報量曲線 $6\alpha$ は (1) を満たす。

**方針。** 純度の全時間平均には初期時刻付近の寄与も含まれる。ここでは各時刻で大きな縮約固有値を持つ成分だけを取り出し、時刻0に戻したベクトル同士の重なりを調べる。時間差 $u$ が $h^{1/6}$ 程度のとき、ランク $r$ 以下の成分をさらに発展させた純度を、時間平均で $r h^{13/6-o(1)}$ 以下に抑える。相手もランク $r$ 以下なので、$r=h^{-\alpha}$、$\alpha<13/12$ なら重なりは平均で消える。

$A\lesssim_*B$ は任意の $\epsilon>0$ に対して $A\le C_\epsilon h^{-\epsilon} B$ を表す。$\lesssim$ にはこの損失はない。定数は固定したコンパクト時刻区間に依存してよい。以下で
$$
 \delta=\sqrt h,\qquad U=h^{1/6},\qquad \delta=U^3,\quad h=U^6
$$
とする。積分記号 $dm(z)$ は一粒子の6次元変位に関する $(2\pi h)^{-3}dz$ を表す。

## 2　時間発展中の Husimi 上界

### 2.1　近似入力

内積を第二変数で線形とし、$z=(q,p)$ に対し
$$
 \begin{aligned}
 D(z)g(x)&=e^{ip\cdot(x-q/2)/h}g(x-q),\qquad
 g_z=D(z)g_0,\quad g_0(x)=(\pi h)^{-3/4}e^{-|x|^2/(2h)},\\
 W\psi(z)&=\langle g_z,\psi\rangle,\qquad
 Q_\rho(z)=\langle g_z,\rho g_z\rangle
 \end{aligned}
$$
と置く。$W$ は Plancherel により等長。ベクトルを添字にしたときはその外積の Husimi 関数を表す。

各粒子で半径 $L$ の球に交わる $\delta$ セルのうち、確率が $h^{3-\epsilon_h}$ 以下のセルの合併を $E$ とし、規格化せず $\phi=W^*\mathbf1_E W\psi$ と置く。$\epsilon_h\downarrow0$ を十分遅く取れば
$$
 \|\phi\|\le1,\quad \|\psi-\phi\|=o(1),\qquad
 \sup Q_\phi\lesssim_* h^3. \tag{3}
$$
実際、セル中心 $z_j$ に対して $h^3 e^{-|z_j|^2}$ に比例する確率と真のセル確率との相対エントロピー（真の確率を第一引数とする）は (1) より $o(L)$。負の項の絶対値の和は有界であり、捨てる大質量セルの総確率は $o(1)$。球外の確率は $O(L^{-2})$。最後の上界は $|\langle g_z,g_w\rangle|=e^{-|z-w|^2/(4h)}$ を用い、各セルで Cauchy–Schwarz を使って格子和を取ればよい。

### 2.2　発展後とシュミット切断後

$\Psi= \phi_1\otimes\phi_2$、$\Psi(t)=V(t)\Psi$ とする。各固定コンパクト時刻区間で、その二つの縮約 $\rho_i(t)$ について一様に
$$
 \sup_z Q_{\rho_i(t)}(z)\lesssim_* h^3,\qquad
 Q_{\rho_i(t)}(z)\le C h^{-C}e^{-c|z|^2/h}\quad(|z|\ge C_0 L). \tag{4}
$$
これを確認する。二粒子の標準波束を $g_Z=g_{z_1}\otimes g_{z_2}$、古典流を $M_t$ とする。二次発展では
$$
 |\langle g_Z,V(t)g_Y\rangle|\le C e^{-c|Z-M_tY|^2/h}.
$$
変位の共変性で中心を引くと、原点ガウスの発展との重なりになる。原点ガウスの Wigner 関数は二次発展で $M_t$ により移される。二つのガウスの積分からこの評価が従う。$M_t$ と逆行列は区間上で有界である。

波束積分の係数を各粒子の $\mathbf1_E W\psi$ の積とすれば、二粒子の各 $\delta$ セルでその $L^2$ ノルムは $\lesssim_* h^3$。上のガウスをセルごとに足して同時 Husimi 関数は $\lesssim_*h^6$ となる。中心が $O(L)$ 以内なので十分外側では多項式倍のガウス裾も得る。他方の粒子の $O(L)$ 球は $dm$ 体積が $O(L^6h^{-3})$ で、周辺化すれば (4) となる。

$0<\alpha<13/12$、$r=h^{-\alpha}$ として
$$
 \Pi_t=\mathbf1_{[1/r,\infty)}(\rho_1(t)),\qquad
 \Phi_t=(\Pi_t\otimes I)\Psi(t),\qquad m_t=\|\Phi_t\|^2 .
 \tag{5}
$$
$\Phi_t$ のシュミットランクは高々 $r$。その両縮約は対応する $\rho_i(t)$ 以下なので (4) を保つ。規格化はしない。スペクトル射影は有界な連続関数の点ごとの極限で扱え、$\Phi_t$ は強可測である。

## 3　すでにもつれた入力に対する局所評価

$\Phi=\Phi_s$ を固定する。以下では (4) を満たす両縮約とランクの上限だけを使う。シュミット分解と二粒子の曖昧度関数の絶対値二乗を
$$
 \Phi=\sum_{i=1}^m\sqrt{\lambda_i}\,a_i\otimes b_i,\quad
 m\le r,\qquad F(x,y)=|\langle\Phi,D(x)\otimes D(y)\Phi\rangle|^2
$$
とする。$x,y$ はそれぞれ6次元の変位である。$\Phi$ の両縮約を $\sigma_1,\sigma_2$ と書く。

**補題1。** 非負関数 $H(y)$ が存在し、任意の半径 $O(\delta)$ の球 $B_x,B_y$ に対して
$$
 \boxed{\displaystyle
 \int_{B_x}F(x,y)\,dm(x)\lesssim_* h^3 H(y),\qquad
 \int_{B_y} H(y)\,dm(y)\lesssim_* r h^3 .} \tag{6}
$$
第一式の球の中心は $y$ に応じて選べる。上界の $H$ は中心に依存しない。

**証明。** $M(y)_{ij}=\langle b_i,D(y)b_j\rangle$、$C e_i=\sqrt{\lambda_i}\,a_i$ とし、$T_y=C M(y)^\top C^*$ と置く。直接展開により
$$
 F(x,y)=|\operatorname{Tr}(T_y D(x))|^2,\qquad
 H(y)=\sum_{i,j}\lambda_i |M(y)_{ij}|^2 .
$$
任意の有限ランク作用素 $T$ と中心 $x_0$ について
$$
 \int e^{-|x-x_0|^2/(2h)}|\operatorname{Tr}(T D(x))|^2 dm(x)
 =\int |\langle g_z,T D(x_0)g_z\rangle|^2 dm(z). \tag{7}
$$
実際、$z\mapsto\langle g_z,A g_z\rangle$ のシンプレクティック Fourier 変換の絶対値は、符号をそろえて $|\operatorname{Tr}(A D(w))|e^{-|w|^2/(4h)}$。Weyl 係数の Plancherel とガウスの特性関数から従う。$A=T D(x_0)$ とすれば変位の積の位相が絶対値で消え、(7) を得る。

$T=T_y$ の右辺で $C^*g_z$ のノルム二乗を $\sup Q_{\sigma_1}$ で抑える。残る積分は等長性より
$$
 \int\|M(y)^\top C^*D(x_0)g_z\|^2dm(z)
 =\|M(y)^\top C^*\|_{\rm HS}^2=H(y).
$$
(4) と (7) から第一式が従う。次に各 $i,j$ に対し、二つの純粋状態の Weyl 係数の Plancherel とガウス平滑化により
$$
 \int e^{-|y-y_0|^2/(2h)} |M(y)_{ij}|^2 dm(y)
 =\int Q_{b_i}(z+y_0)Q_{b_j}(z)\,dm(z) .
$$
これは [補遺2 §2.2](harmonic-gram.md) の交差曖昧度の公式でもある。$\lambda_i$ を掛けて足すと右辺は $\sup Q_{\sigma_2}$ と $\sum_j\int Q_{b_j}dm=m$ の積以下。これで (6) が従う。$\square$

### 3.1　細かい尺度での平滑化

$w=h L^2$ と置く。一様に
$$
 F(x,y_0)\le C L^6 h^{-3}\int_{|y-y_0|\le w}F(x,y)\,dm(y)
                      +O(h^\infty). \tag{8}
$$
また $x$ を $|x|\le C_1 L$ に制限しても、後で使う $\int F(x,Kx)dm(x)$ の誤差は任意の $K$ について $O(h^\infty)$ である。

**証明。** 第一粒子だけにコヒーレント状態の恒等分解を入れ、第二粒子側で Cauchy–Schwarz を使うと
$$
 F(x,y)^{1/2}\le\int\sqrt{Q_{\sigma_1}(z)Q_{\sigma_1}(z-x)}\,dm(z).
$$
第二粒子でも同様である。(4) を使うと各右辺は1以下で、対応する変位が $C_1 L$ を超えると多項式倍のガウス減衰を持つ。二つの上界を掛ければ $F$ の積分尾も $O(h^\infty)$ となる。

純粋ベクトルについて $F$ は二粒子のシンプレクティック Fourier 変換で自己双対である。これは $\rho=|\Phi\rangle\langle\Phi|$ と変位共役された $\rho$ の Hilbert–Schmidt 内積を Weyl 係数で書けば得られ、規格化は不要である。また全積分は $\|\Phi\|^4\le1$。

$y$ に対応する Fourier 変数に、半径 $2C_1 L$ の球の指示関数と分散1の規格化ガウスの通常の畳み込みを乗数として入れる。半径 $C_1 L$ 以内で1との差は $O(e^{-cL^2})$。積分尾と合わせて誤差は一様に $O(h^\infty)$。逆変換の核は $dm$ 基準で絶対値が $C L^6 h^{-3}e^{-|y|^2/(2h^2)}$ 以下である。半径 $w$ の外は $F\le1$ によって無視でき、内側では非負性から (8) を得る。$\square$

## 4　短時間で一方の変位から他方を復元する

$\omega=\sqrt{2k}$ とする。時間差 $u>0$ の逆向きの重心流と相対流を用いて
$$
 \begin{aligned}
 F_u^0&=\begin{pmatrix}1&-u\\0&1\end{pmatrix},\quad
 O_u=\begin{pmatrix}\cos(\omega u)&-\sin(\omega u)/\omega\\
            \omega\sin(\omega u)&\cos(\omega u)\end{pmatrix},\\
 A_u&=(F_u^0+O_u)/2,\qquad B_u=(F_u^0-O_u)/2,\qquad K_u=B_u A_u^{-1}
 \end{aligned}
$$
と置く。各行列は三軸に同じように作用する。$\mathcal P_\Phi(u)$ は $V(u)\Phi$ の粒子1の縮約の二乗トレースとする。変位の引き戻し、Plancherel と $x=A_u z$ により
$$
 \mathcal P_\Phi(u)=|\det A_u|^{-3}\int F(x,K_u x)\,dm(x).
 \tag{9}
$$
ここでは $F$ を積に分けていない。$A_0=I_2$ なので係数は短時間で一様有界である。

$x=(q,p)$、$K_u x=(Y_1,Y_2)$ とする。直接計算で、$a(u)=(K_u)_{21}$、$b(u)=(K_u)_{12}+u(K_u)_{22}/2$ と書くと
$$
 \begin{aligned}
 Y_2&=a(u)(q+up/2),\qquad Y_1+uY_2/2=b(u)p,\\
 a(u)&=-\omega^2u/2+O(u^3),\qquad b(u)=\omega^2 u^3/24+O(u^5),\\
 \det K_u&=-a(u)b(u)=\omega^4u^4/48+O(u^6).
 \end{aligned} \tag{10}
$$
実際、$(K_u)_{11}=-u(K_u)_{21}/2=-(K_u)_{22}$ である。解析関数の展開なので導関数も対応する次数で抑えられる。特異値はそれぞれ $u,u^3$ と同程度。特に
$$
 \|K_u^{-1}\|\lesssim u^{-3},\qquad
 K_u^{-1}y=(q_0(u),p_0(u)),\quad
 p_0(u)=\frac{y_1+u y_2/2}{b(u)},\quad q_0(u)=\frac{y_2}{a(u)}-\frac u2p_0(u). \tag{11}
$$

### 4.1　時間差の帯

小さい固定 $\kappa>0$ を取り、$U h^\kappa\le D\le U$、$D\le u\le2D$ とする。$D$ はここでは時間幅であり、引数の付いた $D(z)$ は変位作用素である。以下 $\kappa<1/100$ で十分。$\delta=U^3$ と $w=hL^2$ なので
$$
 D^3\le\delta,\qquad w\ll D^3,\qquad w D^{-3}\lesssim\delta L^2 (U/D)^3 .
$$
(8) の後に残る条件は
$$
 |x|\le C_1L,\qquad |K_u x-y|\le w . \tag{12}
$$
固定した $y,u$ で、可能な $x$ は (11) より $K_u^{-1}y$ の半径 $O(wD^{-3})$ の球に入る。これは $\lesssim_*(U/D)^{18}$ 個の $\delta$ 球で覆える。数え上げの指数18は六次元で半径比の六乗を取ったためである。

## 5　短時間平均の評価

**補題2。** (4) を満たす両縮約を持つノルム1以下、シュミットランク $r$ 以下の $\Phi$ に対して
$$
 \boxed{\displaystyle
 \frac1D\int_D^{2D}\mathcal P_\Phi(u)\,du
 \lesssim_* r h^{13/6}(U/D)^{26}.} \tag{13}
$$
特に $D=U$ では $r h^{13/6}$ が得られる。定数は (4) の範囲で一様である。

(8)–(9) より、無視できる尾を除くと左辺は次の式の $O(L^6)$ 倍以下である。
$$
 h^{-3}\int dm(y)\,\frac1D\int_D^{2D}
             \int_{\text{(12)}} F(x,y)\,dm(x)\,du . \tag{14}
$$
以下では $y$ の候補を $\delta$ 球で覆い、各 $y$ について $x$ の候補を $\delta$ 球で覆う。後者の各球に (6) の第一式、前者の各球に第二式を使う。この順序なら、(14) の $h^{-3}$ と合わせ、球の個数と時間割合に掛かる因子は $r h^3$ となる。

### 5.1　位置変位が小さい場合

十分大きい固定 $C_2$ に対して $|q|\le C_2 LD$ とする。(10) と (12) より $|y_2|\lesssim LD^2$、$|y_1|\lesssim LD^3$。$D^3$ 球で覆っても $\lesssim_*D^{-3}$ 個で十分であり、各球は $\delta$ 球に入る。

ここでは $y,u$ を固定してから §4.1 の $x$ の球を使う。中心が $u$ に依存しても上界 $H(y)$ は共通である。(14) で $u$ の平均を取った寄与は
$$
 \lesssim_* r h^3 D^{-3}(U/D)^{18}
 =r h^{5/2}(U/D)^{21}. \tag{15}
$$

### 5.2　位置変位が大きい場合

$v\le |q|<2v$ と分け、$v$ を $C_2 LD$ から $O(L)$ まで2倍刻みに取る。$|p|\le C_1 L$ なので (10) と (12) から
$$
 |y_2|\asymp Dv,\qquad |y_1+u y_2/2|\lesssim LD^3,\qquad |y_1|\lesssim D^2v . \tag{16}
$$
次の三つの評価を使う。

**出力 $y$ の球数。** $y_2$ を刻み $D^3$ で覆うには $O((v/D^2)^3)$ 個で足りる。各 $y_2$ の球で、$-u y_2/2$ が掃く線分の長さは $O(D^2v)$。$y_1$ はその $O(LD^3)$ 近傍にある。従って全体を覆う $\delta$ 球の個数は
$$
 N_y\lesssim_* (v/D^2)^3(v/D)=v^4 D^{-7}. \tag{17}
$$

**出力を固定したときの入力 $x$ の球数。** 同じ $y$ で実現できる任意の二時刻は (16) の第二式から距離 $O(LD^2/v)$ 以内にある。その間の時刻でも $y_1+u y_2/2$ は同じ球内にある。$y$ を固定した (11) の微分から
$$
 |p_0|\lesssim L,\qquad
 |p'_0|\lesssim v/D^2+L/D,\qquad
 |q'_0|\lesssim v/D+L .
$$
ゆえに逆像の中心曲線の長さは $O(L)$。長さを $\delta$ で割ってから §4.1 の厚みを加えると、全時刻にわたる $x$ の候補を覆う球数は
$$
 N_x(y)\lesssim_*\delta^{-1}(U/D)^{18}. \tag{18}
$$

**両変位を固定したときの時間割合。** $x$ を固定すると、$Y_2$ の微分は $-\omega^2 q/2+O(D^2v+DL)$。$C_2$ を十分大きく取ったので、区間全体で $-q/|q|$ 方向の速度は $\gtrsim v$。従って (12) を満たす時間の割合は
$$
 D^{-1}|\{u\in[D,2D]: |K_u x-y|\le w\}|\lesssim_* h/(Dv). \tag{19}
$$
ここでは $F(x,y)$ 自体は $u$ に依存しない。従って (14) の中で時間を先に積分できる。

### 5.3　指数の決定

(17)–(19) と (6) を合わせると、各帯の寄与は
$$
 \begin{aligned}
 &\lesssim_* r h^3\cdot v^4D^{-7}\cdot\delta^{-1}(U/D)^{18}
                    \cdot\frac{h}{Dv}\\
 &=r h^{13/6} v^3 (U/D)^{26}.
 \end{aligned} \tag{20}
$$
実際 $h^4\delta^{-1}U^{-8}=h^{4-1/2-8/6}=h^{13/6}$。$v$ の和は対数のべきで吸収できる。(15) も (13) の右辺以下なので補題2が従う。$\square$

## 6　大きな固有値の質量が平均で消える

各時刻で (5) の成分を時刻0に戻し、$Z_t=V(-t)\Phi_t$ と置く。共通の初期状態 $\Psi$ に対して
$$
 \|Z_t\|\le1,\qquad \langle\Psi,Z_t\rangle=m_t\ge0 .
 \tag{21}
$$
ここで $s<t$ とする。$\Phi_t$ は第一粒子側でランク $r$ 以下の射影 $\Pi_t$ に支持される。$V(t-s)\Phi_s$ の縮約を $\sigma$ とすれば
$$
 \begin{aligned}
 |\langle Z_t,Z_s\rangle|^2
 &=|\langle\Phi_t,V(t-s)\Phi_s\rangle|^2\\
 &\le \operatorname{Tr}(\Pi_t\sigma)
 \le\sqrt{r\operatorname{Tr}\sigma^2}
 =\sqrt{r\,\mathcal P_{\Phi_s}(t-s)} .
 \end{aligned}\tag{22}
$$
最初の不等式で $\|\Phi_t\|\le1$ を使った。従って各 $s$ を固定して、補題2と Hölder から
$$
 \frac1D\int_D^{2D}|\langle Z_{s+u},Z_s\rangle|\,du
 \lesssim_* r^{1/2} h^{13/24}(U/D)^{13/2}. \tag{23}
$$

### 6.1　短い時間窓内の平均

$J$ を長さ $U$ の任意の区間とする。$s,t\in J$ で $|s-t|<2U h^\kappa$ となる対の割合は $O(h^\kappa)$、重なりは高々1。それ以外の正の時間差を $D=U/2,U/4,\ldots$、$D\ge U h^\kappa$ の帯で覆う。端では非負性で積分を帯全体に広げてよい。時刻区間の上界はあらかじめ固定幅だけ広げておく。$D/U$ の和は有界なので、(21) と (23) より
$$
 \begin{aligned}
 \left(\frac1U\int_J m_t\,dt\right)^2
 &\le \left\|\frac1U\int_J Z_t\,dt\right\|^2\\
 &\le \frac1{U^2}\int_{J^2}|\langle Z_t,Z_s\rangle|\,dt\,ds\\
 &\lesssim_* h^\kappa+h^{(13/6-2\alpha-26\kappa)/4}.
 \end{aligned} \tag{24}
$$
$\alpha<13/12$ なので $0<\kappa<\min(1/100,(13/6-2\alpha)/26)$ を選べる。両指数とも正であり、微小な損失を吸収してある $\eta(\alpha)>0$ を取れる。長さ $U$ の窓で固定コンパクト区間 $I$ を覆えば
$$
 \boxed{\displaystyle \int_I m_t\,dt\le C_{\alpha,I} h^{\eta(\alpha)} .} \tag{25}
$$
窓ごとの平均を積分に戻すとき $U$ を掛けるので、窓の個数 $O(1/U)$ で指数を失わない。

### 6.2　なぜ純度の平均と矛盾しないか

例えば区間が時刻0を含むとき、初期近似状態はノルム $1-o(1)$ の積である。(9) の代わりに時間発展の連続性を使うと、十分短い初期区間では純度は大きい。具体的に (3) の波束積分表示から $\|H_h\Psi\|\lesssim L^C$ である。位置や半古典運動量の二次までの単項式を各波束に作用させると、中心座標の多項式を係数にもつ有限個の変位 Hermite 関数になる。各固定窓の合成作用素は Moyal の等長性で有界であり、中心は $O(L)$ 以内なのでこの評価を得る。

従って $|t|\le c h/L^C$ では $\|V(t)\Psi-\Psi\|\le c$ とでき、初期の積への重なりから純度は正の定数以上である。こうした区間を含む全時間平均には $h/L^C$ 程度の寄与が残る。一方 (24) では、ごく近い時刻の対をその割合だけで抑えた。これが補遺3の純度平均の指数1と、今回のより強いエントロピー下界が両立する理由である。

## 7　元のエントロピーに戻る

$h_n=2^{-n}$ とする。(25) は $n$ について可算和が有限なので、Tonelli の定理よりほとんど全ての $t\in I$ で $m_t(h_n)\to0$。$0<\beta<\alpha<13/12$ とする。近似出力の第一縮約 $\rho_1(t)$ と任意のランク $h^{-\beta}$ 以下の射影 $P$ に対し、固有値を $h^\alpha$ 以上とそれ未満に分けると
$$
 \operatorname{Tr}(P\rho_1(t))\le m_t+h^{\alpha-\beta}.
$$
真の縮約 $\rho_{\rm true}$ のうち固有値が $h^\beta$ より大きい部分の射影を $P$ とする。ランク条件は満たされる。(3)、発展のユニタリ性、部分跡の縮小性によって
$$
 \operatorname{Tr}(P\rho_{\rm true})
 \le m_t+h^{\alpha-\beta}+o(1).
$$
他の固有値は全て $h^\beta$ 以下であり
$$
 S_1(h,t)\ge\beta L\big(1-\operatorname{Tr}(P\rho_{\rm true})\big).
$$
整数端点のコンパクト区間、有理数 $\beta<\alpha<13/12$ に共通の全測度集合を取り、下極限の後で $\beta\uparrow13/12$ として (2) が従う。無限次元での無条件なエントロピー連続性は用いていない。$\square$

## 8　他の初期情報量曲線

**系。** $0<s\le3$、$a=1/2-s/6$ とする。二次モーメントの条件を保ち、両粒子で $H(X_i^a)=o(L)$、$H(X_i^{1/2})=sL+o(L)$ なら、ほとんど全ての時刻で
$$
 \boxed{\displaystyle\liminf_n \frac{S_1(2^{-n},t)}n\ \ge\ \frac{13s}{36}.} \tag{26}
$$
曲線 $6(\alpha-1/3)_+$ の場合は $13/36$ となる。

**証明。** [補遺3 §9](harmonic-endpoint.md) の切断を使う。$\ell=h^a$ セルのうち確率が $h^{\eta_h}$ 以上のものを残す。$\eta_h\downarrow0$ を十分遅く取れば、捨てる質量は $H(X_i^a)/(\eta_h L)=o(1)$。残る粗いセルは $h^{-o(1)}$ 個で、交わる $\delta$ セルは $h^{-s-o(1)}$ 個以下。確率が $h^{s-\epsilon}$ を超える細かいセルは高々 $h^{-s+\epsilon}$ 個である。そのうち残した領域内の質量を $v$ とすれば、群別にエントロピーを抑えて $s-o(1)\le v(s-\epsilon)+(1-v)(s+o(1))$。ここで捨てた確率 $p=o(1)$ の群はセル番号の条件付き二次モーメントが $O(1/(ph))$ で、寄与は $O(p\log(C/(ph)))$ 以下である。従って $v=o(1)$。$\epsilon$ を十分遅く0に下げてよい。

残った各粗いセルの部分 $E_j$ で $\phi_j=W^*\mathbf1_{E_j}W\psi$ を作る。和は元の状態にノルムで $o(1)$ まで近い。各項のノルムは1以下、$\sup Q_{\phi_j}\lesssim_*h^s$。中心を原点へ移して $x=\ell X$ で等長に拡大すると、中心は位置・運動量とも $\ell$ で割られて有界領域に入り、有効パラメータは $\widehat h=h/\ell^2=h^{s/3}$。$h^s=\widehat h^3$ なので、各積に (4) 以降を $\widehat h$ で一様に適用できる。二次斉次性により時刻は同じで、中心変位は発展後も局所ユニタリである。

和に戻すため、二粒子ベクトル $\Xi$ に対して
$$
 M_R(\Xi)=\sup_{\operatorname{rank}P\le R}
                 \|(P\otimes I)\Xi\|^2
$$
と置く。$P$ は直交射影を動く。$M_R^{1/2}$ は三角不等式を満たし、局所ユニタリに不変である。展開した積の項数を $N=h^{-o(1)}$、各項の出力を元の座標で $\Xi_j(t)$ とする。$0<\beta<\alpha<13/12$ とし $R=\widehat h^{-\beta}$ を取る。(25) と §7 の射影評価により
$$
 \begin{aligned}
 \int_I M_R\left(\sum_j\Xi_j(t)\right)dt
 &\le N\sum_j\int_I M_R(\Xi_j(t))dt\\
 &\lesssim N^2\big(\widehat h^{\eta(\alpha)}+\widehat h^{\alpha-\beta}\big).
 \end{aligned}
$$
これは $h=2^{-n}$ で可算和が有限である。元のベクトルとのノルム差は $o(1)$ なので §7 と同様に下界 $\beta s/3$ を得る。$\beta\uparrow13/12$ として (26) が従う。$\square$

## 9　有限検算と結論の範囲

[検算コード](../../multiscale/harmonic_return_checks.py) は同じディレクトリの [Weyl 模型](../../multiscale/harmonic_gram_checks.py) と [行列計算](../../multiscale/harmonic_midpoint_checks.py) を使う。作業フォルダで `python -B multiscale/harmonic_return_checks.py` として再現できる。[参照出力](../../multiscale/harmonic-return-results.txt) には次の検査を収めた。

- 行列指数から、(10) の行列式の四次、小さい特異値の三次、(11) の逆像の速度の負二次を確認した。微分の際は $y$ を固定した。
- 法17の有限 Weyl 模型で、シュミット切断後のトレース表示、ガウス窓に相当する有限の局所平均、ランクと純度による重なりの上界を照合した。
- (15), (20), (22) の指数を有理数演算で点検した。有限計算は連続系の下極限を証明するものではない。

初期状態族を固定してから零集合を除いている。指定した可算個の非零時刻で係数0を実現する構成とは両立する。全ての実数 $h\downarrow0$ に沿った下極限、$13/12$ 自体の最適性、ニュートン相互作用での同じ下界は未解決である。
