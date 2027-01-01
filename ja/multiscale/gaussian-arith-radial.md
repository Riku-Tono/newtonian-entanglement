# 第VI部　正三角形の膨張・収縮と非零エネルギーでの代数性の排除

**定理。** 三次元で $G=m_i=1$ とする。重心から見て正三角形が向きを保ったまま相似に膨張・収縮するニュートン三体の解を考える。重心運動を除いたエネルギーが零でなければ、衝突を含まない任意の正の時間区間で [補遺4 付録D](gaussian-slow-common.md) の共通基底による代数性は成り立たない。区間内に膨張から収縮への折り返しがあってもよい。

証明では、流れの微分から三つのトレースを取り出す。これらが代数的であれば、初速・終速・経過時間を規格化した三量も代数的になる。最後に、所要時間を与える積分から矛盾を導く。

## 1　半径と時間の規格化

辺長を $\ell$ とする。重心を原点に置けば各頂点の加速度は位置の $-3/\ell^3$ 倍なので、$r_0=\ell/3^{1/3}$ は物理時刻 $\tau$ に関して

$$
 \ddot r_0=-1/r_0^2,\qquad E=\dot r_0^2/2-1/r_0=\mathrm{const.}
$$

を満たす。重心運動を除いた全エネルギーは $3^{2/3}E$ である。$\kappa=2|E|>0$、$e=\operatorname{sgn} E\in\{1,-1\}$ と置く。観測区間を $0\le\tau\le t$ として

$$
 s=\kappa^{3/2}\tau,\quad r(s)=\kappa r_0(\tau),\quad w=\kappa^{3/2}t,\qquad
 r''=-1/r^2,\quad (r')^2-2/r=e .
$$

ダッシュは $s$ 微分を表す。位置を $\kappa$ 倍、速度を $\kappa^{-1/2}$ 倍する変更は、流れの微分の各ブロックと自由発展を同じ行列で共役する。従って規格化後の時刻 $w$ で証明すればよい。

$F$ を規格化後の流れの微分、$D(s)=\left(\begin{smallmatrix}1&s\\0&1\end{smallmatrix}\right)$、$D_3(s)=D(s)\otimes I_3$ とする。[補遺4 付録D](gaussian-slow-common.md) の $Q_{ij}=(F^{-1})_{i3}F_{3j}$ が一つの実基底で代数的な成分を持つと仮定する。重心の自由運動より

$$
 P_j=\sum_i Q_{ij}=D_3(-w)F_{3j}
$$

も同じ基底で代数的である。従って各 $P_j$ と、代数的数を係数としてそれらの和と積で作る行列は、いずれも代数的な固有値を持つ。ある不変部分空間への制限の固有値は元の固有値の一部なので、制限のトレースと行列式も代数的である。部分空間の基底自体の代数性は仮定しない。

## 2　三つのトレースを取り出す

$f(s)=r(s)^{-3}$ と置き、スカラー方程式 $\xi''=\lambda f(s)\xi$ の位置と速度を時刻0から $w$ に送る行列を $M_\lambda$ とする。次の三行列はいずれも行列式1を持つ。

$$
 X=D(-w)M_2,\qquad Y=D(-w)M_{-1},\qquad Z=D(-w)M_{1/2}.
$$

平面内で粒子3を実軸正方向に置き、粒子の偏角を $\theta_1=2\pi/3,\theta_2=-2\pi/3,\theta_3=0$ とする。$\rho_i=\exp(\mathrm i\theta_i)$ とし、平面変分を複素数で $\xi_i=m+\rho_i u_1+\overline{\rho_i}u_2$ と分ける。辺 $ij$ の単位方向を $\alpha_{ij}=(\rho_j-\rho_i)/\sqrt3$ とすると、変分 $a=\xi_j-\xi_i$ から受ける加速度の変化は $f(-a/2-3\alpha_{ij}^2\overline a/2)/3$ である。これは単位方向への射影が $(a+\alpha_{ij}^2\overline a)/2$ であることから従う。$\alpha_{ij}^2=-\rho_i\rho_j$ と $\sum\rho_i=\sum\rho_i^2=0$ を使って足せば

$$
 m''=0,\qquad u_1''=f(u_1+3\overline{u_1})/2,\qquad u_2''=fu_2/2 .
$$

従って $u_1$ の実部と虚部はそれぞれ $\lambda=2,-1$ に対応する。平面に垂直な高さの変分は平均が自由運動、平均との差が $\lambda=-1$ に従う。

各軸で位置と速度を組にした順序を使う。逆変換が $m=\sum\xi_j/3,\ u_1=\sum\overline{\rho_j}\xi_j/3,\ u_2=\sum\rho_j\xi_j/3$ であることから

$$
 \begin{aligned}
 3P_3|_\perp&=I_2+2Y,\qquad (P_1-P_2)|_\perp=0,\\
 3P_3|_\parallel&=\operatorname{diag}(I_2+X+Z,I_2+Y+Z),\\
 \sqrt3(P_1-P_2)|_\parallel&=
 \begin{pmatrix}0&X-Z\\-(Y-Z)&0\end{pmatrix}.
 \end{aligned} \tag{1}
$$

一行目と二行目により $Y,X+Z,Y+Z$ のトレースと行列式が代数的で、$\operatorname{Tr}X,\operatorname{Tr}Z$ も代数的である。行列式1の二次正方行列 $A,B$ には

$$
 \det(A+B)=2+\operatorname{Tr}(AB^{-1}),\qquad
 \operatorname{Tr}(AB)+\operatorname{Tr}(AB^{-1})
   =\operatorname{Tr}A\operatorname{Tr}B
$$

が成り立つ。従って $\operatorname{Tr}(XZ),\operatorname{Tr}(YZ)$ は代数的である。また (1) の最後を二乗してトレースを取れば $\operatorname{Tr}((X-Z)(Y-Z))$ が代数的であり、$\operatorname{Tr}(Z^2)=(\operatorname{Tr}Z)^2-2$ を用いて $\operatorname{Tr}(XY)$ も代数的となる。よって

$$
 y=\operatorname{Tr}Y-2,\qquad z=\operatorname{Tr}X-2,\qquad
 \eta=\operatorname{Tr}(XY^{-1})-2 \tag{2}
$$

は全て代数的である。

## 3　消去式が退化しないための不等式

次の二つの厳密な不等式が重要になる。

$$
 y<0,\qquad z<4y . \tag{3}
$$

$\xi''=\lambda f\xi$ で時刻 $a$ の位置0、速度1の解を $G_\lambda(s,a)$ とする。時刻0の初期条件が $(1,0),(0,1)$ の解を順に $C_\lambda,S_\lambda$ とする。一度と二度の積分から

$$
 \operatorname{Tr}(D(-w)M_\lambda)-2
 =\lambda\int_0^w f(s)(S_\lambda(s)-sC_\lambda(s))\,ds.
$$

自由解 $1,s$ と各解との差を非斉次方程式で表すと

$$
 S_\lambda(s)-sC_\lambda(s)
 =-\lambda\int_0^s G_\lambda(s,a)f(a)(s-a)\,da .
$$

$r$ が正で $\lambda=-1$ の解であることから、$a<s$ では

$$
 G_{-1}(s,a)=r(s)r(a)\int_a^s r(b)^{-2}\,db>0.
$$

従ってこの解は初速度1で厳密に凹であり、$G_{-1}(s,a)<s-a$。一方、$\lambda=2$ では正になった直後から速度が増すので $G_2(s,a)>s-a$。二つの積分式に戻せば、正の積分核と係数 $-\lambda^2$ により (3) が従う。

## 4　初速・終速・経過時間の消去計算

初速を $u=r'(0)$、終速を $v=r'(w)$ とし、

$$
 d=u-v>0,\qquad x=\frac{uv-e}{d},\qquad
 \Delta=x^2-e=\frac{(u^2-e)(v^2-e)}{d^2}>0
$$

と置く。$d>0$ は加速度が負であることによる。$\xi$ を速度の値として $R(\xi)=2/(\xi^2-e)$ と定め、次の行列を使う。

$$
 T(\xi)=\begin{pmatrix}R(\xi)&R(\xi)\xi\\
               \xi&\xi^2-1/R(\xi)\end{pmatrix},
 \qquad
 L(\xi)=\begin{pmatrix}\xi&2R(\xi)\\-1/R(\xi)^2&-\xi\end{pmatrix}.
$$

$\lambda=-1$ の独立解は $r,rr'$、$\lambda=2$ の独立解は $r',2r-3sr'$ である。いずれも微分して直接確かめられる。$\det T=-1,\ \det L=-e$ より

$$
 Y=D(-w)T(v)T(u)^{-1},\qquad
 X=D(-w)L(v)D(-3w)L(u)^{-1}.
$$

従って $XY^{-1}$ のトレースでは両端の自由変換を消せる。行列を掛け、$uv=e+dx,\ u^2+v^2=d^2+2uv$ を使って整理すると

$$
 \begin{aligned}
 y&=\frac{d^2x}{2}w-\frac{d(d+2x)}{\Delta},\\
 z&=\frac{3d^4\Delta^2}{16e}w^2
    +\frac{d^2(d^2x+de+3dx^2+4ex)}{2e}w\\
  &\hspace{2em}-\frac{d(d^3+6d^2x+3de+9dx^2+8ex)}{e\Delta},\\
 \eta&=\frac{3d^2(-de+3dx^2+3ex)}{2e}w
      -\frac{3d(2d^2x+de+6dx^2+6ex)}{e\Delta}.
 \end{aligned} \tag{4}
$$

**$x=0$ の場合。** $y=d^2/e$ から $d$ が代数的である。$\eta$ の式の $w$ の係数は $-3d^3/2\ne0$ なので $w$ も代数的となる。

**$x\ne0$ の場合。** 第一式より

$$
 w=\frac{2(d^2+2dx+y\Delta)}{d^2x\Delta}.
$$

次の記号を使う。

$$
 \begin{gathered}
 k=d/x,\quad b=e(\eta/3-3y),\quad M=k^2+3y,\quad N=3k^2+8k+y,\\
 B=3k^2y+4ky+3y^2-8y+2z .
 \end{gathered}
$$

(4) で $w$ を置き換え $d=kx$ とする。第二式の右辺と $z$ の差を $4ex^2$ 倍し、第三式の右辺と $\eta$ の差を $e/3$ 倍すれば、それぞれ

$$
 MN x^4-2e B x^2+3e^2y^2=0,\qquad kMx^2=b+eky. \tag{5}
$$

第一式に $k^2M$ を掛け、第二式で $kMx^2$ を消す。$M$ では割らない。得られる式は

$$
 \begin{aligned}
 0&=N(b+eky)^2-2ekB(b+eky)+3e^2 k^2 M y^2\\
  &= b^2 N+2ekb(4ky-2y^2+8y-2z)
       +4e^2 k^2 y(y^2+4y-z).
 \end{aligned} \tag{6}
$$

これは $k$ の代数的係数の二次以下の式である。$b\ne0$ なら定数項 $b^2y\ne0$。$b=0$ なら (3) より $y^2+4y-z>0$ で二次係数が零にならない。従って $k$ は代数的である。(5) 第一式は定数項 $3e^2y^2\ne0$ の $x$ の多項式だから、$M=0$ の場合を含め、実際に解になっている $x$ も代数的となる。$d=kx$ と $w$ も代数的である。

以上の両場合で $u-v=d,\ uv=e+dx$ から $u,v$ も代数的である。

## 5　所要時間との矛盾

速度 $\xi=r'$ は厳密に減少し、$\xi'=-(\xi^2-e)^2/4$ だから

$$
 \begin{aligned}
 w&=\int_v^u\frac{4\,d\xi}{(\xi^2-e)^2}\\
   &=-\frac2e\left[\frac{\xi}{\xi^2-e}\right]_v^u
      -\frac2e\int_v^u\frac{d\xi}{\xi^2-e}.
 \end{aligned}
$$

全区間で $\xi^2-e=2/r>0$。従って最後の積分 $I$ は正で、§4 より代数的である。$\alpha^2=e$ となる複素数 $\alpha$ を取ると

$$
 \exp(2\alpha I)=
 \frac{(u-\alpha)(v+\alpha)}{(u+\alpha)(v-\alpha)} .
$$

これは $(\xi-\alpha)/(\xi+\alpha)$ の対数微分を積分した式で、折り返しを含む場合も対数の枝を選ぶ必要がない。右辺は代数的で、左辺は非零の代数的数の指数関数である。[Hermite–Lindemann の定理](https://arxiv.org/pdf/1301.4102#page=20) に反する。□

**適用範囲。** 証明で使った $\det L=-e\ne0$ は零エネルギーに引き継げない。また、相似形を保つ初期値だけを除いても、一般の親配列での稠密性は決まらない。
