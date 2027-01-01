# 第VI部　正三角形の等速円運動は補遺4 付録Dの代数性を満たさない

**定理。** 三次元の等質量ニュートン三体で $G=m_i=1$ とし、正三角形が重心の周りを角速度一定で回る解を取る。任意の観測時間 $t>0$ について、この一組だけでも [補遺4 付録D](gaussian-slow-common.md) の共通基底による代数性は成り立たない。角速度、辺長、観測時間に算術的な仮定は要らない。

## 1　共通の基底を消す二つの量

古典流の微分を $F=D\Phi_t$、自由発展を $D_t=\left(\begin{smallmatrix}I_3&tI_3\\0&I_3\end{smallmatrix}\right)$ とする。補遺4 付録Dの行列 $Q_{ij}=(F^{-1})_{i3}F_{3j}$ に対し、重心の自由運動から

$$
 P_j=\sum_i Q_{ij}=D_t^{-1}F_{3j}\qquad (j=1,2,3).
$$

全 $Q_{ij}$ を一つの実基底で代数的な成分にできると仮定する。すると各 $P_j$ の固有値とトレースは代数的である。任意の不変部分空間への制限のトレースも同様である。実際、制限の固有値は重複度込みで元の固有値の一部である。不変部分空間の基底自体には代数性を要求しない。

重心の位置・速度を引き、運動平面を複素平面と同一視する。角速度を $\omega>0$、辺長を $\ell$ とすると $\omega^2=3/\ell^3$ である。時刻を $s=\omega\tau$、速度を元の $1/\omega$ 倍で表す。この座標変更は全 $P_j$ を同じ行列で共役する。以下

$$
 w=\omega t>0,\qquad a=\sin w,\quad c=\cos w,\qquad
 \rho_j=e^{\mathrm i\theta_j},\quad
 (\theta_1,\theta_2,\theta_3)=(2\pi/3,-2\pi/3,0)
$$

と置く。頂点の位置は $(\ell/\sqrt3)e^{\mathrm i s}\rho_j$。必要なら粒子1と2の名前を入れ替える。ダッシュは $s$ 微分とする。

**平面に垂直な変位。** 高さの変分は $\zeta_i''=-(\zeta_i-\sum_j\zeta_j/3)$ を満たす。平均は自由運動、平均を除いた成分は角振動数1の調和振動である。従って粒子3自身からの応答は、自由発展を戻した後で

$$
 P_3|_\perp=\frac13 I_2+
 \frac23\begin{pmatrix}1&-w\\0&1\end{pmatrix}
         \begin{pmatrix}c&a\\-a&c\end{pmatrix}.
$$

このトレースから次の $b$ は代数的である。また全体のトレースから $d$ も代数的である。

$$
 b=2c+wa,\qquad d=-\sqrt3\,\operatorname{Tr}(P_1-P_2). \tag{1}
$$

## 2　平面内の変分から $d$ を計算する

平面内の位置の変分を複素数 $\xi_i$ で表し、

$$
 \xi_i=m+\rho_i u+\overline{\rho_i}v
$$

と分ける。逆変換は $m=\sum_i\xi_i/3$、$u=\sum_i\overline{\rho_i}\xi_i/3$、$v=\sum_i\rho_i\xi_i/3$ である。運動方程式を微分すると

$$
 m''=0,\qquad u''=\frac12 u+\frac32 e^{2\mathrm i s}\overline u,
 \qquad v''=\frac12 v. \tag{2}
$$

実際、辺の向きの単位複素数を $e_{ij}=e^{\mathrm i s}(\rho_j-\rho_i)/\sqrt3$ とすると、辺に沿う射影は $z\mapsto(z+e_{ij}^2\overline z)/2$ である。各辺の寄与は $z=\xi_j-\xi_i$ に対し $(-z/2-3e_{ij}^2\overline z/2)/3$。ここで $e_{ij}^2=-e^{2\mathrm i s}\rho_i\rho_j$、$\sum\rho_i=\sum\rho_i^2=0$ を使えば (2) を得る。

平面回転を $R_s$、$\mathcal R_s=\operatorname{diag}(R_s,R_s)$、$J=R_{\pi/2}$ とする。$u$ の発展行列を位置・速度の順で書き、左から $\left(\begin{smallmatrix}I_2&-wI_2\\0&I_2\end{smallmatrix}\right)$ を掛けたものを $L$ とする。$v$ に対する同じ行列はある二次正方行列 $S$ により $S\otimes I_2$ である。$\rho_3=1$ なので

$$
 3P_j|_\parallel=I_4+L\mathcal R_{-\theta_j}
                       +(S\otimes I_2)\mathcal R_{\theta_j}.
$$

$P_1,P_2$ の垂直成分は等しい。平面内で差を取ると $S$ の項のトレースは $\operatorname{Tr}J=0$ から消え、

$$
 d=\operatorname{Tr}\!\left(L\operatorname{diag}(J,J)\right). \tag{3}
$$

$u=e^{\mathrm i s}(x+\mathrm i y)$ と置くと $x''-2y'-3x=0$、$y''+2x'=0$。慣性系で $u(0)=X+\mathrm iY$、$u'(0)=U+\mathrm iV$ なら、$x'(0)=U+Y,\ y'(0)=V-X$ である。$k=y'+2x=X+V$ は一定なので

$$
 \begin{aligned}
 x(s)&=2k+(X-2k)\cos s+(U+Y)\sin s,\\
 y(s)&=Y-3ks-2(X-2k)\sin s+2(U+Y)(\cos s-1).
 \end{aligned}
$$

$s=w$ で $r=(x,y)^{\mathsf T}$、$p=(x'-y,y'+x)^{\mathsf T}$ と置けば、$L$ は $(X,Y,U,V)^{\mathsf T}$ を $(R_w(r-wp),R_wp)$ に送る。従って (3) は $L_{12}-L_{21}+L_{34}-L_{43}$ であり、上式の各係数を代入すると

$$
 d=-4a^2w-4ac+3aw^2-2a+4cw+2w . \tag{4}
$$

## 3　二つの代数的な量から回転角を復元する

(1) の $c=(b-wa)/2$ を $a^2+c^2=1$ と (4) に代入する。

$$
 \begin{aligned}
 (w^2+4)a^2-2bwa+b^2-4&=0,\\
 -2wa^2+(w^2-2b-2)a+2(b+1)w&=d .
 \end{aligned} \tag{5}
$$

$w$ が超越数だと仮定する。$a^2$ を消去した式で $a$ の係数は $(w^2+4)(w^2-2b-2)-4bw^2$。これは最高次係数1の四次式なので零ではない。よって $a\in\overline{\mathbb Q}(w)$ である。すると (5) 一行目の判別式

$$
 16(w^2+4-b^2)
$$

はこの有理関数体で平方となる。$b^2\ne4$ なら二つの単純零点を持つので不可能である。$b=\pm2$ の場合は $a=0$ または $a=2bw/(w^2+4)$。どちらを (5) 二行目に代入しても左辺は $w$ の非定数有理関数になる。実際、変数を無限大に送ったときの一次の係数は順に $2(b+1)$、$4b+2$ で、いずれも零ではない。これが代数的な $d$ に等しいことも超越性に反する。

従って $w$ は代数的である。(5) 一行目と (1) から $a,c$ も代数的となり、$e^{\mathrm iw}=c+\mathrm i a$ は代数的になる。これは非零の代数的数 $\mathrm iw$ に対する [Hermite–Lindemann の定理](https://arxiv.org/pdf/1301.4102#page=20) に反する。□

**範囲。** この円運動を一組でも含む親配列は排除される。円運動の族は初期値空間に内部を持たず、近くの一般の初期点を含む開箱全体を排除したことにはならない。
