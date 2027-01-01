# 第VI部　有限個の親配列に対する多項式値の同時下界

三次元の等質量ニュートン三体で、古典流の微分行列に多数の整数係数多項式を代入する。各多項式が恒等的には消えないとき、全ての値を同時に零から定量的に離せることを示す。親を共有する組にも同じ初期配列と同じ時刻を使う。

## 1　設定と補題

$G=m_1=m_2=m_3=1$ とする。古典方程式と変分行列を

$$
 \dot q_i=p_i,\qquad
 \dot p_i=\sum_{j\ne i}\frac{q_j-q_i}{|q_j-q_i|^3},
 \qquad F_s=D\Phi_s
$$

と書く。各粒子の親数 $n_1,n_2,n_3\ge1$ を固定する。配列 $Z=(z_{i,a})$ の各親は $z_{i,a}=(q_{i,a},p_{i,a})\in\mathbb R^6$ で、$\lambda=(a,b,c)$ が選ぶ三つの親を $Z_\lambda=(z_{1,a},z_{2,b},z_{3,c})$ とする。全ての組で時刻 $0$ から $1$ まで有限な無衝突解を持つ配列の開集合を $\mathcal U_1$ とし、

$$
 \mathcal F_s(Z)=\big(F_s(Z_\lambda)\big)_\lambda
$$

と置く。多項式の変数はこの配列の全行列成分である。高さ $\operatorname{ht}(P)$ は整数係数の絶対値の最大値とする。

**補題。** 空でない開箱 $U\subset\mathcal U_1$ と定数 $C_0,A_0>0$ を固定する。整数 $d\ge1$ ごとに有限族 $\mathcal P_d$ が与えられ、

$$
 \begin{gathered}
 D_0=C_0(1+d)^{A_0},\qquad
 |\mathcal P_d|\le e^{D_0},\\
 P\in\mathbb Z[X],\qquad \deg P\le D_0,\quad
 \operatorname{ht}(P)\le e^{D_0},\qquad
 P\circ\mathcal F_1\not\equiv0\ \text{on }\mathcal U_1
 \quad(P\in\mathcal P_d)
 \end{gathered}
$$

とする。親数、$U,C_0,A_0$ だけに依存する定数 $C,A>0$ があり、各 $d$ に対して空でない開箱 $U_d\subset U$ を選べて、

$$
 \boxed{\displaystyle
   |P(\mathcal F_1(Z))|\ \ge\ \exp\big(-C(1+d)^A\big)
       \qquad(Z\in U_d,\ P\in\mathcal P_d).} \tag{1}
$$

以下の $\operatorname{poly}(d)$ は上記と同じ依存先を持つ $C'(1+d)^{A'}$ 型の上界を表す。定数と指数は現れるたびに大きくしてよい。特に、固定個の多項式上界の積や合成、$\exp(\operatorname{poly}(d))$ 個以下の数の個数の対数もこの範囲に入る。親数を増やすときの一様性は主張しない。空の族では結論は直ちに従う。以下、族は空でないとする。

## 2　共通の時刻変数と固定した正則領域

相似変換 $\mathcal D_R(q,p)=(Rq,R^{-1/2}p)$ を全ての親に施す。$\tau=R^{-3/2}>0$ とすると、

$$
 \Phi_1(\mathcal D_R x)=\mathcal D_R\Phi_\tau(x),\qquad
 F_1(\mathcal D_R x)=B(\tau)F_\tau(x)B(\tau)^{-1},\qquad
 B(\tau)=I_3\otimes\operatorname{diag}(\tau^{-1}I_3,I_3). \tag{2}
$$

行列は粒子ごとに位置、運動量の順に並べた。微分の共役では $\mathcal D_R$ の共通スカラーを消している。

$\mathcal U_1$ は道連結である。初期衝突だけを除いた配列空間は余次元3の有限個のアフィン部分空間の補集合なので、任意の二点をそこで道で結べる。道のコンパクトな像上で全組に共通の正の短時間まで解が存在する。道を十分大きな $\mathcal D_R$ で拡大すれば (2) により全体が $\mathcal U_1$ に入る。両端点がもともと $\mathcal U_1$ にあれば、倍率を1から $R$ まで動かす道も $\mathcal U_1$ に入る。従って実解析性から、各 $P\circ\mathcal F_1$ は $U$ 内の任意の開箱で恒等的には消えない。

$U$ の内部に有理端点を持つ内部非空の閉箱 $K$ を固定する。十分小さい $0<r<1/4$ を取り、次の二つを満たすようにする。

1. $Z\in K,\ |\tau-1|\le r,\ \tau\in\mathbb R$ なら $\mathcal D_{\tau^{-2/3}} Z$ は $U$ の中の固定コンパクト集合に入る。
2. $Z\in K$ の全組の $F_\tau(Z_\lambda)$ は複素時間領域 $\operatorname{dist}(\tau,[0,1])\le12r$ の近傍に正則に延び、その領域で一様有界である。

第2項は、全組の実軌道がコンパクトな無衝突領域に収まり、変分行列もそこで有界なことによる。具体的には次節の多項式微分方程式に対し、実軌道上の各点から複素時間の共通半径の円板で局所解を取れる。これは有界な初期値集合の固定近傍で右辺とその微分が有界なので、逐次近似を同一半径で行えるためである。重なる円板では実時間の解に一致し、貼り合わせられる。

$D=\max(1,\lceil D_0\rceil)$ と置く。行列配列 $M=(M_\lambda)_\lambda$ に対し、

$$
 \widehat P(\tau,M)=
 \tau^D P\big((B(\tau)M_\lambda B(\tau)^{-1})_\lambda\big),\qquad
 f_P(\tau,Z)=\widehat P(\tau,\mathcal F_\tau(Z)). \tag{3}
$$

各行列成分には $\tau^{-1},1,\tau$ のいずれかが掛かるだけなので、$\widehat P$ は $\tau=0$ でも定義された次数 $3D$ 以下の整数係数多項式である。変数の個数は固定されているため係数絶対値の総和は $\exp(\operatorname{poly}(d))$ 以下である。従って第2項の複素領域で

$$
 \sup_{P\in\mathcal P_d,\ Z\in K}|f_P(\tau,Z)|
       \le \exp(\operatorname{poly}(d)). \tag{4}
$$

## 3　時刻零で必要な微分の次数

全組の運動、変分行列、時間を一つの多項式ベクトル場 $V$ に入れる。組ごとに三つの補助変数 $u_{ij}=|q_j-q_i|^{-1}$ を置き、$v=q_j-q_i$ として

$$
 \dot u_{ij}=-u_{ij}^3 v\cdot(p_j-p_i),\qquad
 \dot p_i=\sum_{j\ne i} u_{ij}^3(q_j-q_i),\qquad \dot\tau=1.
$$

変分行列の方程式は $\dot M_\lambda=A_\lambda M_\lambda$ とする。$A_\lambda$ は元の位置、運動量に関する18次元のヤコビ行列で、加速度の一対から来る $q_j$ 微分には

$$
 u_{ij}^3 I_3-3u_{ij}^5vv^{\mathsf T}
$$

を、$q_i$ 微分にはその負を入れる。これで $V$ は整数係数であり、変数の総数 $N$ と次数 $\delta$ は親数だけで決まる。$\dot\tau=1$ なので零点はない。初期値 $b(Z)$ には $\tau=0$、各 $Z_\lambda$、対応する正の逆距離と $M_\lambda=I_{18}$ を入れる。同じ親は全ての該当組で同一の初期値を持つ。

ここで [Binyamini, *Multiplicity Estimates: a Morse-theoretic approach*, Corollary 1, p. 4](https://arxiv.org/pdf/1406.1858#page=4) を使う。$\mathbb C^N$ の次数 $\delta$ の多項式ベクトル場の正則点を通る軌道上で、次数 $b>N-1$ の多項式の零点の位数が有限なら、その位数は

$$
 2^{N+1}\big(b+(N-1)(\delta-1)\big)^N
$$

以下である。低次数のときは $(1+\tau)^N$ を掛けて適用できる。この因子は初期時刻で1なので位数は変わらない。

各 $P$ について、§2 よりある $Z\in K$ で $f_P(1,Z)\ne0$ である。その配列で $f_P(\cdot,Z)$ は時刻零でも恒等的には消えず、上の評価が適用できる。従って $P$ ごとに整数 $j_P\le\operatorname{poly}(d)$ があり、

$$
 g_P(Z)=\partial_\tau^{j_P}f_P(0,Z)
        =(V^{j_P}\widehat P)(b(Z))\not\equiv0\quad\text{on }K. \tag{5}
$$

ここで $V$ は多項式に作用する方向微分である。まだ $P$ ごとに異なる点で非消失を確認したに過ぎない。次節で共通の配列を選ぶ。

$W_P=V^{j_P}\widehat P$ は次数 $\operatorname{poly}(d)$、係数絶対値の総和 $\exp(\operatorname{poly}(d))$ 以下の整数係数多項式である。実際、微分を1回行うごとに次数は高々 $\delta-1$ 増え、係数絶対値の総和は微分前の次数と $V$ だけに依存する定数の積を掛けた値以下になる。これを $j_P$ 回繰り返せばよい。

## 4　共通の有理初期点を選ぶ

異なる粒子の親の対を、重複を除いて $e$ で添字付けし、

$$
 Q_e(Z)=\sum_{\ell=1}^3(q_{i,a,\ell}-q_{j,b,\ell})^2
 \qquad(e=\{(i,a),(j,b)\})
$$

と書く。(5) で初期値を代入すると、$g_P$ は $Z$ と $Q_e^{-1/2}$ の整数係数多項式である。$D_P=\deg W_P$ として

$$
 G_P=\left(\prod_e Q_e^{D_P}\right)g_P,\qquad
 N_P=\prod_{\epsilon\in\{1,-1\}^{\#\{e\}}}
       G_P\big|_{\sqrt{Q_e}\mapsto\epsilon_e\sqrt{Q_e}}. \tag{6}
$$

$G_P$ は $Z$ と $\sqrt{Q_e}$ の整数係数多項式であり、$N_P$ は全ての符号変換で不変なので $Z$ の整数係数多項式になる。各 $Q_e$ は階数3の二次形式である。二つの一次式の積の階数は高々2なので $Q_e$ は既約で、異なる対の多項式は互いに定数倍ではない。従って $\mathbb Q(Z)$ でこれらの平方類は独立である。実際、空でない部分積はどれかの既約因子を奇数回含む。

これにより (6) の符号変換は全て体の自己同型であり、$N_P$ は零多項式ではない。詳しくは、平方根を一つずつ添加する。既に添加した平方根の部分積が基底をなし、全ての符号変換が可能だとする。次の $Q_e$ の平方根がその体に属せば全ての符号変換で $\pm1$ 倍になる。部分積ごとに符号の変わり方は異なるので、その平方根は一つの部分積の $\mathbb Q(Z)$ 倍となり、平方類の独立性に反する。よって次も二次拡大となり帰納が閉じる。実際に $K$ 上で使う正の枝では (5) が恒等的に零でないため、体の元 $G_P$ は非零である。

対の数は固定であり、(6) により $\deg N_P\le\operatorname{poly}(d)$ である。$K$ 上の全ての $Q_e$ は正の下限と有限な上限を持つ。§3 の係数評価から全ての符号の $G_P$ の絶対値も $\exp(\operatorname{poly}(d))$ 以下である。

整数 $T$ を $1+\sum_P\deg N_P$ と $2$ の大きい方とする。$T\le\exp(\operatorname{poly}(d))$ である。$K$ の各辺の内部に、その辺を $T+1$ 等分する $T$ 個の格子点を取り、直積を作る。$\prod_P N_P$ は各変数で次数 $T$ 未満の非零多項式なので、この格子全体では消えない。一変数の根の個数の上界を各変数に順に使えば分かる。従って全ての $N_P$ が非零となる一つの格子点 $Z_d$ がある。

$K$ の端点は有理数だから、この配列の全座標は $C_K(T+1)$ を共通分母に取れる。$N_P$ が整数係数なので

$$
 |N_P(Z_d)|\ge (C_K(T+1))^{-\deg N_P}
          \ge\exp(-\operatorname{poly}(d)).
$$

他の符号の因子と $\prod_e Q_e^{D_P}$ の上界で割り、さらに $j_P!$ で割ると、

$$
 \boxed{\displaystyle
 \big|[\tau^{j_P}] f_P(\tau,Z_d)\big|
   =\frac{|g_P(Z_d)|}{j_P!}
   \ge\exp(-\operatorname{poly}(d))\qquad(P\in\mathcal P_d).} \tag{7}
$$

ここで $[\tau^j]$ は時刻零の Taylor 係数を表す。族全体の積を使ったのは共通の非零点を取る段階だけである。数値の下界は個々の $N_P$ の次数から評価した。

## 5　時刻1の近くまで下界を移す

(4) の共通上界を $M_d\ge1$ とし、$u_P(\tau)=f_P(\tau,Z_d)/M_d$ と置く。§2 の複素領域で $|u_P|\le1$ である。$D(a,\rho)$ を中心 $a$、半径 $\rho$ の円板とし、$m_P(a,\rho)$ をその閉円板での $|u_P|$ の最大値とする。Cauchy の係数評価と (7) より

$$
 m_P(0,r)\ge r^{j_P}\big|[\tau^{j_P}] u_P\big|
               \ge \exp(-\operatorname{poly}(d)).
$$

$[0,1]$ を間隔 $r$ 以下の固定個数の区間に分ける。隣り合う分点 $a,b$ で $D(a,r)\subset D(b,2r)$ である。Hadamard の三円定理を中心 $b$、半径 $r,2r,4r$ に使うと

$$
 m_P(a,r)^2\le m_P(b,2r)^2
               \le m_P(b,r)m_P(b,4r)\le m_P(b,r).
$$

分点数は $d$ に依存しない。繰り返しにより $|z_P-1|\le r$ かつ

$$
 |u_P(z_P)|\ge \exp(-\operatorname{poly}(d)) \tag{8}
$$

となる複素数 $z_P$ が取れる。この点は $P$ に依存してよい。

## 6　全多項式に共通の実時刻

$w=\tau-z_P$ とし、$|w|<4r$ にある $u_P(z_P+w)$ の零点を重複度込みで $a_1,\ldots,a_{b_P}$ とする。$6r<\rho<8r$ で円周上に零点がない半径を選び、Jensen の公式を使うと

$$
 b_P\log(3/2)\le
 \sum_{|a|<\rho}\log\frac{\rho}{|a|}
 \le -\log|u_P(z_P)|\le\operatorname{poly}(d).
$$

和は半径 $\rho$ 内の全零点を数える。従って $b_P\le\operatorname{poly}(d)$ である。円板 $D(0,4r)$ で

$$
 u_P(z_P+w)=H_P(w)\prod_{j=1}^{b_P}
      \frac{4r(w-a_j)}{(4r)^2-\overline{a_j}w}
$$

と書く。右辺の各因子は境界で絶対値1であり、零点を除いた商 $H_P$ は円板内で正則かつ零点を持たず、最大値原理により $|H_P|\le1$ である。$|H_P(0)|\ge |u_P(z_P)|$ なので、非負調和関数 $-\log|H_P|$ に Harnack の不等式を使えば

$$
 -\log|H_P(w)|\le 3(-\log |H_P(0)|)
             \le\operatorname{poly}(d)\qquad(|w|\le2r).
$$

同じ領域で各因子の絶対値は $|w-a_j|/(6r)$ 以上である。

$B_d=\sum_P b_P\le\exp(\operatorname{poly}(d))$、$\varepsilon=r/(4(B_d+1))$ とする。実区間 $[1-r,1+r]$ から全ての $P,j$ について $\operatorname{Re}(z_P+a_j)$ を中心とする半径 $\varepsilon$ の区間を除く。除いた長さは合計 $r/2$ 未満なので、共通の実数 $\tau_d$ が残る。各 $P$ で $|\tau_d-z_P|\le2r$ かつ $|\tau_d-z_P-a_j|\ge\varepsilon$ であり、

$$
 |u_P(\tau_d)|\ge
 \exp(-\operatorname{poly}(d))(\varepsilon/(6r))^{b_P}
 \ge\exp(-\operatorname{poly}(d)).
$$

最後の不等式では $b_P$ と $\log(6r/\varepsilon)$ がともに $\operatorname{poly}(d)$ 以下であることを使った。

## 7　指定時刻への復帰

$Z_d^*=\mathcal D_{\tau_d^{-2/3}} Z_d\in U$ とする。(2) と (3) から

$$
 |P(\mathcal F_1(Z_d^*))|
    =\tau_d^{-D} M_d\,|u_P(\tau_d)|
    \ge \exp(-\operatorname{poly}(d))
    \qquad(P\in\mathcal P_d).
$$

配列全体に同じ倍率を使ったので、二つの組に現れる同じ親は変換後も同じである。各 $d$ で族は有限だから、連続性により $Z_d^*$ を含む開箱 $U_d\subset U$ で右辺の半分を下界に取れる。定数にこの因子を吸収して (1) を得る。□

この補題は有限族ごとに配列を選ぶ。全ての $d$ で同じ配列を使えることや、任意に固定した配列で (1) が成り立つことは要請していない。
