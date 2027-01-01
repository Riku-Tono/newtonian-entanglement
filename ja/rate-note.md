# 補足計算　ガウス古典極限だけで対数発散の係数が決まるか

2027年1月1日。[文献調査](literature.md)に伴う独自の論証案。以下の命題は引用した原論文に記された結果ではない。外部査読を経ておらず、先取性も未確認。

## 主張と限界

三次元、等質量のラベル付き六粒子、実験室系、短距離補正のないニュートン引力を考える。単位を選んで $G=1$、各質量を $1$ とする。全質量を $1$ にする規約でも力の定数や時間単位を変えれば同じ論証が使える。$h$ は無次元、対数は底 $2$ とする。

$$
N=6,\quad P=-ih\nabla_x,\quad H_h=\tfrac12|P|^2-\sum_{i<k}|x_i-x_k|^{-1},\qquad
U_h(t)=\exp(-it H_h/h).
$$

初期状態は粒子間の純粋積状態とする。位置と速度の初期 Husimi 分布は独立標準ガウスの積 $\mu$ に弱収束し、二次モーメントも収束するものとする。$\rho_A$ は粒子集合 $A$ の縮約密度行列、$S_A=-\operatorname{Tr}\rho_A\log_2\rho_A$ と書く。

**命題案。** ある $t_0>0$ があり、任意に一つ固定した $0<t\le t_0$ に対し、以上の条件を満たす二つの初期族 F、S を取れる。全ての非自明な粒子二分割について、$\ell_h=\log_2(1/h)$ と置くと

$$
0<\liminf_{h\to0}\frac{S_A^{\rm S}}{\ell_h}
\le \limsup_{h\to0}\frac{S_A^{\rm S}}{\ell_h}
< \liminf_{h\to0}\frac{S_A^{\rm F}}{\ell_h}
\le \limsup_{h\to0}\frac{S_A^{\rm F}}{\ell_h}<\infty .
$$

両族とも発散のオーダーは対数である。二つの族を $h$ の区間ごとに交互に使えば、同じガウス古典極限で $S_A/\ell_h$ が収束しない一つの族が得られる。各族における係数の極限の存在や、一律の対数下界の成立・不成立までは決めていない。

考え方は、波束の位置をどこまで細かく区別できるかにある。十分離れた六粒子が短い時間だけ引き合う場合でも、一つの粒子の初期位置を動かすと他の粒子の最終位置が少し変わる。各波束をそれより細くすれば、両側の観測者が同じ波束の組を読み取れる。この読み取りには $h$ とともに細かくなる測定を使う。

## 1　波束の数を変えた積状態

$h_n=2^{-n}$ とし、$h_n/2<h\le h_n$ で $0<b\le1/8$ を固定して

$$
M=\lfloor h_n^{-b/N}\rfloor,\qquad D=M^N,\qquad \log_2D=b\ell_h+O(1)
$$

とする。粒子 $i$ ごとに独立標準ガウスから位相空間の点 $z_{i,k}=(x_{i,k},p_{i,k})\in\mathbb R^6$ の無限列を独立に取り、最初の $M$ 点を使う。$g^h_z$ は位置・運動量の分散が各 $h/2$ の正規化コヒーレント波束とする。多重添字 $s=(s_1,\ldots,s_N)$ に対して

$$
z_s=(z_{1,s_1},\ldots,z_{N,s_N}),\qquad
\phi_s(0)=\bigotimes_i g^h_{z_{i,s_i}},\qquad
\Psi_h(0)=\frac{1}{C_h\sqrt D}\sum_s\phi_s(0).
$$

$C_h$ は規格化定数。全ての組合せを含むので和は粒子別の和のテンソル積である。標本は存在を示すために一度だけ選び、選んだ後の状態は純粋である。標本を混合して密度行列を作る操作は行わない。

$r=h_n^{1/3}$ と置く。各粒子の異なる二点の初期位置の第一成分が距離 $r$ 以下になる組がある確率は、ガウスの密度上界から $O(N M^2 r)$。これは $n$ について可算和可能なので、ほとんど確実に十分大きな全ての $n$ で分離する。従って異なる分枝の内積は $O(\exp(-c r^2/h))$、$C_h=1+o(1)$。ユニタリ性により、$\phi_s(t)=U_h(t)\phi_s(0)$、$\Psi_h(t)=U_h(t)\Psi_h(0)$ とすると一様に

$$
|\langle\phi_s(t),\Psi_h(t)\rangle|=(1+o(1))D^{-1/2}. \tag{1}
$$

標本の経験測度は各粒子で強大数の法則により弱収束し、二次モーメントも収束する。積経験測度も同様である。初期 Husimi 分布の対角項はこの積経験測度を共分散 $hI$ のガウスで畳み込んだものに規格化因子を掛けたもの。非対角項は、二つのガウスの平方根の積を積分すると分枝対あたり $\exp(-|z_s-z_{s'}|^2/(8h))$ 以下である。二次モーメントを掛けても中心に関する二次式までの因子しか増えず、標本二乗平均の有界性から全中心の大きさは $O(\sqrt M)$。分枝数は多項式なので非対角項の総寄与は消える。従って所望の初期極限を持つ。[Paper V §1.2](https://github.com/openai/math/blob/main/preprints/Newtonian-explosions-and-superlinear-escape-in-the-semiclassical-limit-December-29-2026/build/main.tex#L287-L300) も参照。

## 2　正則軌道に沿う波束の集中

$K$ を、時刻 $0$ から $t$ まで衝突も爆発も起こさない古典初期点のコンパクト集合とし、$\Phi_t$ を古典流とする。$z_s\in K$、$w_s=\Phi_t z_s$ に対し、個別の波束の Husimi 分布には

$$
\nu_h[\phi_s(t)]\{u:|u-w_s|\ge a\}\le C_{K,t} h/a^2\qquad (0<a\le1) \tag{2}
$$

が成り立つ。ここでは $K$ 外の軌道について何も仮定しない。

実際、$\Phi_t K$ は逆向きに時間 $t$ だけ正則に戻れる開集合の中のコンパクト集合である。$w\in\Phi_t K$ ごとに、その開集合内に台を持つ固定半径の滑らかな関数 $f_w$ を平行移動で取り、$0\le f_w\le1$、$f_w(w)=1$、$1-f_w(u)\ge c\min(1,|u-w|^2)$ とする。共通のコンパクトな台の上で全ての階数の導関数が一様に有界になる。

[Paper V 補題2.2・命題2.3](https://github.com/openai/math/blob/main/preprints/Newtonian-explosions-and-superlinear-escape-in-the-semiclassical-limit-December-29-2026/build/main.tex#L714-L965) の式 (2.9) の第1項と Weyl・anti-Wick 量子化の $O(h)$ の差を用いると、固定 $t$ で

$$
U_h(t)^*\operatorname{AW}_h(f_w)U_h(t)
=\operatorname{AW}_h(f_w\circ\Phi_t)+O_{K,t}(h)
$$

を作用素ノルムで得る。合成関数は流の定義域の外でゼロ拡張する。$w=w_s$ として初期波束で期待値を取ると、$z_s$ で値が $1$、勾配がゼロの関数を分散 $h$ のガウスで平均するため $1-O(h)$。これで (2) が従う。縮む窓の指示関数には Egorov の定理を直接使っていない。

## 3　共通の対数下界

$t$ が十分小さいとき、全ての $i,k$ に対して

$$
\left|\frac{\partial (\Phi_t z)_{x_{i1}}}{\partial x_{k1}}\right|\ge c_t>0
$$

となる、$t$ に依存しない小さな閉直方体 $B=\prod_i B_i$ を取れる。例えば初期位置が第一軸上で $x_i=i e_1$、速度がゼロの配置を中心に取る。$i\ne k$ のとき、中心での加速度第一成分の $x_{k1}$ 微分は $-2/|i-k|^3$。位置の微分は $-t^2/|i-k|^3+O(t^3)$ で、$i=k$ では $1+O(t^2)$。滑らかな流の一様な短時間展開と連続性から、この箱で各微分の符号が一定で絶対値に上記の下界がある。箱内では短時間の全軌道が正則である。$p=\mu(B)>0$ と置く。$c_t$ は $t\downarrow0$ で小さくなってよい。

ここで一つの $t>0$ を固定する。異なる二ラベル $s,s'$ がともに箱内で、ある粒子 $i$ の最終位置第一成分が距離 $r$ 以下になる確率は、一対・一粒子につき $O_t(r)$。実際 $s_k\ne s'_k$ となる $k$ を一つ選び、$z_{k,s_k}$ の位置第一成分以外を全て条件付ける。$s'$ の出力は固定され、$s$ の出力は箱内で傾きの絶対値が $c_t$ 以上の単調関数であり、残した変数の密度は有界である。全対・全粒子の和を取ると

$$
O_t(ND^2 r)=O_t(h_n^{1/3-2b})=O_t(h_n^{1/12}).
$$

従ってほとんど確実に十分大きな全ての $n$ で、箱内の $L=(p+o(1))D$ 個のラベルは各粒子の最終位置第一成分で距離 $r$ より離れる。$L$ の評価には境界の測度がゼロであることを使った。

分割の両側で一粒子ずつ選ぶ。局所 Husimi 測定の位置第一成分が、自分の粒子でのラベル $s$ の予測値の半径 $r/3$ に入れば $s$ を、どれにも入らなければ別の記号を出力する。各側で窓は互いに素である。両者が $s$ を出す事象の POVM 要素を $E_s$ とする。個別の波束では (2) により失敗確率が $O_t(h/r^2)=O_t(h_n^{1/3})$。$0\le E_s\le1$ より

$$
|\langle\phi_s(t),\Psi_h(t)\rangle|
\le\sqrt{\langle\Psi_h(t),E_s\Psi_h(t)\rangle}
 +\sqrt{\langle\phi_s(t),(1-E_s)\phi_s(t)\rangle}.
$$

第2項は $O_t(h_n^{1/6})=o(D^{-1/2})$。従って (1) より**全状態**で各一致確率は $1/(4D)$ 以上。箱外の分枝による干渉の符号を仮定する必要がない。

出力の同時分布から重み $L/(4D)$ の一様対角分布を取り分ける。混合を表す二値変数のエントロピーは最大1ビットなので、相互情報量の連鎖則と局所測定によるデータ処理不等式から

$$
2S_A\ge I(Y_i;Y_l)\ge\frac{L}{4D}\log_2 L-1,\qquad
\liminf_{h\to0}\frac{S_A}{\ell_h}\ge\frac{pb}{8}. \tag{3}
$$

情報量の評価は [Paper V §12.5](https://github.com/openai/math/blob/main/preprints/Newtonian-explosions-and-superlinear-escape-in-the-semiclassical-limit-December-29-2026/build/main.tex#L6510-L6552) と同じ原理を使った。ここでは測定分解能も復号方法も $h$ に依存する。原典の固定幅の位置読み取りについての下界ではない。

## 4　全体のエネルギーから得る上界

純粋状態のため分割の小さい側を $A$ としてよい。$m=3\min(|A|,N-|A|)\le9$ をその座標数とする。初期の $\langle |P|^2+|x|^2\rangle$ は一様有界である。三次元の Hardy 不等式と Cauchy–Schwarz、あるいは [Paper V 補題2.1](https://github.com/openai/math/blob/main/preprints/Newtonian-explosions-and-superlinear-escape-in-the-semiclassical-limit-December-29-2026/build/main.tex#L560-L601) より、位置ポテンシャルを $V$ として

$$
\langle |V|\rangle_t\le C h^{-1}\|P\Psi_h(t)\| .
$$

エネルギー保存と初期エネルギーの一様な上界から、$u=\|P\Psi_h(t)\|$ に対し $u^2/2\le C+C h^{-1}u$ なので $u=O(h^{-1})$。位置の運動方程式を積分すれば $\|x\Psi_h(t)\|\le\|x\Psi_h(0)\|+\int_0^t\|P\Psi_h(s)\|\,ds=O_t(h^{-1})$。[Paper V 補題2.4の証明](https://github.com/openai/math/blob/main/preprints/Newtonian-explosions-and-superlinear-escape-in-the-semiclassical-limit-December-29-2026/build/main.tex#L966-L1030) の積分式を使える。初期状態は各 $h$ で有限個のガウスの和で、三次元では衝突面の法線方向で $1/|x_i-x_k|$ は局所二乗可積分である。

補助振動子 $G_A=|P_A|^2+|x_A|^2$ の期待値は $O_t(h^{-2})$。逆温度 $h^2$ の分配関数と Gibbs のエントロピー上界は

$$
Z=\operatorname{Tr} e^{-h^2G_A}=(2\sinh h^3)^{-m},\qquad
S_A\le\log_2 Z+\frac{h^2}{\ln 2}\operatorname{Tr}(\rho_A G_A)
\le 3m\ell_h+O_t(1). \tag{4}
$$

この部分には波束の分離は不要である。この上界の導出には、十分条件として初期二次モーメントの一様有界性を使った。これは弱収束だけからは従わない。Gibbs 原理については [Winter (2016)、pp. 7–10](https://arxiv.org/pdf/1507.07775#page=7) 参照。

## 5　分枝数が少ないときの上界の改善

$\eta>0$ を固定し、境界が $\mu$ 零で $\mu(K)>1-\eta$ となる衝突面から離れたコンパクト集合 $K$ を取る。大きな閉球内で全ての初期間隔が小さな正定数以上となる条件を課せばよい。この $K$ に対し時間上限 $t_0$ を十分小さくすれば、$[0,t_0]$ で $K$ の全ての軌道が正則になる。§3 の箱 $B$ は先に固定し、$t_0$ のみを縮める。

$z_s\in K$ の各分枝に対し、$A$ 側位相空間で $w_{s,A}$ を中心とする半径 $\sqrt h D$ の球を $B_s$ と置き、

$$
T_s=\operatorname{AW}_{h,A}(\mathbf1_{B_s}),\qquad
Q_s=\mathbf1_{[1/2,1]}(T_s)
$$

とする。コヒーレント状態の分解から $0\le T_s\le1$、$\operatorname{Tr} T_s=\operatorname{vol}(B_s)/(2\pi h)^m=D^{2m}/(2^m m!)$。従って $\operatorname{rank}Q_s\le2\operatorname{Tr}T_s$ で $1-Q_s\le2(1-T_s)$。部分系の Husimi 分布は全体系の周辺分布なので、(2) と $\sqrt h D\to0$ から

$$
\|((1-Q_s)\otimes I)\phi_s(t)\|=O_{K,t}(1/D).
$$

全ての $K$ 内分枝の $Q_s$ の像が張る空間への直交射影を $Q$ とする。ランクは $R\le C_m D^{1+2m}$。規格化した和のうち $K$ 内分枝の $Q$ 外への漏れノルムは三角不等式で $O_{K,t}(D^{-1/2})$。$K$ 外分枝だけの和のノルムは、初期の指数的な内積評価、ユニタリ性、経験測度の収束により $\sqrt{1-\mu(K)}+o(1)$ 以下である。よって $\operatorname{Tr}((1-Q)\rho_A)\le\eta+o(1)$。

$\rho_A$ の固有値を降順に並べ、先頭 $R$ 個を除いた部分を作用素 $\tau$、その重みを $q=\operatorname{Tr}\tau$ とする。先頭 $R$ 個の和がランク $R$ の射影上の重みの最大値なので $q\le\eta+o(1)$。$0\le\tau\le\rho_A$ である。スペクトルをこの二群に分け、正規化した尾 $\tau/q$ に (4) と同じ Gibbs 評価を適用すると、二値エントロピー $H_2$ を用いて

$$
\begin{aligned}
S_A &\le H_2(q)+(1-q)\log_2 R+q\log_2 Z+
\frac{h^2}{\ln 2}\operatorname{Tr}(\tau G_A),\\
\limsup_{h\to0}\frac{S_A}{\ell_h}
&\le (1+2m)b+3m\eta . \tag{5}
\end{aligned}
$$

$q=0$ なら尾の項はゼロである。ここで $Q$ で切った波動関数のエネルギーを仮定せず、固有値の尾に対する $\operatorname{Tr}(\tau G_A)\le\operatorname{Tr}(\rho_A G_A)$ を使っている。

## 6　二つの範囲の分離

以下の順序で定数を決める。

1. §3 の箱を固定し、$p=\mu(B)>0$ を得る。
2. $b_{\rm F}=1/8$、$b_{\rm S}=\eta=p/10^4$ とし、§5 の $K$ と $t_0$ を選ぶ。
3. 一つの $0<t\le t_0$ を固定する。両族で標本の条件を満たす確率は1なので、そのような実現を固定する。全ての粒子を同時に分離したので分割はどれでもよい。

(3)–(5) と $m\le9$ より

$$
\frac{p^2}{80000}
\le\liminf\frac{S_A^{\rm S}}{\ell_h}
\le\limsup\frac{S_A^{\rm S}}{\ell_h}
\le\frac{46p}{10^4}
<\frac{p}{64}
\le\liminf\frac{S_A^{\rm F}}{\ell_h}
\le\limsup\frac{S_A^{\rm F}}{\ell_h}\le3m .
$$

従って、例えば $n$ が偶数の区間で F、奇数の区間で S を採れば命題案の非収束例を得る。初期分布と二次モーメントはどちらの部分列でも同じ極限を持つ。

**残る問題。** この構成は、決められた一つの初期族に対する精密係数、任意の固定正時刻での非収束、固定幅で測る相互情報量の発散速度、計算可能な閾値の有無を決めない。また、古典的な有限時間発散の頻度は使っていない。したがって、この例の対数発散を重力の特異性や計算不能性の証拠にすることはできない。
