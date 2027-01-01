# 最初の Pauli 測定だけを使う、全回数の下界

## 1　必ず生じる混同の量

前節の剛性を定量化する。$B_i(p)=\binom qi p^i(1-p)^{q-i}$ とし、二項標本 $K$ を受け取る仮想実験を考える。$1\le s\le q$、$0<\epsilon\le1$ とする。$K=0,s$ のときだけ、確率 $\epsilon$ で値を共通の記号 $\star$ に変え、そのほかは $K$ 自身を見せる。その最適リスクは

$$
\begin{aligned}
r_q(s,\epsilon)=\min_{a_0,\ldots,a_q,a_\star\in[0,1]}
\max_{0\le p\le1}\bigg[&
\sum_{i=0}^q B_i(p)(1-\epsilon\,1_{\{0,s\}}(i))|p-a_i|\\
&+\epsilon(B_0(p)+B_s(p))|p-a_\star|\bigg].
\end{aligned}
$$

$(\lambda_1,d_1)=(2^{-q},7/25)$、$(\lambda_2,d_2)=(\lambda_3,d_3)=(1,3/5)$ とし、

$$
\epsilon_j=\frac{\lambda_j}{2((1+d_j^{-2})^q-1)}
$$

とおく。どの有限 $q\ge1$ でも

$$
R_{j,\mathrm{ad}}^{(q)}\ge
\min_{1\le s\le q}r_q(s,\epsilon_j)>r_q .
$$

*証明。* 共通の位相を一様に平均し、$K$ から観測への確率変換を見る。出力1では全て弱い枝、出力2・3では全ての旗を対象にする。この事象の確率が $\lambda_j$ である。旗と乱数を固定し、最初の非自明な Pauli を $P$、その重みを $s$ とする。測定がなければ任意に細分してよい。

$V$ を回転の積、$v_i=V|D_i\rangle$ とする。各非恒等の局所因子に対する回転後の非対角要素の絶対値は、$X,Z$ なら余弦または正弦の絶対値、$Y$ なら1である。従って前節の式より $|\langle v_0,Pv_s\rangle|\ge d_j^s/\sqrt{\binom qs}$。

葉の効果を $E_o$、確率を $u_o=\langle v_0,E_ov_0\rangle,\ w_o=\langle v_s,E_ov_s\rangle$ とする。二つの符号ごとの葉をまとめると効果は $(I\pm P)/2$ となる。正半定値性と三角不等式により

$$
\sum_o\sqrt{u_ow_o}
\ge\sum_\pm|\langle v_0,(I\pm P)v_s\rangle|/2
=|\langle v_0,Pv_s\rangle|.
$$

平方根の和と差に Cauchy–Schwarz を用いれば、共通質量は

$$
\sum_o\min(u_o,w_o)\ge
1-\sqrt{1-(\sum_o\sqrt{u_ow_o})^2}
\ge \frac{d_j^{2s}}{2\binom qs}=:h_s .
$$

対象にした旗と乱数での $s$ の無条件の重みを $w_s'$ とする。$\sum_s w_s'=\lambda_j$ なので、ある $s$ で

$$
w_s'h_s\ge\lambda_j\big/\sum_{l=1}^q h_l^{-1}=\epsilon_j.
$$

旗と乱数を観測に含めたままでも、$K=0$ と $s$ での全観測分布にこれだけの共通質量がある。この部分からちょうど $\epsilon_j$ を切り出し、正規化して $\star$ から生成する。両分布の残りは、それぞれのラベルから生成し、他の $K$ の場合は元の確率変換を使う。従って仮想実験から元の観測を模擬できる。位相平均での最悪誤差は元の最悪誤差以下であり、後処理と前節の剛性を使えば主張が従う。□

仮想実験で $\star$ の時だけ誤差を最大1と見積もると $0<\min_s r_q(s,\epsilon_j)-r_q\le\epsilon_j$。出力2でも $\epsilon_2$ は指数的に小さく、8回では $0.000013$ 未満である。これはこの下界式の限界を示す。実際の Clifford 制限の代価はもっと大きい可能性がある。

## 2　下界を強めるための有限次元化

最初の測定後に任意の量子測定を許すと、上の混同以外の制約も残せる。有限な $p$ の事前を $\pi$、位相を独立一様とする。$W$ の列を $v_i$ として

$$
G_\pm=W^\dagger(I\pm P)W/2,\qquad
C_b=\operatorname{diag}_{i=0}^q \int B_i(p)|p-b|\,d\pi(p).
$$

各符号で、行列 $M_{\pm,b}\succeq0$ を変数として

$$
\min\sum_{b\in\operatorname{supp}\pi}\operatorname{Tr}(C_b M_{\pm,b}),
\qquad
\sum_b M_{\pm,b}=G_\pm
$$

を解き、両符号の値を足す。この半正定値問題は最初の $P$ を固定した緩和の Bayes リスクに一致する。実際、後続測定の各効果を $(I\pm P)W/2$ で引き戻すとこの制約になる。逆に、この写像を極分解すれば、$G_\pm$ の支持上で $G_\pm^{-1/2}M_{\pm,b}G_\pm^{-1/2}$ を測れば実現できる。有限の事前では各事後中央値に支持点を選べる。

旗ごとに $P$ の最小を取り、その後で旗の平均を取れば適応下界となる。コピーの置換対称性から、同じ回転角と同じ Pauli 文字の組の出現個数だけが必要で、角度の種類が一定なら個数表の種類は $q$ の多項式個である。例えば $G_\pm$ の非自明な部分は、各ビットで $A_i=V_i^\dagger P_iV_i$ として

$$
(W^\dagger PW)_{kl}=
\frac{[u^kv^l]\prod_i( (A_i)_{00}+u(A_i)_{10}+v(A_i)_{01}+uv(A_i)_{11})}
{\sqrt{\binom qk\binom ql}}
$$

から得られる。ここで角括弧は指定単項式の係数を表す。後続に許した任意の量子測定が Clifford で実現できる保証はなく、この帰着単独ではどちらの出力が勝つかを決められない。
