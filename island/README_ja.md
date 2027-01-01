# もつれを予測するなら、どの出力を受け取るか

[English](README.md) · **日本語** · [最新稿 HP-Next](HP-Next/HP-Next.md) · [偶奇を試す HTML](HP-Next/HP-Next.html) · [地図](../trails/README_ja.md)

6量子ビットの Hayden–Preskill 型模型で、早期放射を全部と、三つの出力のうち一つを受け取れるとします。どれを選ぶのがよいでしょう。$\cos(2\tau)=4/5$ で固定 Clifford 復号のベル忠実度を比べると、出力1の 0.82 を出力2・3の 0.90 が上回ります。ところが、**一度だけ受け取って特定のもつれの係数を予測する**と、最悪の場合の平均誤差は出力1の約 0.270 が、出力2・3の約 0.278 より小さくなります。

## なぜ順位が変わるのか

同じ未知の量子ビットを、位相もそろえて $q$ 回独立に準備します。ベル対は毎回新しく用意し、受信する出力の番号は全回共通です。推定の対象は、入力を計算基底で測ったときに 1 が出る確率 $p$ です。全分岐を含めて絶対誤差の期待値を求め、最悪の入力での値をできるだけ小さくします。出力2と3は対称なので同点です。

出力1では、観測結果の信頼度を「旗」で見分けられます。一度だけなら、信頼度が低いときに答えを中央に寄せられます。何度も受け取ると、**旗を読んでから測定方法を選べるかどうか**が順位を左右します。

| この角度で許す操作 | 誤差が小さい出力 | 順位が未解決の回数 |
|---|---|---|
| 全コピーに一つの固定 Clifford 回路を作用させて測定 | 1回は出力1、2〜11回は出力2・3。多数回については下記の十分条件あり | $12\le q<2^{100\,000\,000}$ |
| 安定化補助状態を使える適応 Clifford | 1〜8回は出力1 | 9回以上 |
| 任意の量子操作 | 全ての正の整数回で三出力が同点 | — |

**どこで順位を決められるか。** 表の数値は最適誤差の上下界です。誤差が小さい方を選びます。

| 方式と回数 | 出力1 | 出力2・3 | 結論 |
|---|---:|---:|---|
| [固定9回](HP-All/fixed/results.txt) | > 0.126400 | < 0.126334 | 2・3 |
| [固定10回](HP-All/fixed/results10.txt) | > 0.121300 | < 0.121251 | 2・3 |
| [固定11回](HP-Next/fixed/results.txt) | > 0.116800 | < 0.116788 | 2・3 |
| [適応8回](HP-All/adaptive/results8.txt) | < 0.10912428 | > 0.10923969 | 1 |
| 適応9回の[下界](HP-Next/adaptive/check_avx2.txt)と[上界](HP-Next/adaptive/opp_results.txt) | 0.102640561〜0.103643768 | 0.102824209〜0.117704000 | 区間が重なる |

固定11回の保証差は 0.000012 を超えます。適応9回では、仮に出力2・3が逆転しても差は 0.000819559 未満です。

[HP-Next §2](HP-Next/HP-Next.md) の計算機援用証明案では、$q\ge 2^{100\,000\,000}$ で固定測定の出力2・3が優位です。この巨大な数は十分条件です。途中に逆転や同点があるかは分かりません。適応測定では差の絶対値が $O(q^{-0.78})$ におさまるという評価が得られますが、符号は決まりません。『HP-Rank』§4 で十分多数回の順位を論じたのは、一組が最大5コピーで組間には古典情報だけを渡す場合です。

[偶奇の振動](HP-Next/binomial.md)は入力を中央に固定したときに現れます。制限なしの二項実験で最悪入力まで最適化すると第三項まで偶奇の係数が一致します。Clifford 制限下の振動は未解決です。

## ニュートン二体とのつながり

別の実験で、同じ論理入力をニュートン二体の波束の位相に符号化します。正の時刻を固定し、$C_h=S_1/\log_2(1/h)$ とします。第VIII部の仮定と評価を使った『HP-Newton』§3 の一様近似 $\sup_\psi |C_h-p|\leq\epsilon_h\to0$ が成り立つと、各出力の最適誤差の変化は高々 $\epsilon_h$ です。保証された差が $2\epsilon_h$ を超えれば、係数の予測でも順位が保たれます。固定11回の例では $2\epsilon_h<0.000012$ で十分です。

対象はこの符号と有限回路です。任意の重力波束や現実のブラックホールへの一般化は扱っていません。いずれも専門家の査読と形式検証を経ていない草稿です。

## 原稿を順に読む

展開した HTML はブラウザーで読めます。前の2本には手元で操作できる数値例があります。

1. [HP-Newton](previous/HP-Newton.md) · [HTML](previous/newton/HP-Newton.html)　位相符号、6量子ビット回路、ベル忠実度、最初の順位逆転。
2. [HP-Joint](previous/HP-Joint.md) · [HTML](previous/joint/HP-Joint.html)　共同測定、組ごとの選択、任意の量子操作。
3. [HP-Rank](HP-Rank.md) · [英訳](HP-Rank.en.md) · [HTML](HP-Rank.html)　比較できた回数の延長と、外挿できる範囲。先行稿で未解決とした回数の一部を更新しています。
4. [HP-All](HP-All/HP-All.md) · [英訳](HP-All/HP-All.en.md) · [HTML](HP-All/HP-All.html)　固定9・10回、適応8回と多数回での評価。
5. [HP-Next](HP-Next/HP-Next.md) · [英訳](HP-Next/HP-Next.en.md) · [HTML](HP-Next/HP-Next.html)　固定11回、偶奇の振動と適応9回の未確定区間。

『HP-Rank』の付録は[固定測定](fixed/README.md)、[適応測定の下界](adaptive/proof.md)、[Fisher 情報](fisher_tree.md)、[漸近評価](analytic/theorem.md)、[結合補題](analytic/coupling.md)です。

## 検算する

[本編と共通の環境](../requirements.txt)で Python、NumPy、SciPy を用意し、assert を有効にしたまま `island` ディレクトリで実行します。以下の14件は本編の検算とは別です。

```text
python -B quick_check.py
```

『HP-Newton』の4本、端点と分散の恒等式、適応5〜7回の上界、適応5回の下界、1〜3個の Fisher 情報の測定木、スペクトル評価の不等式を調べます。続編の5件では圧縮、二項実験の偶奇、ペア測定と論理式、適応9回の上界、固定多数回の定数を検算します。各プログラムが内部の判定を通ると最後に `PASS  14/14 island quick checks` と表示します。連続極限や漸近解析の証明は検算に含みません。

**残りの Python 検算**も同じ場所から実行できます。大きな基底や測定木の列挙には時間とメモリを要します。

```text
python -B previous/joint/check.py
python -B adaptive/verify.py 6 7
python -B fisher.py
python -B fisher_tree.py 4 5
```

出力例は [HP-Joint](previous/joint/results.txt) と [HP-Rank](results.txt) にあります。**固定6〜8回の検算**には AVX2 対応 CPU と C++20 コンパイラが必要です。`fixed` に移動して [Windows・Linux の手順](fixed/README.md)で `cert.cpp` をビルドし、`python -B check.py` を実行します。計算用の整数表が生成されます。[参照出力](fixed/results.txt)で上下界と代表数を照合できます。所要時間は環境によって変わります。

## 続編の整数検査

大きな一時ファイルを作るので、展開した作業用コピーを使います。表の場所は `island` からの相対パスです。固定・適応の列挙には AVX2 対応の x64 CPU と C++20 を使います。Windows の x64 開発環境では、各ディレクトリでソースごとに `cl /nologo /std:c++20 /O2 /arch:AVX2 /EHsc 名前.cpp` を実行してから、同じ場所で表のコマンドを実行します。

| 場所と説明 | ソース | 実行 |
|---|---|---|
| [HP-All/fixed](HP-All/fixed/README.md) | fixed9.cpp | `python -B check9.py` |
| [HP-All/fixed](HP-All/fixed/ten.md) | fixed10.cpp | `python -B check10.py` |
| [HP-All/adaptive](HP-All/adaptive/proof8.md) | lower8.cpp | `python -B lower8.py ./lower8.exe` |
| [HP-Next/fixed](HP-Next/fixed/README.md) | fixed11.cpp | `python -B check11.py` |
| [HP-Next/adaptive](HP-Next/adaptive/lower9.md) | lower9.cpp | `python -B lower9.py ./lower9.exe` |

適応9回の下界は旗の少数側の個数が 0、1、2 の区画を直接検査し、3、4 には共通下界を使います。この計算だけで勝敗は決まりません。[上界の計算](HP-Next/adaptive/upper.md)にも未知位相が含まれます。

多数回の[整数検査](HP-Next/analytic/integers.md)は別に行います。`HP-Next/analytic` で約 2 GB を確保し、空の作業ディレクトリ `WORK` を作成してから以下を実行します。BLAS は1スレッドを推奨します。検査器のビルドも最後のコマンドで行います。

```text
python -B bounds.py
python -B prepare.py WORK
python -B launch.py WORK
```

[整数検査の出力](HP-Next/analytic/integer.log)の最終行は `PASSED` で終わります。旧稿の浮動小数点による行列検査は [HP-All](HP-All/analytic/large-fixed.md) に残しています。
