# 三体の補証 P・N の改訂記録

[English](../../review/three-way-revisions.md) · [補証の案内](README.md) · [統合稿](../multiscale/three-way.md)

2027年1月2日。Claude による AI 点検で挙がった6件と、その後の検討をまとめます。原稿は [P・純度](three-way-purity.md) と [N・非共鳴](three-way-nonresonance.md) です。統合稿は据え置きました。今回加えた二つの証明は、点検後に書いた研究草稿です。

## 二つの補足証明

**P §8（P10–P12）**　抽選を見てから測度1以下の集合を選べる場合、等間隔の波束で期待値の下界に調和数 $\mathcal H_{D/4}$ が現れます。離散 Fourier 変換で得た独立な複素ガウスの中から最大の項を選ぶためです。この緩和問題では $\ln D$ が必要です。実際の相手二粒子が作れる重みに絞っても必要かは未解決です。[検算](../../review/three_way_log_check.py) · [出力](../../review/three-way-log-results.txt)

**N §9（N11–N16）**　親を二つ共有する二組の変分行列に、次数18以下の非自明な混合多項式関係を構成します。変数の個数の比較だけでは多項式の存在は従いません。回転同変性から連立方程式を作り、独立な二組では消えない小行列式を示します。§9.4 の別証明では一組を90度回転します。一組で階数が10から11に増える計算の係数 $1/4860$ と、独立な二組での極限の階数18を有理数で照合できます。最小次数は決めていません。[検算](../../review/three_way_rotation_check.py) · [出力](../../review/three-way-rotation-results.txt)

## 6件の指摘と反映先

| 項目 | 反映先 | どこが変わったか |
|---|---|---|
| 1 | P §§1, 5 | 三粒子すべてで親組を識別できる間隔を指定。部分トレースで交差項が消える理由と、残ったブロックの直交性を分けて説明。 |
| 2 | P §§1, 3, 6 | 切替条件を $\ln\Delta_h=o(L)$ に緩和し、(P9) への影響を追跡。 |
| 3 | N §9 | 親の共有が作る関係を回転から導出。全組の同時交換には引き続き §6 が必要。 |
| 4 | P §8 | 重みを自由に選べる場合の対数因子を解析的に評価。 |
| 5 | N §§5–6 | 有限次数ごとの重みの差の範囲と、振幅を零に戻す際の Taylor 係数の連続性を明記。 |
| 6 | P §§3, 7 | 出力ごとの一様評価で係数3を除き、モーメントの条件と可逆性の十分条件を整理。 |

非対称方向の大偏差下界には、[第VI部補遺2](../multiscale/gaussian-swap.md) §§6–8 の位相表、箱の Fourier 評価 (21)、真の発展への移行 (29) が別途必要です。この部分と同時大偏差原理全体の検証は今回の範囲外です。専門家による査読と形式検証は未実施です。

## 別実装の記録

ルートの `python -B reproduce.py` は上記の補足検算2本を含みます。次の4本は AI 点検時の別実装です。ルートで `python -B review/ファイル名` として個別に実行します。時間のかかる計算を含み、丸めや探索結果は環境に依存します。報告中の節番号と推測は改訂前の記録です。混合関係の根拠は N §9 を参照してください。

| 対象 | コード | 出力 |
|---|---|---|
| 短時間の変分・純度・直和 | [three_way_proofs_independent_p.py](../../review/three_way_proofs_independent_p.py) | [P](../../review/three-way-proofs-independent-p-results.txt) |
| 重みの選択と分布 | [three_way_proofs_independent_p2.py](../../review/three_way_proofs_independent_p2.py) | [P2](../../review/three-way-proofs-independent-p2-results.txt) |
| 周期軌道・固有角 | [three_way_proofs_independent_n.py](../../review/three_way_proofs_independent_n.py) | [N](../../review/three-way-proofs-independent-n-results.txt) |
| 共有変数と数値階数 | [three_way_proofs_independent_n2.py](../../review/three_way_proofs_independent_n2.py) | [N2](../../review/three-way-proofs-independent-n2-results.txt) |
