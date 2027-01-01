# 三体の統合稿を支える二つの補証

[English](../../review/README.md) · [三つの散歩道](../../trails/README_ja.md) · [統合稿](../multiscale/three-way.md)

**[2027年1月2日改訂](three-way-revisions.md)**　P §8 で重みを自由に選べる場合の対数因子を、N §9 で親を二つ共有する場合の混合多項式関係を扱います。

等質量三粒子を同じ配置に置いて、位相をくじで選ぶと係数は (1, 1, 1) に集中する。一方、位相を設計すると (1, 1, 0) も実現できる。この二つの結論では、証明の難所が違う。

| 問い | 読む箇所 | 議論の範囲 |
|---|---|---|
| 一人分の抽選を見てから残り二人が最適化してもよいか | [純度評価](three-way-purity.md) §§2–6 · [PDF](../output/pdf/three-way-purity.pdf) | 親組ごとの二次伝播で純度を変位の積分に書き直す。親組を識別できる配置で、上界から親組数の因子を除く。真の発展への移行には別途、配置の一様近似が必要。 |
| 一部の粒子だけ小さい係数にするには何が必要か | [交換補題と非共鳴](three-way-nonresonance.md) §§3–6 · [PDF](../output/pdf/three-way-nonresonance.pdf) | 相対周期軌道の周波数差の二次係数は 21/215。十分小さい正の振幅では高々可算個を除いて条件 (N1) が成立する一方、破れる振幅も稠密。全ての親組を同時に扱う。 |

[Claude による統合稿の点検記録](three-way-review.md)と[回答・訂正](three-way-response.md)を対にして読む。回答 §4 は対角方向だけで式 (20) を導く別証明、§5 は二体で古典極限だけを固定したときの別構成。非対称方向の大偏差下界には交換補題に加え、[第VI部補遺2](../multiscale/gaussian-swap.md) §§6–8 の構成が引き続き必要となる。

## 検算の読み方

ルートの `python -B reproduce.py` が[補証2稿の検算](../../review/three_way_proof_checks.py)と[参照出力](../../review/three-way-proof-results.txt)を含む。純度を二通りに計算した9例の最大差は約 2.13 × 10⁻¹⁴。逆伝播の向きを誤った対照実験では約 0.705 になる。円軌道での特性多項式は記号計算で照合した。

以下は別実装の追加検算。ルートで `python -B` にスクリプトのパスを続ける。実行環境によって丸めや探索値が変わり得る。有限計算で連続極限や全次数の非共鳴を確かめることはできない。すべて専門家査読前の研究草稿である。

- 統合稿 · [review/three_way_independent.py](../../review/three_way_independent.py) · [出力](../../review/three-way-independent-results.txt)
