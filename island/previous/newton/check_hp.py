"""HP 回路の一様な二値入力。π/8 点の 3 受信先 × 3 軸を整数演算で検算する。

python -B check_hp.py    Python 3.10+、標準ライブラリのみ、出力は画面だけ。
R. Tono, The-black-hole-information-paradox, log/verification/
HP_recovery_notes_en.md, "The six-qubit circuit" の W, P, R を使用。
受信系 (j,E2,E3) での固定1軸、一括可換測定、適応可換測定木の三つを調べる。
各木は最終的にビットを答え、全結果を含める。ベル射影の最適化とは別問題。
"""
from functools import lru_cache
from itertools import product

I = "III"
PAULIS = ["".join(p) for p in product("IXYZ", repeat=3)]
BITS = list(product((0, 1), repeat=3))


def require(test):
    if not test:
        raise ArithmeticError("verification failed")


@lru_cache(None)
def mul(a, b):
    """Pauli 積 a b = i^k w。"""
    k, w = 0, ""
    for x, y in zip(a, b):
        if x == y:
            w += "I"
        elif "I" in (x, y):
            w += y if x == "I" else x
        else:
            k += 1 if x + y in ("XY", "YZ", "ZX") else -1
            w += next(z for z in "XYZ" if z not in (x, y))
    return k % 4, w


def act(word, bits):
    """計算基底の像 (i の指数, 出力ビット列)。"""
    k = sum((a == "Y") + 2 * b * (a in "YZ") for a, b in zip(word, bits))
    return k % 4, tuple(b ^ (a in "XY") for a, b in zip(word, bits))


def W(a, b, c):
    return a ^ b ^ c, a ^ b, a ^ c


def logical(j, axis):
    """回転前の 4 Λ_j(σ_axis) を W の計算基底から再構成。j は 0 始まり。"""
    images = {}
    for a, b, c in BITS:
        k, (ap,) = act(axis, (a,))
        d = W(a, b, c)
        for bp, cp in product((0, 1), repeat=2):
            dp = W(ap, bp, cp)
            if all(d[t] == dp[t] for t in range(3) if t != j):
                r = (d[j], b, c)
                require(r not in images)
                images[r] = k, (dp[j], bp, cp)
    require(len(images) == 8)
    for word in PAULIS:
        for k in [0, 2]:
            if all(act(word, r) == ((u+k) % 4, y) for r, (u, y) in images.items()):
                return word, 1 if k == 0 else -1
    raise ArithmeticError("logical Pauli not found")


def signal(j, axis):
    """ρ_± = (I ± T)/8。T の各係数を (a+b√2)/2 として (a,b) で返す。"""
    word, s = logical(j, axis)
    terms = {word: s}
    n = 0
    for gate in ["IXZ", "IZX"]:  # E 側へ移した転置はこの場合同じ
        parities = {mul(gate, w)[0] % 2 for w in terms}
        require(len(parities) == 1)
        if 1 in parities:
            # 反可換なら共役作用で (w+i gate w)/√2
            n += 1
            for w, v in list(terms.items()):
                k, u = mul(gate, w)
                require(u not in terms)
                terms[u] = v if k == 3 else -v
    return {w: [(2*v, 0), (0, v), (v, 0)][n] for w, v in terms.items()}


ROOT = ((I, 1),)


@lru_cache(None)
def choices(h):
    """符号つき可換群 h の全てのランク+1 拡大から、測定の両枝を作る。"""
    seen = {w for w, _ in h}
    out = []
    for w in PAULIS:
        if w in seen or any(mul(w, r)[0] % 2 for r, _ in h):
            continue
        coset = []
        for r, sign in h:
            k, g = mul(w, r)
            coset.append((g, sign if k == 0 else -sign))
            seen.add(g)
        out.append(tuple(tuple(sorted(h+tuple((u, b*v) for u, v in coset)))
                         for b in (1, -1)))
    return out


def score(j, axis):
    # 一つの信号では √2 の有無が全項で共通なので最大化は整数の比較でよい。
    co = signal(j, axis)
    index = int(any(b for a, b in co.values()))
    require(all(v[1-index] == 0 for v in co.values()))
    t = {w: v[index] for w, v in co.items()}
    fixed = 8 * max(map(abs, t.values()))
    groups = {}

    @lru_cache(None)
    def optimal(h):
        if len(h) == 8:
            # 完全測定後の一結果。最適な二値判定は信号の符号を答える。
            leaf = abs(sum(s*t.get(w, 0) for w, s in h))
            groups.setdefault(tuple(w for w, _ in h), []).append(leaf)
            return leaf
        return max(optimal(x)+optimal(y) for x, y in choices(h))

    adaptive = optimal(ROOT)
    require(len(groups) == 135 and all(len(g) == 8 for g in groups.values()))
    joint = max(sum(g) for g in groups.values())
    # 符号付き可換群のランク 0,1,2,3 の全状態数
    require(optimal.cache_info().currsize == 1 + 126 + 1260 + 1080)
    # 以下の各整数 k は確率 1/2 + k (√2)^index / 32 を表す。
    return index, fixed, joint, adaptive


if __name__ == "__main__":
    print("j axis | fixed / simultaneous / adaptive")
    for j, axis in product(range(3), "XYZ"):
        result = score(j, axis)
        expected = ((0, 16, 16, 16) if axis == "Y" else
                    (0, 8, 8, 16) if j == 0 else (1, 8, 8, 8))
        require(result == expected)
        p = {(0, 16): "1", (0, 8): "3/4", (1, 8): "(2+sqrt(2))/4"}
        print(j+1, axis, "|", " / ".join(p[result[0], v] for v in result[1:]))
    print("PASS: 9 cases; 135 bases and 2467 signed states each.")
