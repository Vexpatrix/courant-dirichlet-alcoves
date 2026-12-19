"""CPU check of spectral counts, F4 clipping and D4 diagram data.
This program does not attempt spatial exclusions. Run verify.py for the proof."""
from pathlib import Path
from collections import Counter
from itertools import permutations
import json
from roots import candidates, add, series
from clips import cart

def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    table = {
        "A3": (11, 3), "B3": (18, 2), "C3": (19, 2), "A4": (19, 6),
        "B4": (27, 4), "C4": (36, 3), "D4": (15, 6), "F4": (44, 3),
    }
    boxes = json.loads(Path("boxes.json").read_text())
    orders = sorted({m for k, (_, rows) in boxes.items() if k.startswith("F4_")
                     for m, l, h, b in rows})
    for t, counts in table.items():
        L = list(candidates(t))
        summary = len(L), max(len(x[3]) for x in L)
        assert summary == counts and [x[1] for x in L[:2]] == [1, 2]
        print(t, "levels and largest multiplicity", *summary)
        for c, n, R, A, rho in L:
            if t == "D4" and len(A) > 1:
                tags = []
                for x in A:
                    a, b, k, d = add(x, rho, -1)
                    assert not any(i % 2 for i in (a-b,b-k,k+d,k-d))
                    tags.append(((b-k)//2, ((a-b)//2,(k+d)//2,(k-d)//2)))
                center, tag = tags[0]
                assert len(set(tags)) == len(A)
                assert set(tags) == {(center, p) for p in permutations(tag)}
                if c % 2:
                    classes = Counter(((a+c0)%2, (b+c0)%2) for _, (a,b,c0) in tags)
                    assert classes == Counter({x: len(A)//3 for x in [(1,0),(0,1),(1,1)]})
                if len(A) == 6:
                    assert (c,n) in [(39,16),(51,38)] and center == 0
                    assert sorted(tag) == [0,1,2 if c==39 else 3]
                    assert len(series(t,c,A,rho)[1]) == 6
                    continue
            if n > 2:
                _, rows = boxes.pop(f"{t}_{c}")
                assert rows and all(len(l)==len(h)==len(A) for m,l,h,b in rows)
    assert not boxes and orders
    for m in orders:
        cells, weights = cart(m)  # includes the rational total-volume check
        assert len(cells) == len(weights) and min(weights)>0
        print("F4 order",m,"pieces",len(cells),"total weight",int(weights.sum()))
    print("Geometry checks passed. Run verify.py for the spatial inequalities.")

if __name__ == "__main__":
    main()
