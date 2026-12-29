"""The 35 fields in elliptic-quotients.tex. Python 3.8+, standard library.

Check the witnesses against the existing transcription of Shimada--Zhang,
Table 2 and compare to the independent bound from local Kodaira data.
"""
from math import prod

from cm_orders import component, strata
from elliptic_cm import possible_products, squarefree_part


def examples():
    last = None
    number = 0
    result = {}
    for roots, h, (a, b, c) in strata():
        if roots != last:
            last = roots
            number += 1
        stars = roots.count("D5")
        if h != 1 or stars > 1 or not all(r[0] == "A" or r == "D5" for r in roots):
            continue
        widths = tuple(sorted([component(r) for r in roots if r[0] == "A"]
                              + [1]*(6-stars-len(roots))))
        assert 2*stars+len(widths) == 6 and max(widths) >= 2
        assert sum(widths)+7*stars == 24
        assert prod(widths)*4**stars == a*c-b*b
        m = squarefree_part(prod(widths))
        assert m == squarefree_part(a*c-b*b)
        result.setdefault(m, (number, widths, stars))
    assert number == 325
    assert {m for m, (_, _, s) in result.items() if s} == {2, 26}
    assert set(result) == {squarefree_part(k) for k in possible_products()}
    assert len(result) == 35
    return result


if __name__ == "__main__":
    rows = list(sorted(examples().items()))
    for left, right in zip(rows[:18], rows[18:]+[None]):
        def columns(item):
            if item is None:
                return " & & "
            m, (number, widths, star) = item
            ns = ",".join(map(str, widths))
            return f"{m} & {number} & {ns}" + (r",*" if star else "")
        print(columns(left), "&", columns(right), r"\\")
