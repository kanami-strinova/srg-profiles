"""Verify three explicit 1024-vertex graphs. Vertices are numbered 32*x+u."""

from itertools import combinations
from math import comb
from pathlib import Path

from check6 import read


def make(rows, flips):
    n = 1024

    def row(i):
        x, u = divmod(i, 32)
        bits = 0
        for y in range(32):
            a = (u & rows[x][y]).bit_count() + (tuple(sorted([x, y])) in flips)
            s = rows[y][x]
            w = sum(((a + (v & s).bit_count()) & 1) << v for v in range(32))
            bits |= w << (32 * y)
        return bits

    return list(map(row, range(n)))


def check(G):
    assert len(G) == 1024 and all(row.bit_count() == 496 for row in G)
    assert all(not ((r >> i) & 1) for i, r in enumerate(G))
    for i, j in combinations(range(1024), 2):
        assert (G[i] >> j & 1) == (G[j] >> i & 1)
        assert (G[i] & G[j]).bit_count() == 240


if __name__ == "__main__":
    rows, anchors = read()
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--export", type=Path, help="new directory for the hexadecimal adjacency rows"
    )
    dest = parser.parse_args().export
    if dest:
        dest.mkdir()
    full = []
    for name, flips in (
        ("base", set()),
        ("toggle_K6", {anchors[0]}),
        ("toggle_square", {anchors[7]}),
    ):
        G = make(rows, flips)
        check(G)
        if dest:
            (dest / (name + ".hex")).write_text(
                "".join(f"{r:0256x}\n" for r in G), encoding="ascii"
            )
        full.append(G)
        print(name, "checked SRG(1024,496,240,240)")
    for other in full[1:]:
        assert sum((r ^ s).bit_count() for r, s in zip(full[0], other)) == 2 * 32**2
    print("changed unordered adjacencies", 32**2)
    print(
        "K6 count increase implied by the proved Walsh identity",
        2 * 32**6 // (2 ** comb(6, 2)),
    )
