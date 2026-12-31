"""Independent witness, tie and short integer-bound checks for tri96-k8-p1000."""
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from math import comb
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
WITNESS = "8f25ce7610af755cbd21b70b12e35b7149df922e23315445817de3c7b184b87c"
if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def span(rows):
    out = [0]
    for r in rows:
        out.extend([r ^ u for u in out])
    assert len(set(out)) == 1 << len(rows)
    return out


def evaluate(S, L):
    assert len(S) == 7 and len(L) == 8
    assert all(0 < v < 1 << 56 for v in S + L)
    assert all(v.bit_count() % 2 == 0 for v in S)
    assert all(v.bit_count() % 2 == 1 for v in L)
    for x, y in combinations(S + L, 2):
        assert not ((x & y).bit_count() & 1)
    for x, y, z in combinations(S + L, 3):
        assert not ((x & y & z).bit_count() & 1)
    words = span(S + L)
    stabilizers = span(S)
    hist = Counter(w.bit_count() for w in stabilizers)
    assert hist == {0: 1, 22: 12, 24: 4, 26: 12, 28: 48, 30: 36, 32: 11, 34: 4}
    columns = [sum(((r >> j) & 1) << h for h, r in enumerate(L + S)) for j in range(56)]
    labels = [p >> 8 for p in columns]
    assert len(set(labels)) == 56 and all(labels)
    triples = [x ^ y ^ z for x, y, z in combinations(columns, 3) if (x ^ y ^ z) < 256]
    assert len(triples) == 240
    multiplicities = Counter(x ^ y for x, y in combinations(labels, 2))
    assert sum(comb(v, 2) for v in multiplicities.values()) == 3 * 2946

    # Direct integer propagation of probability mass on all syndrome pairs.
    # We process row parities together, with stabilizers in the high bits.
    mass = [1] + [0] * 32767
    for column in columns:
        mass = [999 * amount + mass[j ^ column] for j, amount in enumerate(mass)]
    assert sum(mass) == 1000**56
    A = Q(sum(mass[:256]), 1000**56)
    B = Q(mass[0], 1000**56)
    # Independent character-sum calculations from both enumerators.
    z = Q(499, 500)
    ph = [z**j for j in range(57)]
    assert A == sum(ph[u.bit_count()] for u in stabilizers) / 128
    full = Counter(v.bit_count() for v in words)
    assert B == sum(c * ph[t] for t, c in full.items()) / 32768
    q = 1 - B / A
    assert 0 <= q <= Q(1, 10**6)
    normalized = tuple(sorted(min(r ^ s for s in stabilizers) for r in L))
    return (7 / A, q, 56, 15), normalized, A, full, sum(bool(v) for v in triples)


def published_rank_bounds():
    raw = (ROOT / "data" / "pareto_frontier.json").read_bytes()
    assert sha256(raw).hexdigest() == "2a6855bc82ff67c5c7f5d9730abf9d32ea1a28ee1f126a627e5d85d0bafa670f"
    catalog = json.loads(raw)
    assert catalog["maximum_protocol_length"] == 54
    assert catalog["minimum_distance"] == 3 and catalog["intrinsic_outputs_only"]
    assert catalog["pareto_partition"] == ["output_id", "exact d_Z"]
    assert catalog["pareto_objectives"] == ["n", "N"]
    profiles = {}
    counts = []
    for item in catalog["protocols"]:
        rows = [int(w, 2) for w in item["generator_matrix_rows"][:item["k"]]]
        gram = [sum(((u & v).bit_count() % 2) << j for j, v in enumerate(rows)) for u in rows]
        pivots = {}
        for v in gram:
            while v and v.bit_length() in pivots:
                v ^= pivots[v.bit_length()]
            if v:
                pivots[v.bit_length()] = v
        rank = len(pivots)
        assert profiles.setdefault(item["output_id"], rank) == rank
        counts.append((item["n"], rank))
    assert len(profiles) == 62 and len(counts) == 74
    assert max(r for _, r in counts) == 6
    assert max(r for n, r in counts if n <= 50) <= 5
    assert [n for n, r in counts if r == 6] == [52, 52]
    print("Checked all 74 published shorter representatives and both dot-rank bounds.")


def bounds(cost):
    assert 1 + 999**2 < 10**6
    max_larger = 1 - 57 * Q(999, 1000)**95 / 1000
    assert max_larger > 0 and 57 / (8 * max_larger) > cost
    max_accepted = {j: comb(56, j - 1) // j for j in range(3, 57)}
    assert sum(Q(c, 999**j) for j, c in max_accepted.items()) < Q(1, 10**6)
    max_lower = 999**56 + 235 * 999**53 + sum(
        max_accepted[j] * 999**(56-j) for j in range(4, 57))
    min_witness = 999**56 + 240 * 999**53 + 2946 * 999**52
    assert max_lower < min_witness <= (7 / cost) * 1000**56
    assert 56 * 55 // 2 == 1540
    assert (2**10 - 1) * 2 > 1540
    assert 4 * (2**9 - 1) > 1540
    assert 1540 - (2**10 - 1 - 56) < 3 * 236
    assert 1540 - 2 * (2**9 - 1 - 56) < 3 * 236
    assert 1540 - (4 * (255 - 56) + 256) < 3 * 236
    assert not {64 - 8 * j for j in range(1, 6)} & {(4 * t)**2 for t in range(4)}
    old = (1 + 28 * Q(499, 500)**24 + 64 * Q(499, 500)**28 + 35 * Q(499, 500)**32) / 128
    assert cost < 7 / old
    print("Exact length, multiplicity, score threshold and error bounds passed.")


def decode(q):
    return Q(int(q["num"], 16), int(q["den"], 16))


def main():
    payload = (ROOT / "witness.json").read_bytes()
    assert sha256(payload).hexdigest() == WITNESS
    data = json.loads(payload)
    assert set(data) == {"n", "logical", "stabilizers"} and data["n"] == 56
    def read(key):
        assert all(len(r) == 56 and set(r) <= {"0", "1"} for r in data[key])
        return [int(r[::-1], 2) for r in data[key]]
    S, L = read("stabilizers"), read("logical")
    winner, physical, A, hist, harmful = evaluate(S, L)
    official = json.loads((ROOT / "score.json").read_text())
    assert winner == (decode(official["cost"]), decode(official["q_bad"]), official["n"], official["rank"])
    assert harmful == 240
    published_rank_bounds()
    bounds(winner[0])
    print(f"Verified 56 inputs, rank 15, cost {float(winner[0]):.15f}, "
          f"joint conditional error {float(winner[1]):.15g}, acceptance {float(A):.15f}.")
    results = Path(sys.argv[1]) if len(sys.argv) == 2 else ROOT / "ties.txt"
    seen = set()
    lines = results.read_text(encoding="ascii").splitlines()
    for row in lines:
        n, defect, radical, count, *words = map(int, row.split())
        assert (n, defect, radical, count, len(words)) == (56, 0, 0, 7, 15)
        stabilizer, logical = words[:count], words[count:]
        candidate, normal, a, full, _ = evaluate(stabilizer, logical)
        assert candidate == winner and a == A and full == hist
        assert set(span(stabilizer)) == set(span(S))
        seen.add(normal)
    assert physical in seen and len(seen) == 16
    print(f"Rechecked {len(lines)} hits. All 16 distinct logical spaces have the exact same score.")


if __name__ == "__main__":
    main()
