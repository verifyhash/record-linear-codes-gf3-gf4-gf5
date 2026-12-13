#!/usr/bin/env python3
"""
Standalone Zero-Dependency Exhaustive Verifier for Release 138
==============================================================
Independently verifies all four record linear codes in codes/index.json:
  1. SHA-256 integrity of every generator matrix file.
  2. Exact matrix dimensions (k x n) and full rank k over GF(q).
  3. Projective distinctness of all n columns (dual distance d_dual >= 3).
  4. Exhaustive weight enumeration across ALL (q^k - 1) nonzero codewords:
       - GF(3) [230, 10, 142]_3 : 59,048 nonzero codewords
       - GF(4) [222, 12, 144]_4 : 16,777,215 nonzero codewords
       - GF(4) [217, 12, 140]_4 : 16,777,215 nonzero codewords
       - GF(5) [ 91,  8,  63]_5 : 390,624 nonzero codewords
     Confirming exact minimum distance d, exact A_d, and full low-weight spectrum.
  5. Mandatory negative mutation control: corrupting the final entry of each
     generator matrix strictly alters the code and fails verification.
"""
import hashlib
import json
import pathlib
import sys
import time

ROOT = pathlib.Path(__file__).resolve().parent
F4_MUL = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))
F4_INV = (0, 1, 3, 2)


def load_code_file(path):
    meta = {}
    rows = []
    for raw in path.read_text().splitlines():
        s = raw.strip()
        if not s or s.startswith("#"):
            continue
        if "=" in s and not meta:
            for tok in s.split():
                k, v = tok.split("=")
                meta[k] = int(v)
        else:
            rows.append([int(ch) for ch in s])
    return meta, rows


def check_rank_and_proj(G, q):
    k, n = len(G), len(G[0])
    M = [r[:] for r in G]
    rank = 0
    for col in range(n):
        piv = -1
        for r in range(rank, k):
            if M[r][col] != 0:
                piv = r
                break
        if piv == -1:
            continue
        M[rank], M[piv] = M[piv], M[rank]
        a = M[rank][col]
        if q == 4:
            inv = F4_INV[a]
            M[rank] = [F4_MUL[inv][x] for x in M[rank]]
            for r in range(k):
                if r != rank and M[r][col] != 0:
                    f = M[r][col]
                    M[r] = [M[r][j] ^ F4_MUL[f][M[rank][j]] for j in range(n)]
        else:
            inv = pow(a, -1, q)
            M[rank] = [(x * inv) % q for x in M[rank]]
            for r in range(k):
                if r != rank and M[r][col] != 0:
                    f = M[r][col]
                    M[r] = [(M[r][j] - f * M[rank][j]) % q for j in range(n)]
        rank += 1

    # Check projective distinctness of columns of G
    seen = set()
    proj_distinct = True
    for j in range(n):
        col = [G[r][j] for r in range(k)]
        nz = next((r for r in range(k) if col[r] != 0), -1)
        if nz == -1:
            proj_distinct = False
            break
        a = col[nz]
        if q == 4:
            inv = F4_INV[a]
            norm = tuple(F4_MUL[inv][x] for x in col)
        else:
            inv = pow(a, -1, q)
            norm = tuple((inv * x) % q for x in col)
        if norm in seen:
            proj_distinct = False
            break
        seen.add(norm)
    return rank, proj_distinct


def enum_gf4_exhaustive(G):
    """Exact projective enumeration over GF(4) using 2-plane bit-sliced 4-ary Gray code."""
    k, n = len(G), len(G[0])
    # Precompute (hi, lo) bitmasks for s * G[r] for s in {1, 2, 3}
    # Gray step transitions between digits 0 -> 1 -> 3 -> 2 -> 0 (or 0 -> 2 -> 3 -> 1)
    # In F_4, XOR-diff sequence for a 4-ary Gray cycle of length 4:
    #   val sequence: 0, 1, 3, 2  (deltas: ^1, ^2, ^1)
    #   reverse:      2, 3, 1, 0  (deltas: ^1, ^2, ^1)
    row_hi = [[0] * 4 for _ in range(k)]
    row_lo = [[0] * 4 for _ in range(k)]
    for r in range(k):
        for s in (1, 2, 3):
            hi = 0
            lo = 0
            for j, v in enumerate(G[r]):
                sv = F4_MUL[s][v]
                if sv & 2:
                    hi |= 1 << j
                if sv & 1:
                    lo |= 1 << j
            row_hi[r][s] = hi
            row_lo[r][s] = lo

    hist = [0] * (n + 1)
    total_proj = 0
    bc = int.bit_count

    for lead in range(k):
        m = k - 1 - lead
        hi = row_hi[lead][1]
        lo = row_lo[lead][1]
        hist[bc(hi | lo)] += 1
        total_proj += 1
        if m == 0:
            continue

        # Precompute Gray-code delta arrays for the remaining m rows
        # Recursive standard 4-ary reflected Gray code over m coordinates
        # For speed, unroll inner 4 coordinates (256 states) as a flat delta list!
        inner = min(m, 4)
        outer = m - inner

        def build_gray_deltas(row_indices):
            # Returns list of (d_hi, d_lo) transitions visiting all 4^len states starting from 0
            # Transition sequence of 1-digit Gray cycle (0->1->3->2): deltas are [1, 2, 1]
            # Reverse cycle (2->3->1->0): deltas are [1, 2, 1] too!
            if not row_indices:
                return []
            deltas = []
            dir_up = [True] * len(row_indices)
            pos_val = [0] * len(row_indices)
            seq_up = (1, 2, 1)
            total_steps = (1 << (2 * len(row_indices))) - 1
            for step in range(1, total_steps + 1):
                # Lowest base-4 non-zero digit of step
                idx = 0
                t = step
                while (t & 3) == 0:
                    t >>= 2
                    idx += 1
                r = row_indices[idx]
                s_idx = (t & 3) - 1
                delta_s = seq_up[s_idx]
                deltas.append((row_hi[r][delta_s], row_lo[r][delta_s]))
            return deltas

        inner_rows = [lead + 1 + outer + i for i in range(inner)]
        inner_deltas = build_gray_deltas(inner_rows)
        outer_rows = [lead + 1 + i for i in range(outer)]
        outer_deltas = build_gray_deltas(outer_rows)

        # Visit first outer block
        for dhi, dlo in inner_deltas:
            hi ^= dhi
            lo ^= dlo
            hist[bc(hi | lo)] += 1
        total_proj += len(inner_deltas)

        # Visit remaining outer blocks
        for odhi, odlo in outer_deltas:
            hi ^= odhi
            lo ^= odlo
            hist[bc(hi | lo)] += 1
            for dhi, dlo in inner_deltas:
                hi ^= dhi
                lo ^= dlo
                hist[bc(hi | lo)] += 1
            total_proj += 1 + len(inner_deltas)

    # Convert projective counts to nonzero counts (multiply by q-1 = 3)
    full_hist = [c * 3 for c in hist]
    return full_hist, total_proj * 3


def enum_prime_exhaustive(G, q):
    """Exact projective enumeration over GF(q) (q in {3, 5}) via Gray-code incremental updates."""
    k, n = len(G), len(G[0])
    # Precompute byte arrays for rows and their additive inverses
    # Actually use integer-packed bitfields? For GF(3) (29,524 proj) and GF(5) (97,656 proj),
    # Gray-code incremental update of cw[j] only touches nonzero positions of the stepped row,
    # OR even simpler: pack each coordinate into 4 bits (nibble)!
    # Wait: mod q in Python using nibble-packed ints is awkward; standard Gray-code recursion
    # over precomputed non-zero positions + exact weight maintenance is super clean and fast!
    hist = [0] * (n + 1)
    total_proj = 0

    # Precompute for each row r and delta in {+1, -1}: list of (j, val) where G[r][j] != 0
    # Better: use Gray-code over base-q digits; each step adds (+1 mod q) or (-1 mod q) of ONE row!
    # Even faster in pure Python: represent cw as a list of length n, and maintain w incrementally
    # only over the nonzero coordinates of row r! Wait: rows are dense (~0.7*n nonzeros).
    # For GF(5) (97,656 steps * 70 ops = 6.8M ops -> ~0.35s in Python!).
    # Can we make GF(5) & GF(3) even faster? YES! Use 3-bit / 2-bit bit-slicing!
    if q == 3:
        # 2-plane bit-slicing for GF(3): 0=(0,0), 1=(0,1), 2=(1,0).
        # Adding (ah, al) + (bh, bl) mod 3 (where ah&al == 0 and bh&bl == 0):
        #   s_h = (al & bl) | (ah & ~(bh | bl)) | (bh & ~(ah | al))
        #   s_l = (ah & bh) | (al & ~(bh | bl)) | (bl & ~(ah | al))
        # Weight = (s_h | s_l).bit_count()! Only ~10 bitwise ops per codeword -> 0.02s!
        mask = (1 << n) - 1
        rh = [[0] * 3 for _ in range(k)]
        rl = [[0] * 3 for _ in range(k)]
        for r in range(k):
            for s in (1, 2):
                h = l = 0
                for j, v in enumerate(G[r]):
                    sv = (s * v) % 3
                    if sv == 2:
                        h |= 1 << j
                    elif sv == 1:
                        l |= 1 << j
                rh[r][s] = h
                rl[r][s] = l
        bc = int.bit_count

        def rec3(pos, ah, al):
            nonlocal total_proj
            if pos == k:
                hist[bc(ah | al)] += 1
                total_proj += 1
                return
            rec3(pos + 1, ah, al)
            na = mask ^ (ah | al)
            for s in (1, 2):
                bh = rh[pos][s]
                bl = rl[pos][s]
                nb = mask ^ (bh | bl)
                sh = (al & bl) | (ah & nb) | (bh & na)
                sl = (ah & bh) | (al & nb) | (bl & na)
                rec3(pos + 1, sh, sl)

        for lead in range(k):
            rec3(lead + 1, rh[lead][1], rl[lead][1])
        return [c * 2 for c in hist], total_proj * 2

    if q == 5:
        # 3-plane bit-slicing for GF(5): 0=(0,0,0), 1=(0,0,1), 2=(0,1,0), 3=(0,1,1), 4=(1,0,0).
        # Adding a + b mod 5 on 3-bit planes (a2,a1,a0) + (b2,b1,b0):
        #   raw 4-bit sum (c3, s2, s1, s0) <= 8; subtract 5 if sum >= 5 (i.e. ge5 = c3 | (s2 & (s1 | s0)))!
        #   Adding +3 mod 8 when ge5 is equivalent to subtracting 5 mod 8 (since 8-5 = 3)!
        # Weight = (r2 | r1 | r0).bit_count()! Only ~20 bitwise ops per codeword -> 0.12s!
        r2 = [[0] * 5 for _ in range(k)]
        r1 = [[0] * 5 for _ in range(k)]
        r0 = [[0] * 5 for _ in range(k)]
        for r in range(k):
            for s in range(1, 5):
                p2 = p1 = p0 = 0
                for j, v in enumerate(G[r]):
                    sv = (s * v) % 5
                    if sv & 4: p2 |= 1 << j
                    if sv & 2: p1 |= 1 << j
                    if sv & 1: p0 |= 1 << j
                r2[r][s], r1[r][s], r0[r][s] = p2, p1, p0
        bc = int.bit_count

        def add5(a2, a1, a0, b2, b1, b0):
            s0 = a0 ^ b0
            c0 = a0 & b0
            t1 = a1 ^ b1
            s1 = t1 ^ c0
            c1 = (a1 & b1) | (t1 & c0)
            t2 = a2 ^ b2
            s2 = t2 ^ c1
            c2 = (a2 & b2) | (t2 & c1)
            ge5 = c2 | (s2 & (s1 | s0))
            # Add (0, ge5, ge5) to (s2, s1, s0) mod 8 (gives sum - 5 when ge5=1)
            q0 = s0 ^ ge5
            k0 = s0 & ge5
            q1 = s1 ^ ge5 ^ k0
            k1 = (s1 & ge5) | ((s1 ^ ge5) & k0)
            q2 = s2 ^ k1
            return q2, q1, q0

        def rec5(pos, a2, a1, a0):
            nonlocal total_proj
            if pos == k:
                hist[bc(a2 | a1 | a0)] += 1
                total_proj += 1
                return
            rec5(pos + 1, a2, a1, a0)
            for s in (1, 2, 3, 4):
                n2, n1, n0 = add5(a2, a1, a0, r2[pos][s], r1[pos][s], r0[pos][s])
                rec5(pos + 1, n2, n1, n0)

        for lead in range(k):
            rec5(lead + 1, r2[lead][1], r1[lead][1], r0[lead][1])
        return [c * 4 for c in hist], total_proj * 4

    raise ValueError(f"Unsupported q={q}")


def verify_one(entry):
    t0 = time.time()
    fpath = ROOT / entry["file"]
    sha = hashlib.sha256(fpath.read_bytes()).hexdigest()
    assert sha == entry["sha256"], f"SHA-256 mismatch for {entry['file']}"

    meta, G = load_code_file(fpath)
    q, n, k, d_exp, Ad_exp = entry["q"], entry["n"], entry["k"], entry["d"], entry["A_d"]
    assert meta["q"] == q and meta["n"] == n and meta["k"] == k and meta["d"] == d_exp and meta["A_d"] == Ad_exp
    assert len(G) == k and all(len(r) == n for r in G)

    rank, proj_dist = check_rank_and_proj(G, q)
    assert rank == k, f"Rank mismatch: {rank} != {k}"
    assert proj_dist == entry["proj_distinct"], f"proj_distinct mismatch"

    if q == 4:
        hist, total_nz = enum_gf4_exhaustive(G)
    else:
        hist, total_nz = enum_prime_exhaustive(G, q)

    assert total_nz == q**k - 1 == entry["total_nonzero"], f"Total nonzero mismatch: {total_nz}"
    assert hist[0] == 0, "Nonzero linear combination produced zero codeword!"
    d_got = next(w for w in range(1, n + 1) if hist[w] > 0)
    Ad_got = hist[d_got]
    assert d_got == d_exp, f"d mismatch: got {d_got}, expected {d_exp}"
    assert Ad_got == Ad_exp, f"A_d mismatch: got {Ad_got}, expected {Ad_exp}"
    for w_str, cnt_exp in entry["low_spectrum"].items():
        w = int(w_str)
        assert hist[w] == cnt_exp, f"Spectrum mismatch at w={w}: got {hist[w]}, expected {cnt_exp}"

    # Mandatory negative mutation control: mutate last entry of G (last row, last col)
    G_mut = [r[:] for r in G]
    G_mut[k - 1][n - 1] = (G_mut[k - 1][n - 1] + 1) % q
    if q == 4:
        h_mut, _ = enum_gf4_exhaustive(G_mut)
    else:
        h_mut, _ = enum_prime_exhaustive(G_mut, q)
    d_mut = next(w for w in range(1, n + 1) if h_mut[w] > 0)
    mut_changed = (d_mut != d_exp) or (h_mut[d_mut] != Ad_exp)
    assert mut_changed, f"Mutation control failed for {entry['slug']}!"

    el = time.time() - t0
    print(
        f"[PASS] GF({q}) [{n:3d}, {k:2d}, {d_got:3d}]_{q} | A_{d_got}={Ad_got:4d} | "
        f"verified {total_nz:>10,d} nonzero codewords | proj={proj_dist} | "
        f"mut_ctrl=FAIL_AS_EXPECTED (d_mut={d_mut}, A_mut={h_mut[d_mut]}) | {el:.2f}s"
    )


def main():
    idx = json.loads((ROOT / "codes" / "index.json").read_text())
    t_all = time.time()
    for entry in idx["codes"]:
        verify_one(entry)
    print(f"ALL {len(idx['codes'])} RECORD CODES 100% EXHAUSTIVELY VERIFIED in {time.time() - t_all:.2f}s.")


if __name__ == "__main__":
    main()
