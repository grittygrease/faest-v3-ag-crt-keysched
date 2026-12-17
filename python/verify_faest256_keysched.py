#!/usr/bin/env python3
"""
Standalone verifier for two orthogonal degree-7 witness reductions for FAEST v3:
  (A) Rank-11 AES-256 odd-strand key-schedule collapse (L_ke: 672 -> 352 bits, 12 byte checks).
  (B) Differential state_2 sharing for beta=2 sets (FAEST-192s/f and FAEST-256s/f, -96 bits).

Verifies (pure Python 3 stdlib):
  1. Exact F_2 rank of even-round-key projections for AES-128 (14/14), AES-192 (14/14),
     and AES-256 (11/21, nullity 10 on the odd strand), matrix identities M^4 = I,
     (M^k * 1)_3 = delta_{k,0}, A * A^{-1} = I, and 500/500 inverse witness-prefix
     bijections Psi^{-1} on {0,1}^256 leaving W[0..3] untouched.
  2. Exact 256/256 agreement of degree-7 Galois-conjugate S-box and InvS-box polynomials
     with FIPS-197 (including 0 <-> 0x63), and end-to-end QuickSilver degree-7 prover/verifier
     over FAEST's exact GF(2^256) (X^256 + X^10 + X^5 + X^2 + 1) for the 11-word AES-256
     key schedule: all 60/60 round-key words exact, 12/12 periodicity constraints zero,
     single-bit witness flip rejection across all 11 committed words, and MAC tampers.
  3. Round-by-round beta=2 differential overlap (100/100 random keys/inputs) and end-to-end
     QuickSilver degree-7 prover/verifier for the 4 differential Block-1 state_2 equations
     (canceling RK[1]), single-bit tamper rejection across the 4 committed Block-1 bytes and
     4 corresponding Block-0 bytes, plus 12/12 shared-byte splice and tamper checks.
  4. Exact FAEST v3 signature byte formula across all 12 parameter sets:
     FAEST-192s -192 B (9,218 B), FAEST-192f -288 B (11,450 B),
     FAEST-256s -1,144 B (15,482 B), FAEST-256f -1,716 B (19,140 B).
"""
import random
import time


def require(cond: bool, msg: str = "verification check failed") -> None:
    if not cond:
        raise RuntimeError(msg)


# ---------------------------------------------------------------------------
# 1. Exact GF(2^8) (0x11b) and FIPS-197 AES-256 key expansion
# ---------------------------------------------------------------------------

def gf8_mul(a: int, b: int) -> int:
    r = 0
    for _ in range(8):
        if b & 1:
            r ^= a
        hi = a & 0x80
        a = (a << 1) & 0xFF
        if hi:
            a ^= 0x1B
        b >>= 1
    return r


def gf8_pow(a: int, e: int) -> int:
    r = 1
    while e:
        if e & 1:
            r = gf8_mul(r, a)
        a = gf8_mul(a, a)
        e >>= 1
    return r


def gf8_inv(a: int) -> int:
    return 0 if a == 0 else gf8_pow(a, 254)


def aes_affine(b: int) -> int:
    res = 0x63
    for i in range(8):
        bit = (
            ((b >> i) & 1)
            ^ ((b >> ((i + 4) % 8)) & 1)
            ^ ((b >> ((i + 5) % 8)) & 1)
            ^ ((b >> ((i + 6) % 8)) & 1)
            ^ ((b >> ((i + 7) % 8)) & 1)
        )
        res ^= (bit << i)
    return res


SBOX = [aes_affine(gf8_inv(x)) for x in range(256)]
INV_SBOX = [0] * 256
for _x, _y in enumerate(SBOX):
    INV_SBOX[_y] = _x

RCON = [0x01, 0x02, 0x04, 0x08, 0x10, 0x20, 0x40, 0x80, 0x1B, 0x36]


def aes256_key_expansion_fips(key_bytes: bytes):
    require(len(key_bytes) == 32, f"Expected 32-byte AES-256 key, got {len(key_bytes)}")
    W = [list(key_bytes[4 * i : 4 * i + 4]) for i in range(8)]
    for j in range(8, 60):
        temp = list(W[j - 1])
        if j % 8 == 0:
            temp = [SBOX[temp[(r + 1) % 4]] for r in range(4)]
            temp[0] ^= RCON[j // 8 - 1]
        elif j % 8 == 4:
            temp = [SBOX[b] for b in temp]
        W.append([W[j - 8][r] ^ temp[r] for r in range(4)])
    return W


# ---------------------------------------------------------------------------
# 2. Exact F_2 rank of even-RK projections for AES-128 / AES-192 / AES-256
# ---------------------------------------------------------------------------

def gf2_rank(rows, ncols):
    work = list(rows)
    rank = 0
    for c in range(ncols):
        piv = next((r for r in range(rank, len(work)) if (work[r] >> c) & 1), -1)
        if piv == -1:
            continue
        work[rank], work[piv] = work[piv], work[rank]
        for r in range(len(work)):
            if r != rank and ((work[r] >> c) & 1):
                work[r] ^= work[rank]
        rank += 1
    return rank


def verify_even_rk_rank_dichotomy():
    print("[1/4] Checking F_2 even-RK rank splits, M^4 = I, and Psi bijection...")
    expected = {("AES-128", 4, 10): (14, 14), ("AES-192", 6, 12): (14, 14), ("AES-256", 8, 14): (11, 21)}
    for (name, nk, R), (exp_rank, exp_nbasis) in expected.items():
        nwords = 4 * (R + 1)
        basis = list(range(nk))
        masks = [1 << i for i in range(nk)]
        for j in range(nk, nwords):
            if (j % nk == 0) or (nk > 6 and j % nk == 4):
                idx = len(basis)
                basis.append(j)
                masks.append(1 << idx)
            else:
                masks.append(masks[j - nk] ^ masks[j - 1])
        even_rows = [masks[4 * r + c] for r in range(0, R + 1, 2) for c in range(4)]
        rk = gf2_rank(even_rows, len(basis))
        require(len(basis) == exp_nbasis and rk == exp_rank, f"{name}: rank={rk}/{len(basis)} != {exp_rank}/{exp_nbasis}")
        print(f"  {name}: rank(even RKs) = {rk}/{len(basis)} (nullity = {len(basis) - rk})")

    # Verify odd-strand prefix-XOR matrix M over F_2: M^4 = I, (M^k * 1)_3 = delta_{k,0}, A * A^{-1} = I.
    def mat_mul(X, Y):
        return [[sum(X[i][k] & Y[k][j] for k in range(4)) & 1 for j in range(4)] for i in range(4)]

    M = [[1, 0, 0, 0], [1, 1, 0, 0], [1, 1, 1, 0], [1, 1, 1, 1]]
    I4 = [[1 if i == j else 0 for j in range(4)] for i in range(4)]
    Mk = I4
    A = []
    for k in range(4):
        A.append(Mk[3][:])
        vec_last = sum(Mk[3][j] for j in range(4)) & 1
        require(vec_last == (1 if k == 0 else 0), f"(M^{k} * 1)_3 mismatch: {vec_last}")
        Mk = mat_mul(Mk, M)
    require(Mk == I4, "M^4 != I over F_2")
    A_inv = [[1, 1, 1, 1], [1, 0, 1, 0], [1, 0, 0, 1], [1, 0, 0, 0]]
    require(mat_mul(A, A_inv) == I4 and mat_mul(A_inv, A) == I4, "A * A^{-1} != I")

    # Verify 500/500 inverse bijections Psi(W[0..7]) = (W[0..3], W[8], W[16], W[24], W[32])
    rng = random.Random(20261217)
    for _ in range(500):
        rand8 = [[rng.randrange(256) for _ in range(4)] for _ in range(8)]
        Wtmp = {i: rand8[i] for i in range(4)}
        for r in range(1, 5):
            Wtmp[8 * r] = rand8[3 + r]
            for c in range(1, 4):
                Wtmp[8 * r + c] = [Wtmp[8 * r - 8 + c][b] ^ Wtmp[8 * r + c - 1][b] for b in range(4)]
        Y = []
        for t in range(1, 5):
            inp = [Wtmp[8 * t][b] ^ Wtmp[8 * (t - 1)][b] ^ (RCON[t - 1] if b == 0 else 0) for b in range(4)]
            inv = [INV_SBOX[x] for x in inp]
            Y.append([inv[(b - 1) % 4] for b in range(4)])
        S = [[SBOX[x] for x in Wtmp[8 * r + 3]] for r in range(1, 4)]
        u0 = Y[0]
        u1 = [Y[1][b] ^ S[0][b] for b in range(4)]
        u2 = [Y[2][b] ^ S[1][b] for b in range(4)]
        u3 = [Y[3][b] ^ S[2][b] for b in range(4)]
        w7 = u0
        w6 = [u0[b] ^ u3[b] for b in range(4)]
        w5 = [u0[b] ^ u2[b] for b in range(4)]
        w4 = [u0[b] ^ u1[b] ^ u2[b] ^ u3[b] for b in range(4)]
        key_rec = bytes(b for w in (rand8[:4] + [w4, w5, w6, w7]) for b in w)
        W_exp = aes256_key_expansion_fips(key_rec)
        got8 = [W_exp[0], W_exp[1], W_exp[2], W_exp[3], W_exp[8], W_exp[16], W_exp[24], W_exp[32]]
        require(got8 == rand8, "Witness-prefix bijection Psi^{-1} failed")
    print("  M^4 = I, (M^k*1)_3 = delta_{k,0}, A*A^{-1} = I, Psi bijection: 500/500 PASS")


# ---------------------------------------------------------------------------
# 3. Exact FAEST GF(2^256) (X^256 + X^10 + X^5 + X^2 + 1) & degree-7 QuickSilver
# ---------------------------------------------------------------------------

MOD256_MASK = (1 << 256) - 1


def _reduce256(prod: int) -> int:
    hi = prod >> 256
    if not hi:
        return prod
    lo = prod & MOD256_MASK
    mid = (hi << 10) ^ (hi << 5) ^ (hi << 2) ^ hi
    hi2 = mid >> 256
    lo ^= (mid & MOD256_MASK)
    if hi2:
        lo ^= (hi2 << 10) ^ (hi2 << 5) ^ (hi2 << 2) ^ hi2
    return lo


def bf256_mul(a: int, b: int) -> int:
    if not a or not b:
        return 0
    a2, a4, a8 = a << 1, a << 2, a << 3
    t3 = a ^ a2
    t5 = a ^ a4
    t6 = a2 ^ a4
    t7 = t3 ^ a4
    tbl = (0, a, a2, t3, a4, t5, t6, t7, a8, a ^ a8, a2 ^ a8, t3 ^ a8, a4 ^ a8, t5 ^ a8, t6 ^ a8, t7 ^ a8)
    res = 0
    shift = 0
    while b:
        nib = b & 15
        if nib:
            res ^= tbl[nib] << shift
        b >>= 4
        shift += 4
    return _reduce256(res)


def make_bf256_byte_tbl(a: int):
    tbl = [0] * 256
    for i in range(1, 256):
        lsb = i & -i
        tbl[i] = tbl[i ^ lsb] ^ (a << (lsb.bit_length() - 1))
    return tbl


def bf256_mul_tbl(tbl, b: int) -> int:
    if not b:
        return 0
    res = 0
    shift = 0
    while b:
        byte = b & 255
        if byte:
            res ^= tbl[byte] << shift
        b >>= 8
        shift += 8
    return _reduce256(res)


def bf256_pow(a: int, e: int) -> int:
    res = 1
    while e:
        if e & 1:
            res = bf256_mul(res, a)
        a = bf256_mul(a, a)
        e >>= 1
    return res


def init_subfield_and_sbox():
    exp = ((1 << 256) - 1) // 255
    alpha, basis = None, None
    for g in range(2, 50):
        h = bf256_pow(g, exp)
        cur = h
        for _ in range(255):
            c2 = bf256_mul(cur, cur)
            c3 = bf256_mul(c2, cur)
            c4 = bf256_mul(c2, c2)
            c8 = bf256_mul(c4, c4)
            if (c8 ^ c4 ^ c3 ^ cur ^ 1) == 0:
                alpha = cur
                basis = [1]
                for _ in range(7):
                    basis.append(bf256_mul(basis[-1], cur))
                break
            cur = bf256_mul(cur, h)
        if alpha is not None:
            break
    require(basis is not None, "Failed to locate GF(2^8) subfield inside GF(2^256)")

    def lift_byte(b: int) -> int:
        acc = 0
        for i in range(8):
            if (b >> i) & 1:
                acc ^= basis[i]
        return acc

    def solve_gf8(A, rhs):
        n = len(rhs)
        M = [row[:] + [rhs[i]] for i, row in enumerate(A)]
        for col in range(n):
            piv = next(r for r in range(col, n) if M[r][col] != 0)
            M[col], M[piv] = M[piv], M[col]
            inv_p = gf8_inv(M[col][col])
            M[col] = [gf8_mul(v, inv_p) for v in M[col]]
            for r in range(n):
                if r != col and M[r][col] != 0:
                    fac = M[r][col]
                    M[r] = [M[r][j] ^ gf8_mul(fac, M[col][j]) for j in range(n + 1)]
        return [M[i][n] for i in range(n)]

    A = [[gf8_pow(1 << k, 1 << i) for i in range(8)] for k in range(8)]
    L_fwd = solve_gf8(A, [aes_affine(1 << k) ^ 0x63 for k in range(8)])

    # Verify degree-7 S-box and InvS-box on all 256 bytes (including 0 <-> 0x63)
    inv_aff = [gf8_inv(INV_SBOX[y]) for y in range(256)]
    c_inv = inv_aff[0]
    for x in range(256):
        conjs = [gf8_pow(x, 1 << j) for j in range(8)]
        val = 0x63
        for i in range(8):
            prod = 1
            for j in range(8):
                if j != i:
                    prod = gf8_mul(prod, conjs[j])
            val ^= gf8_mul(L_fwd[i], prod)
        require(val == SBOX[x], f"Degree-7 S-box mismatch at byte 0x{x:02x}")
        u = inv_aff[x]
        inv_prod = 1
        for j in range(1, 8):
            inv_prod = gf8_mul(inv_prod, gf8_pow(u, 1 << j))
        require(inv_prod == INV_SBOX[x], f"Degree-7 InvS-box mismatch at byte 0x{x:02x}")

    inv_aff_basis = [inv_aff[1 << k] ^ c_inv for k in range(8)]
    basis_conj = [[bf256_pow(basis[k], 1 << j) for k in range(8)] for j in range(8)]
    return basis, basis_conj, lift_byte, [lift_byte(c) for c in L_fwd], lift_byte(0x63), c_inv, inv_aff_basis


def verify_quicksilver_mitm(n_honest=3):
    print("[2/4] Verifying 256/256 deg-7 S-box/InvS-box and rank-11 AES-256 QuickSilver MITM...")
    basis, basis_conj, lift_byte, L_fwd_256, c8_256, c_inv, inv_aff_basis = init_subfield_and_sbox()
    basis_conj_tbl = [[make_bf256_byte_tbl(bk) for bk in row] for row in basis_conj]
    L_fwd_tbl = [make_bf256_byte_tbl(c) for c in L_fwd_256]

    # Cross-check precomputed byte tables against reference bf256_mul
    rng = random.Random(20261210)
    chk_x = rng.getrandbits(256)
    for k in range(8):
        require(bf256_mul_tbl(L_fwd_tbl[k], chk_x) == bf256_mul(L_fwd_256[k], chk_x), f"L_fwd_tbl[{k}] mismatch")
        for j in range(8):
            require(
                bf256_mul_tbl(basis_conj_tbl[j][k], chk_x) == bf256_mul(basis_conj[j][k], chk_x),
                f"basis_conj_tbl[{j}][{k}] mismatch",
            )

    def qs_add(p, q):
        return [a ^ b for a, b in zip(p, q)]

    def qs_mul(p, q):
        out = [0] * (len(p) + len(q) - 1)
        for i, a in enumerate(p):
            if not a:
                continue
            for j, b in enumerate(q):
                if b:
                    out[i + j] ^= bf256_mul(a, b)
        return out

    def qs_eval(p, delta):
        acc = 0
        for c in reversed(p):
            acc = bf256_mul(acc, delta) ^ c
        return acc

    def conjs_p(bits8, tags8):
        out = []
        for j in range(8):
            tj, vj = 0, 0
            row_b = basis_conj[j]
            row_t = basis_conj_tbl[j]
            for k in range(8):
                if tags8[k]:
                    tj ^= bf256_mul_tbl(row_t[k], tags8[k])
                if bits8[k]:
                    vj ^= row_b[k]
            out.append([tj, vj])
        return out

    def conjs_v(q8):
        return [
            sum_xor(bf256_mul_tbl(basis_conj_tbl[j][k], q8[k]) for k in range(8) if q8[k])
            for j in range(8)
        ]

    def sum_xor(it):
        acc = 0
        for v in it:
            acc ^= v
        return acc

    def sbox_p(bits8, tags8):
        cs = conjs_p(bits8, tags8)
        p1 = [qs_mul(cs[2 * i], cs[2 * i + 1]) for i in range(4)]
        f1 = [
            [
                bf256_mul_tbl(L_fwd_tbl[2 * i], cs[2 * i + 1][0]) ^ bf256_mul_tbl(L_fwd_tbl[2 * i + 1], cs[2 * i][0]),
                bf256_mul_tbl(L_fwd_tbl[2 * i], cs[2 * i + 1][1]) ^ bf256_mul_tbl(L_fwd_tbl[2 * i + 1], cs[2 * i][1]),
            ]
            for i in range(4)
        ]
        p2 = [qs_mul(p1[2 * i], p1[2 * i + 1]) for i in range(2)]
        f2 = [qs_add(qs_mul(f1[2 * i], p1[2 * i + 1]), qs_mul(f1[2 * i + 1], p1[2 * i])) for i in range(2)]
        res = qs_add(qs_mul(f2[0], p2[1]), qs_mul(f2[1], p2[0]))
        res[7] ^= c8_256
        return res

    def sbox_v(q8, dp7):
        cs = conjs_v(q8)
        p1 = [bf256_mul(cs[2 * i], cs[2 * i + 1]) for i in range(4)]
        f1 = [
            bf256_mul_tbl(L_fwd_tbl[2 * i], cs[2 * i + 1]) ^ bf256_mul_tbl(L_fwd_tbl[2 * i + 1], cs[2 * i])
            for i in range(4)
        ]
        p2 = [bf256_mul(p1[2 * i], p1[2 * i + 1]) for i in range(2)]
        f2 = [bf256_mul(f1[2 * i], p1[2 * i + 1]) ^ bf256_mul(f1[2 * i + 1], p1[2 * i]) for i in range(2)]
        return bf256_mul(f2[0], p2[1]) ^ bf256_mul(f2[1], p2[0]) ^ bf256_mul(c8_256, dp7)

    def inv_sbox_p(bits8, tags8):
        ub = [(c_inv >> i) & 1 for i in range(8)]
        ut = [0] * 8
        for k in range(8):
            col = inv_aff_basis[k]
            for i in range(8):
                if (col >> i) & 1:
                    ub[i] ^= bits8[k]
                    ut[i] ^= tags8[k]
        cs = conjs_p(ub, ut)
        return qs_mul(qs_mul(qs_mul(cs[1], cs[2]), qs_mul(cs[3], cs[4])), qs_mul(qs_mul(cs[5], cs[6]), cs[7]))

    def inv_sbox_v(q8, delta):
        uq = [delta if ((c_inv >> i) & 1) else 0 for i in range(8)]
        for k in range(8):
            col = inv_aff_basis[k]
            for i in range(8):
                if (col >> i) & 1:
                    uq[i] ^= q8[k]
        cs = conjs_v(uq)
        prod = 1
        for j in range(1, 8):
            prod = bf256_mul(prod, cs[j])
        return prod

    committed_idx = [0, 1, 2, 3, 8, 16, 24, 32, 40, 48, 56]

    def run_proto(wit_words, delta, flip_target=None, mac_tamper=None):
        wb, wt, wq = {}, {}, {}
        for wi, wbytes in wit_words.items():
            bits32 = [(wbytes[b] >> bit) & 1 for b in range(4) for bit in range(8)]
            if flip_target is not None and flip_target[0] == wi:
                bits32[flip_target[1]] ^= 1
            tags32 = [rng.getrandbits(256) for _ in range(32)]
            wb[wi], wt[wi] = bits32, tags32
            wq[wi] = [tags32[i] ^ (delta if bits32[i] else 0) for i in range(32)]
        if mac_tamper is not None and mac_tamper[0] == "wt":
            _, t_wi, t_bit, t_pos = mac_tamper
            wt[t_wi][t_bit] ^= (1 << t_pos)
        elif mac_tamper is not None and mac_tamper[0] == "wq":
            _, t_wi, t_bit, t_pos = mac_tamper
            wq[t_wi][t_bit] ^= (1 << t_pos)

        dp7 = bf256_pow(delta, 7)

        eb = {i: wb[i][:] for i in range(4)}
        et = {i: wt[i][:] for i in range(4)}
        eq = {i: wq[i][:] for i in range(4)}
        for base in range(8, 60, 8):
            eb[base], et[base], eq[base] = wb[base][:], wt[base][:], wq[base][:]
            for c in range(1, 4):
                w = base + c
                eb[w] = [eb[w - 8][i] ^ eb[w - 1][i] for i in range(32)]
                et[w] = [et[w - 8][i] ^ et[w - 1][i] for i in range(32)]
                eq[w] = [eq[w - 8][i] ^ eq[w - 1][i] for i in range(32)]

        # Y[0..6] = RotWord^{-1}(InvSubWord(W[8t] ^ W[8(t-1)] ^ Rcon[t-1])) (t=1..7)
        yp, yq = [], []
        for t in range(1, 8):
            w_cur, w_prev = 8 * t, 8 * t - 8
            cur_p, cur_q = [None] * 4, [None] * 4
            for r in range(4):
                rc = RCON[t - 1] if r == 0 else 0
                xb = [eb[w_cur][8 * r + k] ^ eb[w_prev][8 * r + k] ^ ((rc >> k) & 1) for k in range(8)]
                xt = [et[w_cur][8 * r + k] ^ et[w_prev][8 * r + k] for k in range(8)]
                xq = [eq[w_cur][8 * r + k] ^ eq[w_prev][8 * r + k] ^ (delta if ((rc >> k) & 1) else 0) for k in range(8)]
                cur_p[(r + 1) % 4] = inv_sbox_p(xb, xt)
                cur_q[(r + 1) % 4] = inv_sbox_v(xq, delta)
            yp.append(cur_p)
            yq.append(cur_q)

        # S[0..5] = SubWord(W[8r+3]) (r=1..6)
        sp, sq = [], []
        for r in range(1, 7):
            inp_w = 8 * r + 3
            sp.append([sbox_p(eb[inp_w][8 * b : 8 * b + 8], et[inp_w][8 * b : 8 * b + 8]) for b in range(4)])
            sq.append([sbox_v(eq[inp_w][8 * b : 8 * b + 8], dp7) for b in range(4)])

        # Recover RK[1] = W[4..7] via A^{-1} in 4 XORs at exact degree 7
        op, oq = {}, {}
        u0p, u0q = yp[0], yq[0]
        u1p = [qs_add(yp[1][b], sp[0][b]) for b in range(4)]
        u1q = [yq[1][b] ^ sq[0][b] for b in range(4)]
        u2p = [qs_add(yp[2][b], sp[1][b]) for b in range(4)]
        u2q = [yq[2][b] ^ sq[1][b] for b in range(4)]
        u3p = [qs_add(yp[3][b], sp[2][b]) for b in range(4)]
        u3q = [yq[3][b] ^ sq[2][b] for b in range(4)]

        op[7], oq[7] = u0p, u0q
        op[6] = [qs_add(u0p[b], u3p[b]) for b in range(4)]
        oq[6] = [u0q[b] ^ u3q[b] for b in range(4)]
        op[5] = [qs_add(u0p[b], u2p[b]) for b in range(4)]
        oq[5] = [u0q[b] ^ u2q[b] for b in range(4)]
        op[4] = [qs_add(qs_add(u0p[b], u1p[b]), qs_add(u2p[b], u3p[b])) for b in range(4)]
        oq[4] = [u0q[b] ^ u1q[b] ^ u2q[b] ^ u3q[b] for b in range(4)]

        for t in range(1, 7):
            base = 8 * t + 4
            op[base] = [qs_add(op[base - 8][b], sp[t - 1][b]) for b in range(4)]
            oq[base] = [oq[base - 8][b] ^ sq[t - 1][b] for b in range(4)]
            for c in range(1, 4):
                w = base + c
                op[w] = [qs_add(op[w - 8][b], op[w - 1][b]) for b in range(4)]
                oq[w] = [oq[w - 8][b] ^ oq[w - 1][b] for b in range(4)]

        # Three periodicity checks (12 degree-7 byte constraints): Y[4+idx] ^ Y[idx] ^ S[3+idx] = 0
        all_qs, all_zero = True, True
        constraint_idx = 0
        for idx in range(3):
            for b in range(4):
                cp = qs_add(qs_add(yp[4 + idx][b], yp[idx][b]), sp[3 + idx][b])
                cq = yq[4 + idx][b] ^ yq[idx][b] ^ sq[3 + idx][b]
                if mac_tamper is not None and mac_tamper[0] == "cp" and mac_tamper[1] == constraint_idx:
                    _, _, t_deg, t_pos = mac_tamper
                    cp = list(cp)
                    cp[t_deg] ^= (1 << t_pos)
                if qs_eval(cp, delta) != cq:
                    all_qs = False
                if cp[7] != 0:
                    all_zero = False
                constraint_idx += 1
        return all_qs, all_zero, eb, op

    # Concrete FIPS-197 vector check on key 00..1f for the 11-word recurrence
    vec_key = bytes(range(32))
    W_vec = aes256_key_expansion_fips(vec_key)
    require(bytes(W_vec[7]).hex() == "1c1d1e1f", f"Unexpected FIPS vector W[7]: {bytes(W_vec[7]).hex()}")
    require(bytes(W_vec[13]).hex() == "0244beda", f"Unexpected FIPS vector W[13]: {bytes(W_vec[13]).hex()}")
    qs_ok_v, zero_ok_v, eb_v, op_v = run_proto({wi: W_vec[wi] for wi in committed_idx}, rng.getrandbits(256) or 1)
    require(qs_ok_v and zero_ok_v, "FIPS-197 vector failed rank-11 QuickSilver MITM check")
    for w in range(60):
        if (w // 4) % 2 == 0:
            got = [sum(eb_v[w][8 * b + k] << k for k in range(8)) for b in range(4)]
            require(got == W_vec[w], f"FIPS-197 even word mismatch at W[{w}]")
        else:
            for b in range(4):
                require(op_v[w][b][7] == lift_byte(W_vec[w][b]), f"FIPS-197 odd word mismatch at W[{w}][{b}]")

    for h_idx in range(n_honest):
        key = bytes(rng.randrange(256) for _ in range(32))
        W = aes256_key_expansion_fips(key)
        wit = {wi: W[wi] for wi in committed_idx}
        delta = rng.getrandbits(256) or 1
        qs_ok, zero_ok, eb, op = run_proto(wit, delta)
        require(qs_ok and zero_ok, f"Honest key {h_idx} failed QuickSilver MITM check")
        for w in range(60):
            if (w // 4) % 2 == 0:
                got = [sum(eb[w][8 * b + k] << k for k in range(8)) for b in range(4)]
                require(got == W[w], f"Even round-key mismatch at W[{w}]")
            else:
                for b in range(4):
                    require(op[w][b][7] == lift_byte(W[w][b]), f"Odd round-key mismatch at W[{w}][{b}]")

    # Witness tamper coverage: 1-bit flip in every one of the 11 committed words
    n_wit_tamper = 0
    for wi in committed_idx:
        key = bytes(rng.randrange(256) for _ in range(32))
        W = aes256_key_expansion_fips(key)
        wit = {w_k: W[w_k] for w_k in committed_idx}
        delta = rng.getrandbits(256) or 1
        bit_idx = rng.randrange(32)
        qs_ok, zero_ok, _, _ = run_proto(wit, delta, flip_target=(wi, bit_idx))
        require(qs_ok and not zero_ok, f"Witness flip at W[{wi}] bit {bit_idx} not rejected properly")
        n_wit_tamper += 1
    require(n_wit_tamper == 11, f"Expected 11 witness tamper checks, ran {n_wit_tamper}")

    # QuickSilver MAC/proof tamper tests: wt, wq, and cp[0..6] must fail qs_ok
    mac_key = bytes(rng.randrange(256) for _ in range(32))
    W_mac = aes256_key_expansion_fips(mac_key)
    wit_mac = {w_k: W_mac[w_k] for w_k in committed_idx}
    delta_mac = rng.getrandbits(256) or 1

    for kind in ("wt", "wq"):
        wi = committed_idx[rng.randrange(len(committed_idx))]
        bit_idx = rng.randrange(32)
        pos = rng.randrange(256)
        qs_ok, zero_ok, _, _ = run_proto(wit_mac, delta_mac, mac_tamper=(kind, wi, bit_idx, pos))
        require(not qs_ok and zero_ok, f"{kind} tamper at W[{wi}][{bit_idx}] bit {pos} not rejected")

    for deg in range(7):
        ci = rng.randrange(12)
        bit_pos = rng.randrange(256)
        qs_ok, zero_ok, _, _ = run_proto(wit_mac, delta_mac, mac_tamper=("cp", ci, deg, bit_pos))
        require(not qs_ok and zero_ok, f"cp[{deg}] tamper on constraint {ci} not rejected")

    print(f"  Honest AES-256 keys (60/60 RK words + 12/12 periodicity checks): {n_honest + 1}/{n_honest + 1} PASS")
    print(f"  Single-bit witness flips across all 11 committed words:          {n_wit_tamper}/{n_wit_tamper} REJECTED")
    print("  QuickSilver MAC/proof tampers (wt, wq, cp[0..6]):                9/9 REJECTED")

    # [3/4] Verify beta=2 differential state_2 sharing (round-by-round + QuickSilver deg-7)
    print("[3/4] Verifying beta=2 differential state_2 sharing (12/16 bytes shared, 4 deg-7 checks)...")

    def shift_rows(s):
        out = [0] * 16
        for c in range(4):
            for r in range(4):
                out[4 * c + r] = s[4 * ((c + r) % 4) + r]
        return out

    def mix_columns(s):
        out = [0] * 16
        for c in range(4):
            a0, a1, a2, a3 = s[4 * c : 4 * c + 4]
            out[4 * c + 0] = gf8_mul(2, a0) ^ gf8_mul(3, a1) ^ a2 ^ a3
            out[4 * c + 1] = a0 ^ gf8_mul(2, a1) ^ gf8_mul(3, a2) ^ a3
            out[4 * c + 2] = a0 ^ a1 ^ gf8_mul(2, a2) ^ gf8_mul(3, a3)
            out[4 * c + 3] = gf8_mul(3, a0) ^ a1 ^ a2 ^ gf8_mul(2, a3)
        return out

    for _ in range(100):
        in0 = [rng.randrange(256) for _ in range(16)]
        in1 = in0[:]
        in1[0] ^= 1
        rk0 = [rng.randrange(256) for _ in range(16)]
        rk1 = [rng.randrange(256) for _ in range(16)]
        sb1_0 = [SBOX[a ^ b] for a, b in zip(in0, rk0)]
        sb1_1 = [SBOX[a ^ b] for a, b in zip(in1, rk0)]
        require([i for i in range(16) if sb1_0[i] != sb1_1[i]] == [0], "R1 SubBytes diff != [0]")
        mc1_0 = mix_columns(shift_rows(sb1_0))
        mc1_1 = mix_columns(shift_rows(sb1_1))
        require([i for i in range(16) if mc1_0[i] != mc1_1[i]] == [0, 1, 2, 3], "R1 MixColumns diff != col 0")
        s2_0 = shift_rows([SBOX[a ^ b] for a, b in zip(mc1_0, rk1)])
        s2_1 = shift_rows([SBOX[a ^ b] for a, b in zip(mc1_1, rk1)])
        require([i for i in range(16) if s2_0[i] != s2_1[i]] == [0, 7, 10, 13], "state_2 diff != [0,7,10,13]")
        mc2_0, mc2_1 = mix_columns(s2_0), mix_columns(s2_1)
        require(all(a != b for a, b in zip(mc2_0, mc2_1)), "R2 MixColumns did not diffuse to 16 bytes")

    c2_256 = lift_byte(0x02)
    c2_tbl = make_bf256_byte_tbl(c2_256)
    diff_idx = (0, 13, 10, 7)

    def run_beta2_qs(in0, rk0, rk1, delta, flip_b1_j=None, flip_b0_j=None):
        in1 = in0[:]
        in1[0] ^= 1
        s2_0 = shift_rows([SBOX[a ^ b] for a, b in zip(mix_columns(shift_rows([SBOX[a ^ b] for a, b in zip(in0, rk0)])), rk1)])
        s2_1 = shift_rows([SBOX[a ^ b] for a, b in zip(mix_columns(shift_rows([SBOX[a ^ b] for a, b in zip(in1, rk0)])), rk1)])
        dp7 = bf256_pow(delta, 7)

        def commit_byte(val):
            bits = [(val >> k) & 1 for k in range(8)]
            tags = [rng.getrandbits(256) for _ in range(8)]
            qs = [tags[k] ^ (delta if bits[k] else 0) for k in range(8)]
            return bits, tags, qs

        # Commit RK[0][0], Block 0 state_2 col-0 InvSR bytes {0, 13, 10, 7}, and Block 1's 4 bytes
        rk0_b, rk0_t, rk0_q = commit_byte(rk0[0])
        a0_b = [rk0_b[k] ^ ((in0[0] >> k) & 1) for k in range(8)]
        a0_t = rk0_t[:]
        a0_q = [rk0_q[k] ^ (delta if ((in0[0] >> k) & 1) else 0) for k in range(8)]
        a1_b = [a0_b[k] ^ (1 if k == 0 else 0) for k in range(8)]
        a1_t = a0_t[:]
        a1_q = [a0_q[k] ^ (delta if k == 0 else 0) for k in range(8)]

        del_p = qs_add(sbox_p(a1_b, a1_t), sbox_p(a0_b, a0_t))
        del_q = sbox_v(a1_q, dp7) ^ sbox_v(a0_q, dp7)
        d2_p = [bf256_mul_tbl(c2_tbl, c) for c in del_p]
        d2_q = bf256_mul_tbl(c2_tbl, del_q)
        d3_p = qs_add(d2_p, del_p)
        d3_q = d2_q ^ del_q
        exp_p = (d2_p, del_p, del_p, d3_p)
        exp_q = (d2_q, del_q, del_q, d3_q)

        all_qs, all_zero = True, True
        for j, idx in enumerate(diff_idx):
            v0 = s2_0[idx] ^ (1 if flip_b0_j == j else 0)
            v1 = s2_1[idx] ^ (1 if flip_b1_j == j else 0)
            b0_b, b0_t, b0_q = commit_byte(v0)
            b1_b, b1_t, b1_q = commit_byte(v1)
            cp = qs_add(qs_add(inv_sbox_p(b1_b, b1_t), inv_sbox_p(b0_b, b0_t)), exp_p[j])
            cq = inv_sbox_v(b1_q, delta) ^ inv_sbox_v(b0_q, delta) ^ exp_q[j]
            if qs_eval(cp, delta) != cq:
                all_qs = False
            if cp[7] != 0:
                all_zero = False
        return all_qs, all_zero

    for _ in range(5):
        in0 = [rng.randrange(256) for _ in range(16)]
        rk0 = [rng.randrange(256) for _ in range(16)]
        rk1 = [rng.randrange(256) for _ in range(16)]
        qs_ok, zero_ok = run_beta2_qs(in0, rk0, rk1, rng.getrandbits(256) or 1)
        require(qs_ok and zero_ok, "Honest beta=2 differential check failed")

    for j in range(4):
        in0 = [rng.randrange(256) for _ in range(16)]
        rk0 = [rng.randrange(256) for _ in range(16)]
        rk1 = [rng.randrange(256) for _ in range(16)]
        qs_ok, zero_ok = run_beta2_qs(in0, rk0, rk1, rng.getrandbits(256) or 1, flip_b1_j=j)
        require(qs_ok and not zero_ok, f"Block-1 state_2 flip at diff byte {j} not rejected")
        qs_ok, zero_ok = run_beta2_qs(in0, rk0, rk1, rng.getrandbits(256) or 1, flip_b0_j=j)
        require(qs_ok and not zero_ok, f"Block-0 state_2 flip at diff byte {j} not rejected")

    # Verify splicing the 12 shared Block-0 bytes with the 4 committed Block-1 bytes satisfies
    # all 16 Block-1 Round 1-2 equations and rejects any single-bit flip in the 12 shared bytes.
    def inv_shift_rows(s):
        out = [0] * 16
        for c in range(4):
            for r in range(4):
                out[4 * ((c + r) % 4) + r] = s[4 * c + r]
        return out

    in0 = [rng.randrange(256) for _ in range(16)]
    in1 = in0[:]
    in1[0] ^= 1
    rk0 = [rng.randrange(256) for _ in range(16)]
    rk1 = [rng.randrange(256) for _ in range(16)]
    fwd0 = [a ^ b for a, b in zip(mix_columns(shift_rows([SBOX[a ^ b] for a, b in zip(in0, rk0)])), rk1)]
    fwd1 = [a ^ b for a, b in zip(mix_columns(shift_rows([SBOX[a ^ b] for a, b in zip(in1, rk0)])), rk1)]
    s2_0 = shift_rows([SBOX[x] for x in fwd0])
    s2_1_4 = [shift_rows([SBOX[x] for x in fwd1])[idx] for idx in diff_idx]
    spliced_b1 = s2_0[:]
    for j, idx in enumerate(diff_idx):
        spliced_b1[idx] = s2_1_4[j]
    require([INV_SBOX[x] for x in inv_shift_rows(spliced_b1)] == fwd1, "Spliced Block-1 state_2 mismatch")
    shared_positions = [i for i in range(16) if i not in diff_idx]
    for pos in shared_positions:
        bad_b0 = s2_0[:]
        bad_b0[pos] ^= 1
        require([INV_SBOX[x] for x in inv_shift_rows(bad_b0)] != fwd0, f"Shared byte {pos} flip not caught on Block 0")
        bad_b1 = bad_b0[:]
        for j, idx in enumerate(diff_idx):
            bad_b1[idx] = s2_1_4[j]
        require([INV_SBOX[x] for x in inv_shift_rows(bad_b1)] != fwd1, f"Shared byte {pos} flip not caught on Block 1")

    print("  100/100 round-by-round AES overlap checks (12/16 state_2 shared): PASS")
    print("  QuickSilver deg-7 differential checks (5 honest, 8 flips, 12 shared): PASS / 20 REJECTED")


# ---------------------------------------------------------------------------
# 4. Exact FAEST v3 signature-size formula verification (12/12 sets)
# ---------------------------------------------------------------------------

def faest_v3_sig_size(lam, tau, T_open, ell, n_mult, is_em=False, d_zk=7):
    lam_B = lam // 8
    n_mask = d_zk + 3
    c_mult_B = n_mask * ((n_mult + 7) // 8)
    com_B = (2 if is_em else 3) * lam_B
    decom_B = T_open * lam_B + tau * com_B
    return tau * (ell // 8) + c_mult_B + 4 * lam_B + (d_zk - 1) * lam_B + decom_B + lam_B + 20


def verify_sig_budgets():
    print("[4/4] Checking exact FAEST v3 signature sizes across all 12 parameter sets...")
    sets = [
        # name, lam, tau, T_open, ell, n_mult, spec_sig, d_odd, d_s2
        ("FAEST-128s",    128, 11, 102,  960, 312,  4066,    0,   0),
        ("FAEST-128f",    128, 17, 108,  960, 312,  5170,    0,   0),
        ("FAEST-EM-128s", 128, 11, 103,  640, 312,  3466,    0,   0),
        ("FAEST-EM-128f", 128, 17, 105,  640, 312,  4170,    0,   0),
        ("FAEST-192s",    192, 16, 162, 1728, 504,  9410,    0, -96),
        ("FAEST-192f",    192, 24, 163, 1728, 504, 11738,    0, -96),
        ("FAEST-EM-192s", 192, 16, 162, 1152, 504,  7874,    0,   0),
        ("FAEST-EM-192f", 192, 25, 171, 1152, 504,  9818,    0,   0),
        ("FAEST-256s",    256, 22, 225, 2208, 696, 16626, -320, -96),
        ("FAEST-256f",    256, 33, 229, 2208, 704, 20856, -320, -96),
        ("FAEST-EM-256s", 256, 22, 218, 1792, 696, 14554,    0,   0),
        ("FAEST-EM-256f", 256, 33, 229, 1792, 704, 18084,    0,   0),
    ]
    for name, lam, tau, topen, ell, nmult, spec_sig, d_odd, d_s2 in sets:
        is_em = "-EM-" in name
        calc = faest_v3_sig_size(lam, tau, topen, ell, nmult, is_em=is_em)
        require(calc == spec_sig, f"{name}: {calc} != {spec_sig}")
        if d_odd or d_s2:
            new_sig = faest_v3_sig_size(lam, tau, topen, ell + d_odd + d_s2, nmult, is_em=is_em)
            parts = []
            if d_odd:
                s_odd = faest_v3_sig_size(lam, tau, topen, ell + d_odd, nmult, is_em=is_em)
                parts.append(f"rank-11={s_odd - spec_sig:+d} B")
            if d_s2:
                s_s2 = faest_v3_sig_size(lam, tau, topen, ell + d_s2, nmult, is_em=is_em)
                parts.append(f"state_2={s_s2 - spec_sig:+d} B")
            print(
                f"  {name:10s}: {spec_sig:,d} B -> {new_sig:,d} B "
                f"({new_sig - spec_sig:+d} B, {100.0*(new_sig-spec_sig)/spec_sig:+.2f}% | {', '.join(parts)})"
            )
    print("  12/12 exact single-byte matches against FAEST v3.0 parameter-table constants.")


def main():
    t0 = time.time()
    verify_even_rk_rank_dichotomy()
    verify_quicksilver_mitm()
    verify_sig_budgets()
    print(f"PASS: verify_faest256_keysched.py completed in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
