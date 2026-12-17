# Two Degree-7 Witness Reductions for FAEST v3

## Overview

FAEST v3 (`faest-spec-v3.0.pdf`) proves AES encryption at degree $`d_{\mathrm{zk}} = 7`$ while keeping the key schedule linear at degree 1 and committing both AES blocks independently when $`\beta = 2`$. Two algebraic redundancies inside that degree-7 circuit shrink Level-3 and Level-5 witnesses without changing key generation, keys, proof degree, VOLE masks, grinding, or security assumptions:

1. **Rank-11 AES-256 odd-strand key-schedule collapse (`L_ke`: $`672 \to 352`$ bits, $`-40\text{ B/rep}`$).** Because AES-256 has stride $`N_k = 8`$, its even and odd round keys decouple into disjoint four-word strands, and odd round keys enter `ZK.EncCstrnts` only additively at degree 7. The even strand spans an 11-word basis. Using the period-4 identity $`M^4 = I`$ on the odd-strand prefix-XOR matrix recovers $`k_1`$ at degree 7 and replaces the 104 degree-2 key-schedule checks with three periodicity identities (12 degree-7 byte constraints).
2. **Differential `state_2` sharing for $`\beta = 2`$ ($`-96`$ bits, $`-12\text{ B/rep}`$).** For `FAEST-192` and `FAEST-256`, the two plaintext blocks satisfy $`\mathrm{in}_1 = \mathrm{in}_0 \oplus e_0`$, differing only in byte 0. Through round 1 `MixColumns` and round 2 `SubBytes` + `ShiftRows`, 12 of 16 bytes of Block 1's committed `state_2` equal Block 0's bit for bit. Committing only the four differing bytes `{0, 13, 10, 7}` replaces Block 1's 16 round 1–2 constraints with four differential equations that cancel $`k_1`$.

Both reductions match structural limits of the degree-1 even-key and single-byte-difference setting. Stacked on `FAEST-256`, they match `FAEST-EM-256` in both witness length and constraint count without leaving standard AES-256, trimming `FAEST-256f` signatures by 1,716 B (`-8.23%`; Table 1).

---

## 1. Rank-11 AES-256 Odd-Strand Key-Schedule Collapse

### 1.1 Why Only AES-256 Splits at Degree 7

Let $`W[0], \dots, W[4(R+1)-1]`$ denote the expanded FIPS-197 `[NIST23]` key words, generated $`\mathbb{F}_2`$-affinely (linearly up to `Rcon`) from the $`N_k`$ original key words and the $`S_{\mathrm{ke}}/4`$ nonlinear witness words (where $`S_{\mathrm{ke}} \in \{40, 32, 52\}`$ bytes for AES-128, AES-192, and AES-256). In `ZK.EncCstrnts` (Figure 7.17):
- Even round keys $`k_0, k_2, \dots, k_R`$ enter bit-level inputs of `ZK.SBoxEval` (lines 1 and 23) or `ZK.InverseSBoxEval` (line 11). Keeping proof degree at 7 forces every even round key to stay degree 1.
- Odd round keys $`k_1, k_3, \dots, k_{R-1}`$ enter only at line 7 (`ZK.AddRoundKeyBytes`), added to the degree-7 forward state before subtracting the degree-7 backward state. Any degree $`\le 7`$ representation of $`k_{2r+1}`$ preserves $`d_{\mathrm{zk}} = 7`$ with zero extra VOLE masks.

Let $`E_{N_k}`$ be the linear map over 32-bit word coordinates from the standard key-schedule basis ($`N_k + S_{\mathrm{ke}}/4`$ words) onto the even round-key words:
- **AES-128** ($`N_k = 4, R = 10`$): 14 basis words, $`\mathrm{rank}(E_4) = 14/14`$ (448 bits, nullity 0).
- **AES-192** ($`N_k = 6, R = 12`$): 14 basis words, $`\mathrm{rank}(E_6) = 14/14`$ (448 bits, nullity 0).
- **AES-256** ($`N_k = 8, R = 14`$): 21 basis words, $`\mathrm{rank}(E_8) = 11/21`$ (352 bits, nullity 10).

For AES-128 and AES-192, stride 4 and stride 6 mix every nonlinear word into at least one even round key, so no key-schedule witness word can be dropped under a degree-1 even-key model. For AES-256, stride 8 splits the 60 words into two independent four-word strands:
- **Even strand** ($`k_{2t} = W[8t..8t+3]`$, $`t = 0, \dots, 7`$): spanned linearly by the 11 words $`W[0..3]`$ and $`W[8], W[16], W[24], W[32], W[40], W[48], W[56]`$.
- **Odd strand** ($`k_{2r+1} = W[8r+4..8r+7]`$, $`r = 0, \dots, 6`$): spanned linearly by $`W[4..7]`$ and the six odd-strand nonlinear witness words $`W[12], W[20], W[28], W[36], W[44], W[52]`$ (each formed as $`W[8r+4] = W[8r-4] \oplus \mathrm{SubWord}(W[8r+3])`$).

Omitting all 10 odd-strand basis words reaches the degree-1 even-key floor $`L_{\mathrm{ke}} = 352`$ bits ($`-40\text{ B/rep}`$).

### 1.2 Period-4 Odd-Strand Inversion and Three Periodicity Checks

Given the 11 committed even-strand words, the even round keys $`k_0, k_2, \dots, k_{14}`$ follow by linear XOR at degree 1. From them, define two sequences of degree-7 words:

```math
Y_t := \mathrm{RotWord}^{-1}\bigl(\mathrm{InvSubWord}(W[8t] \oplus W[8t-8] \oplus \mathrm{Rcon}[t-1])\bigr) \quad (t = 1, \dots, 7),
```

```math
S_r := \mathrm{SubWord}(W[8r+3]) \quad (r = 1, \dots, 6).
```

In any valid FIPS-197 AES-256 expansion, $`Y_t = W[8t-1]`$ is the fourth word of odd round key $`k_{2t-1}`$. Treating each odd round key as a column vector $`v_r = (W[8r+4], W[8r+5], W[8r+6], W[8r+7])^\top \in (\mathbb{F}_2^{32})^4`$, the prefix-XOR recurrence satisfies

```math
v_r = M v_{r-1} \oplus \mathbf{1} \cdot S_r, \qquad
M = \begin{pmatrix} 1 & 0 & 0 & 0 \\ 1 & 1 & 0 & 0 \\ 1 & 1 & 1 & 0 \\ 1 & 1 & 1 & 1 \end{pmatrix}, \qquad
\mathbf{1} = \begin{pmatrix} 1 \\ 1 \\ 1 \\ 1 \end{pmatrix}.
```

Over $`\mathbb{F}_2`$, $`M`$ satisfies two exact identities (with 0-indexed coordinates):

```math
M^4 = I, \qquad
(M^k \mathbf{1})_3 = \begin{cases} 1 & \text{if } 4 \mid k, \\ 0 & \text{otherwise.} \end{cases}
```

Unrolling $`v_r = M^r v_0 \oplus \sum_{j=1}^{r} (M^{r-j}\mathbf{1}) S_j`$ and reading coordinate 3 (word $`W[8r+7] = Y_{r+1}`$) cancels every $`S_j`$ except $`j \equiv r \pmod 4`$.

For $`r \in \{0, 1, 2, 3\}`$, setting $`u_0 = Y_1`$ and $`u_r = Y_{r+1} \oplus S_r`$ ($`r = 1, 2, 3`$) yields $`A v_0 = u`$, where the rows of $`A`$ are row 3 of $`I, M, M^2, M^3`$:

```math
A = \begin{pmatrix} 0 & 0 & 0 & 1 \\ 1 & 1 & 1 & 1 \\ 0 & 1 & 0 & 1 \\ 0 & 0 & 1 & 1 \end{pmatrix}, \qquad
A^{-1} = \begin{pmatrix} 1 & 1 & 1 & 1 \\ 1 & 0 & 1 & 0 \\ 1 & 0 & 0 & 1 \\ 1 & 0 & 0 & 0 \end{pmatrix}.
```

Thus $`k_1 = v_0`$ recovers at exact degree 7 in 8 wordwise XORs (3 to form $`u_1, u_2, u_3`$ and 5 to apply $`A^{-1}`$):

```math
W[7] = u_0, \qquad W[6] = u_0 \oplus u_3, \qquad W[5] = u_0 \oplus u_2, \qquad W[4] = u_0 \oplus u_1 \oplus u_2 \oplus u_3.
```

For $`r \in \{4, 5, 6\}`$, subtracting $`(v_{r-4})_3 = Y_{r-3}`$ cancels $`(M^r v_0)_3 = (M^{r-4} v_0)_3`$ and every $`S_j`$ for $`j \le r-4`$ via $`M^4 = I`$, while $`(M^{r-j}\mathbf{1})_3 = 0`$ for $`r-3 \le j \le r-1`$, leaving three periodicity checks:

```math
Y_5 \oplus Y_1 \oplus S_4 = 0, \qquad Y_6 \oplus Y_2 \oplus S_5 = 0, \qquad Y_7 \oplus Y_3 \oplus S_6 = 0.
```

### 1.3 Specification Diffs (`faest-spec-v3.0.pdf`, Sections 7.6–7.8)

The changes touch only non-EM AES-256 ($`\lambda = 256, R = 14, N_{\mathrm{st}} = 4, \beta = 2`$):

1. **Parameters (Table 3.3):** $`L_{\mathrm{ke}} = 352`$, with 12 degree-7 key-schedule checks ($`\ell = 1,888`$ and $`C = 2,125`$ unstacked). In `faest-ref`, setting `Ske = 28` records the 28 nonlinear witness bytes and keeps `faest_is_em(params)` false, replacing the legacy formulas $`L_{\mathrm{ke}} = \lambda + 8 S_{\mathrm{ke}}`$ and $`2 S_{\mathrm{ke}}`$.
2. **`FAEST.ExtendWitness` (Figure 7.13, lines 8–13 for AES-256):**
   ```text
   w <- k_bar[0..3]
   for t in 1..7 do
       w <- w || k_bar[8*t]
   ```
3. **`FAEST.KeyExpCstrnts_256` (replaces Figures 7.14–7.16 for AES-256):**
   Input: bit commitments $`\langle w[0..352) \rangle`$ parsed as $`W[0..3]`$ (words `0..3`) and $`W[8t]`$ for $`t = 1, \dots, 7`$ (words `4..10`).
   Output: 12 degree-7 byte constraints $`\langle z_0 \rangle_8^7, \dots, \langle z_{11} \rangle_8^7`$, degree-1 even round keys $`\langle k_{2t} \rangle`$ ($`t = 0, \dots, 7`$), and degree-7 odd round keys $`\langle k_{2r+1} \rangle_8^7`$ ($`r = 0, \dots, 6`$).
   ```text
   // 1. Even strand at degree 1 (bit-level)
   <k_0> <- <w[0..128)>
   for t in 1..7 do
       <W[8t]> <- <w[32*(3+t) .. 32*(4+t))>
       for c in 1..3 do
           <W[8t+c]> <- <W[8(t-1)+c]> + <W[8t+c-1]>
       <k_{2t}> <- (<W[8t]>, <W[8t+1]>, <W[8t+2]>, <W[8t+3]>)

   // 2. Compute Y_1..Y_4 and S_1..S_3 at exact degree 7
   for t in 1..4 do
       <in> <- <W[8t]> + <W[8t-8]> + ConstantToVOLE(Rcon[t-1] || 0^24)
       <t_0..3>^7_8 <- ZK.InverseSBoxEval(<in>)
       for j in 0..3 do <Y_t[(j+1) mod 4]>^7_8 <- <t_j>^7_8
   for r in 1..3 do
       <S_r>^7_8 <- ZK.SBoxEval(<W[8r+3]>)

   // 3. Recover k_1 = (W[4], W[5], W[6], W[7]) via A^{-1} at degree 7
   <u_0> <- <Y_1>; <u_1> <- <Y_2> + <S_1>; <u_2> <- <Y_3> + <S_2>; <u_3> <- <Y_4> + <S_3>
   <k_1[12..15]> <- <u_0>
   <k_1[8..11]>  <- <u_0> + <u_3>
   <k_1[4..7]>   <- <u_0> + <u_2>
   <k_1[0..3]>   <- <u_0> + <u_1> + <u_2> + <u_3>

   // 4. Propagate k_3, k_5, ..., k_13 and emit 3 periodicity checks (12 byte constraints)
   for r in 1..6 do
       if r >= 4 then <S_r>^7_8 <- ZK.SBoxEval(<W[8r+3]>)
       <k_{2r+1}[0..3]> <- <k_{2r-1}[0..3]> + <S_r>
       for c in 1..3 do
           <k_{2r+1}[4c..4c+3]> <- <k_{2r-1}[4c..4c+3]> + <k_{2r+1}[4(c-1)..4c-1]>
       if r >= 4 then
           t <- r + 1
           <in> <- <W[8t]> + <W[8t-8]> + ConstantToVOLE(Rcon[t-1] || 0^24)
           <t_0..3>^7_8 <- ZK.InverseSBoxEval(<in>)
           for b in 0..3 do
               <z_{4(r-4)+b}>^7_8 <- <t_{(b+3) mod 4}>^7_8 + <Y_{r-3}[b]>^7_8 + <S_r[b]>^7_8
   ```
4. **`ZK.EncCstrnts` (Figure 7.17, line 7) and `ZK.OWFConstraints` (Figure 7.18, lines 16–17):**
   Odd round keys $`\langle k_{2r+1} \rangle_8^7`$ are added directly bytewise to the degree-7 state, skipping `ZK.AddRoundKeyBytes`'s degree lift. The 12 degree-7 constraints append directly to $`\langle z \rangle_\lambda^7`$ without `DegLift`.

### 1.4 Soundness and Preserved Security Invariants

**Exactness of degree-7 S-box polynomials on all 256 bytes.** In FAEST v3 (Figure 7.7), `ZK.SBoxEval` evaluates $`S(x) = \zeta_8 + \sum_{i=0}^7 \zeta_i \prod_{k \ne i} x^{2^k}`$ (mapping $`0 \mapsto \text{0x63}`$), and `ZK.InverseSBoxEval` evaluates $`S^{-1}(y) = \mathrm{InverseAffine}(y)^{254}`$ (mapping $`\text{0x63} \mapsto 0`$). Hence $`S(S^{-1}(y)) = y`$ and $`S^{-1}(S(x)) = x`$ hold for every byte in $`\mathbb{F}_{2^8}`$ with no zero-input exception.

> **Proposition 1 (Equivalence to FIPS-197 AES-256 key expansion).** An 11-word witness $`(W[0..3], W[8], W[16], \dots, W[56]) \in (\mathbb{F}_2^{32})^{11}`$ satisfies the 12 constraints of `FAEST.KeyExpCstrnts_256` if and only if it is the projection of the unique FIPS-197 expansion of $`K = (W[0..3], v_0)`$, where $`v_0 = A^{-1}(Y_1, Y_2 \oplus S_1, Y_3 \oplus S_2, Y_4 \oplus S_3)^\top`$, and in that case all 15 reconstructed round keys $`(k_0, \dots, k_{14})`$ match `KeyExpansion(K)` identically.

*Proof.* Completeness follows directly from the FIPS-197 recurrences and the identities $`M^4 = I`$ and $`(M^k \mathbf{1})_3 = \mathbf{1}_{4 \mid k}`$. For soundness, define $`K = (W[0..3], v_0)`$ from Step 3 and let $`\tilde{W}[0..59] = \mathrm{KeyExpansion}(K)`$, with $`\tilde{v}_r = \tilde{W}[8r+4..8r+7]`$. We show by induction on $`t = 1, \dots, 7`$ that $`\tilde{W}[8t] = W[8t]`$, hence $`\tilde{k}_{2t} = k_{2t}`$ (by Step 1) and $`\tilde{S}_t = S_t`$ (for $`t \le 6`$), and $`\tilde{v}_{t-1} = v_{t-1}`$ (from Step 3 for $`t = 1`$ and Step 4 for $`t \ge 2`$).

At step $`t \in \{1, \dots, 7\}`$, the induction hypothesis gives $`\tilde{v}_{t-1} = v_{t-1}`$ and $`\tilde{W}[8t-8] = W[8t-8]`$:
- For $`t \in \{1, 2, 3, 4\}`$, Step 3 sets $`A v_0 = (Y_1, Y_2 \oplus S_1, Y_3 \oplus S_2, Y_4 \oplus S_3)^\top`$, so $`(v_{t-1})_3 = (M^{t-1} v_0)_3 \oplus \mathbf{1}_{t \ge 2} S_{t-1} = Y_t`$.
- For $`t \in \{5, 6, 7\}`$, the unrolled recurrence with $`M^4 = I`$ gives $`(v_{t-1})_3 = (v_{t-5})_3 \oplus S_{t-1} = Y_{t-4} \oplus S_{t-1}`$, and the $`(t-4)`$-th periodicity constraint enforces $`Y_t \oplus Y_{t-4} \oplus S_{t-1} = 0`$, so again $`(v_{t-1})_3 = Y_t`$.

In all seven cases, $`\tilde{W}[8t-1] = (\tilde{v}_{t-1})_3 = Y_t = \mathrm{RotWord}^{-1}(\mathrm{InvSubWord}(W[8t] \oplus W[8t-8] \oplus \mathrm{Rcon}[t-1]))`$. Applying `SubWord` $`\circ`$ `RotWord` and XORing with $`\tilde{W}[8t-8] \oplus \mathrm{Rcon}[t-1]`$ gives $`\tilde{W}[8t] = W[8t]`$. By induction, all 60 words match `KeyExpansion(K)`. $`\square`$

**Witness-prefix bijection (`w[0..256)`).** The first $`\lambda = 256`$ witness bits change from $`(W[0..3], W[4..7])`$ to $`(W[0..3], W[8], W[16], W[24], W[32])`$. By Proposition 1 applied through $`t = 4`$, the map $`\Psi(W[0..3], W[4..7]) = (W[0..3], W[8], W[16], W[24], W[32])`$ is an efficiently invertible bijection on $`\{0,1\}^{256}`$ that leaves $`W[0..3]`$ untouched. Key generation (rejecting $`k[0] = k[1] = 1`$), the $`\langle w[0] \rangle \cdot \langle w[1] \rangle = 0`$ check (Figure 7.18, line 5; Section 10.7 "Moving to Unconditional Soundness"), OWF preimage hardness, and uniformity of `w[0..256)` over valid keys are preserved.

---

## 2. Differential `state_2` Sharing for $`\beta = 2`$

### 2.1 Exact 12-Byte Overlap at `state_2` and Diffusion by `state_4`

For `FAEST-192` and `FAEST-256` ($`\beta = 2, N_{\mathrm{st}} = 4`$), `FAEST.ExtendWitness` (Figure 7.13, line 15) and `ZK.OWFConstraints` (Figure 7.18, line 20) set $`\mathrm{in}_1 = \mathrm{in}_0 \oplus e_0`$, flipping only bit 0 of byte 0. Trace the XOR difference between Block 1 and Block 0 through the first two AES rounds under the same round keys $`(k_0, k_1, k_2)`$:
1. After `AddRoundKey`($`k_0`$) and round 1 `SubBytes`, only byte 0 differs, by $`\delta := S(\mathrm{in}_1[0] \oplus k_0[0]) \oplus S(\mathrm{in}_0[0] \oplus k_0[0]) \in \mathbb{F}_{2^8}^\times`$.
2. `ShiftRows` in round 1 fixes byte 0 at `(row 0, col 0)`.
3. `MixColumns` in round 1 acts columnwise, leaving columns 1, 2, 3 unchanged and setting column 0's difference to $`(2\delta, \delta, \delta, 3\delta)`$.
4. `AddRoundKey`($`k_1`$) in round 1 cancels $`k_1`$ in every byte, so columns 1, 2, 3 of the round 2 S-box input agree between Block 0 and Block 1.
5. `SubBytes` in round 2 acts bytewise, preserving zero difference on columns 1, 2, 3.
6. `ShiftRows` in round 2 moves column 0 to diagonal positions `(0,0)=0`, `(1,3)=13`, `(2,2)=10`, `(3,1)=7` in column-major order.

Consequently, **12 of 16 bytes of Block 1's committed `state_2` equal Block 0's `state_2` bit for bit**, and only bytes `{0, 13, 10, 7}` differ. For this single-byte input difference, MDS branch number 5 of `MixColumns` ($`\mathrm{wt}(x) + \mathrm{wt}(\mathrm{MC}(x)) \ge 5`$) forces all four bytes of column 0 to be nonzero. Across arbitrary keys $`k_0`$, any fixed nonzero $`\Delta = \mathrm{in}_1 \oplus \mathrm{in}_0`$ activates at least one column after `ShiftRows`, so at most three columns (12 bytes) can be guaranteed equal at `state_2`. After round 2 `ShiftRows`, the four active bytes lie in all four distinct columns (`0, 3, 2, 1`), so round 2 `MixColumns` activates all 16 bytes before round 3 `SubBytes`. No key-independent shared byte position remains at `state_4` or any later even round (individual keys and inputs can still produce coincidental byte equalities after round 3 `MixColumns`, which cannot be omitted statically).

Omitting these 12 bytes trims 96 witness bits per repetition ($`12\text{ B} \cdot \tau`$: 264 B on `FAEST-256s` and 396 B on `FAEST-256f` unstacked; full sizes in Table 1).

### 2.2 Specification Diffs (`faest-spec-v3.0.pdf`, Sections 7.6 and 7.8)

The changes touch only $`\beta = 2`$ sets (`FAEST-192s/f` and `FAEST-256s/f`):

1. **Parameters (Table 3.3):** $`\ell = L_{\mathrm{ke}} + 2 L_{\mathrm{enc}} - 96`$, and Block 1's round 1–2 constraints drop from 16 to 4 (`-12` encryption constraints). For `FAEST-192`, $`\ell: 1,728 \to 1,632`$ and $`C: 1,985 \to 1,877`$. Stacked with Section 1 on `FAEST-256`, $`\ell`$ and $`C`$ match `FAEST-EM-256` (Table 1; the remaining 928 B / 1,056 B signature gap comes from BAVC leaf-commitment size $`n_{\mathrm{leafcom}} = 3`$ vs. 2 and $`T_{\mathrm{open}}`$).
2. **`FAEST.ExtendWitness` (Figure 7.13, lines 29–30 for $`b = 1, j = 2`$):**
   Instead of appending all 16 bytes of Block 1's round 2 `state`, append only the four differing bytes in column-0 `InvShiftRows` order:
   ```text
   w <- w || state[0] || state[13] || state[10] || state[7]
   ```
3. **`ZK.OWFConstraints` (Figure 7.18, line 19 for $`b = 1`$):**
   Slice Block 1's shortened encryption witness as $`\langle \tilde{w} \rangle := \langle w[L_{\mathrm{ke}} + L_{\mathrm{enc}} .. \ell) \rangle`$ (length $`L_{\mathrm{enc}} - 96`$ bits) rather than ending at $`L_{\mathrm{ke}} + 2 L_{\mathrm{enc}} - 1`$.
4. **`ZK.EncCstrnts` (Figure 7.17, iteration $`r = 0`$ for $`b = 0`$ and $`b = 1`$):**
   - During Block 0 ($`b = 0, r = 0`$), save byte 0 of round 1 `ZK.SBoxEval` ($`\langle f_0 \rangle_8^7`$) and bytes `0..3` (column 0) of round 2 `ZK.InverseSBoxEval` ($`\langle B_0^{(0)} \rangle_8^7, \dots, \langle B_3^{(0)} \rangle_8^7`$), together with the bit offset of Block 0's `state_2`.
   - During Block 1 ($`b = 1, r = 0`$):
     ```text
     // 1. Evaluate 1 forward S-box on byte 0 and form MixColumns differences
     <a_1[0]> <- <in_1[0]> + <k_0[0]>
     <f_1>^7_8 <- ZK.SBoxEval_1byte(<a_1[0]>)
     <delta>^7_8 <- <f_1>^7_8 + <f_0>^7_8
     <d_2>^7_8 <- 0x02 * <delta>^7_8;  <d_3>^7_8 <- <d_2>^7_8 + <delta>^7_8

     // 2. Evaluate 4 inverse S-boxes on the 4 committed bytes (already in InvShiftRows col-0 order)
     <c_0..3> <- <w_b1[0..32)>
     <B_0..3^(1)>^7_8 <- ZK.InverseSBoxEval_4bytes(<c_0..3>)

     // 3. Emit 4 degree-7 differential constraints (k_1 cancels)
     for j in 0..3 with coeff in (d_2, delta, delta, d_3) do
         <z_j>^7_8 <- <B_j^(1)>^7_8 + <B_j^(0)>^7_8 + <coeff>^7_8

     // 4. Splice the 4 committed bytes onto Block 0's state_2 and continue rounds 3..R normally
     <s_tilde> <- <w_b0[0..128)>
     (<s_tilde[0]>, <s_tilde[13]>, <s_tilde[10]>, <s_tilde[7]>) <- (<c_0>, <c_1>, <c_2>, <c_3>)
     <state-bits> <- ZK.AddRoundKey(ZK.BitwiseMixColumns(<s_tilde>), <k_2>)
     ```
   - For $`b = 1`$ and $`r \ge 1`$, Block 1's remaining even states read at bit offset $`128r - 96`$ inside $`w_{b1}`$.

Block 1's $`r = 0`$ pass skips 15 forward S-boxes, three `MixColumns` columns, `AddRoundKeyBytes` for $`k_1`$, `InverseShiftRows`, 12 inverse S-boxes, and 12 degree-7 constraints.

### 2.3 Soundness

> **Proposition 2 (Equivalence to full two-block `ZK.EncCstrnts`).** Given valid round keys $`(k_0, \dots, k_R)`$, a witness consisting of Block 0's encryption states, Block 1's four bytes $`(c_0, c_1, c_2, c_3)`$, and Block 1's states for rounds $`4, 6, \dots, R-2`$ satisfies Block 0's constraints plus the modified Block 1 constraints if and only if the spliced state $`\tilde{s}_2^{(1)}`$ (equal to $`\tilde{s}_2^{(0)}`$ on $`\{0..15\} \setminus \{0, 13, 10, 7\}`$ and $`(c_0, c_1, c_2, c_3)`$ on $`(0, 13, 10, 7)`$) together with the remaining states satisfies unmodified `ZK.EncCstrnts` for both blocks.

*Proof.* Let $`F^{(b)} = \mathrm{MixColumns}(\mathrm{ShiftRows}(\mathrm{SubBytes}(\mathrm{in}_b \oplus k_0))) \oplus k_1`$ be the forward round 2 S-box input and $`B^{(b)} = \mathrm{InvSubBytes}(\mathrm{InvShiftRows}(\tilde{s}_2^{(b)}))`$ the backward evaluation ($`b \in \{0, 1\}`$). Block 0's round 1–2 constraints enforce $`B^{(0)}[j] = F^{(0)}[j]`$ for all $`j \in \{0..15\}`$. Since $`\mathrm{in}_1 \oplus k_0`$ differs from $`\mathrm{in}_0 \oplus k_0`$ only at byte 0, $`F^{(1)}[j] = F^{(0)}[j]`$ for $`j \in \{4..15\}`$ and $`F^{(1)}[0..3] \oplus F^{(0)}[0..3] = (2\delta, \delta, \delta, 3\delta)`$:
- On columns 1, 2, 3 ($`j \in \{4..15\}`$), `InvShiftRows` reads exclusively from the 12 shared indices $`\{0..15\} \setminus \{0, 13, 10, 7\}`$, where $`\tilde{s}_2^{(1)} = \tilde{s}_2^{(0)}`$, giving $`B^{(1)}[j] = B^{(0)}[j] = F^{(0)}[j] = F^{(1)}[j]`$.
- On column 0 ($`j \in \{0..3\}`$), `InvShiftRows` reads $`(0, 13, 10, 7)`$, where the four differential constraints enforce $`B^{(1)}[j] \oplus B^{(0)}[j] = (2\delta, \delta, \delta, 3\delta)_j = F^{(1)}[j] \oplus F^{(0)}[j]`$. Adding $`B^{(0)}[j] = F^{(0)}[j]`$ yields $`B^{(1)}[j] = F^{(1)}[j]`$.

Since `SBox` and `InvSBox` are exact inverses on all 256 bytes, $`\tilde{s}_2^{(1)}`$ equals the exact round 2 `ShiftRows` state of $`\mathrm{AES}_K(\mathrm{in}_1)`$. Rounds $`3..R`$ consume $`\tilde{s}_2^{(1)}`$ identically to unmodified `ZK.EncCstrnts`, and `w[0..lambda)` is untouched. $`\square`$

---

## 3. Signature Sizes and Benchmarks on `faest-ref` `main` (`57ea4e44`)

Measured single-threaded on Apple M2 (`arm64`, Apple clang 21.0.0, Meson `--buildtype=release -Db_lto=false -Dc_args=-mcpu=native -Dcpp_args=-mcpu=native`, selecting the NEON field backend, ARM AES, and `sha3/opt64`). Timings use `CLOCK_THREAD_CPUTIME_ID` at `QOS_CLASS_USER_INTERACTIVE` across alternating forward/reverse interleaved rounds (`8 x 2 = 16` samples for `s` sets; `10 x 3 = 30` samples for `f` sets; 1 warmup per burst; `faest_*_sign_deterministic` and `faest_*_verify`). x86-64 AVX2/VAES/GFNI timings have not been measured here.

In `faest_aes.c.in`, odd `rkeys_tag` slots hold 16 degree-7 byte polynomials (`128` `bf_t` elements) in place with zero extra heap allocation. The rank-11 key-schedule prover uses 9 KiB of scrubbed stack buffers for its degree-7 $`Y`$/$`S`$ arrays (total compiled `aes_constraints_prover` frame is 12,944 B on Apple clang `arm64`).

| Scheme | Variant | `L_ke` | `ell` | `C` | Sig (B) | Byte Delta | Sign Med (IQR) ms | Paired Sign | Verify Med (IQR) ms | Paired Verify |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | :--- | ---: | :--- | ---: |
| `FAEST-192s` | Baseline (`57ea4e44`) | 448 | 1728 | 1985 | 9,410 | 0 | 106.5 (17.8) | 0.0% | 73.2 (0.4) | 0.0% |
| `FAEST-192s` | `beta2-shared-state2` | 448 | 1632 | 1877 | **9,218** | **-192 B (-2.04%)** | 96.6 (16.8) | 0.0% | 72.4 (0.4) | -1.0% |
| `FAEST-192f` | Baseline (`57ea4e44`) | 448 | 1728 | 1985 | 11,738 | 0 | 37.2 (0.5) | 0.0% | 21.6 (0.3) | 0.0% |
| `FAEST-192f` | `beta2-shared-state2` | 448 | 1632 | 1877 | **11,450** | **-288 B (-2.45%)** | 35.5 (0.6) | -4.3% | 20.9 (0.3) | -3.7% |
| `FAEST-256s` | Baseline (`57ea4e44`) | 672 | 2208 | 2537 | 16,626 | 0 | 169.0 (0.4) | 0.0% | 139.1 (1.5) | 0.0% |
| `FAEST-256s` | `aes256-odd-strand` | 352 | 1888 | 2125 | **15,746** | **-880 B (-5.29%)** | 167.9 (1.2) | -0.8% | 137.7 (1.4) | -0.6% |
| `FAEST-256s` | Both stacked | 352 | 1792 | 2017 | **15,482** | **-1,144 B (-6.88%)** | 165.9 (2.7) | -1.4% | 136.6 (3.4) | -1.1% |
| `FAEST-256f` | Baseline (`57ea4e44`) | 672 | 2208 | 2537 | 20,856 | 0 | 64.0 (0.6) | 0.0% | 37.6 (0.3) | 0.0% |
| `FAEST-256f` | `aes256-odd-strand` | 352 | 1888 | 2125 | **19,536** | **-1,320 B (-6.33%)** | 62.4 (0.5) | -2.5% | 36.3 (0.3) | -3.5% |
| `FAEST-256f` | Both stacked | 352 | 1792 | 2017 | **19,140** | **-1,716 B (-8.23%)** | 59.9 (0.5) | -6.4% | 35.0 (0.2) | -7.0% |

*Table 1. Interleaved Apple M2 CPU timings (median, IQR, and median of paired round-median deltas). On `FAEST-192s`, `w_grind = 12` causes geometric per-key signing variance while deterministic verification remains tight. On `s` variants, large BAVC trees dominate runtime; on `f` variants, the shorter witness and eliminated round 1–2 work yield measurable speedups alongside the signature reduction.*

**Verification coverage.** All four Meson option combinations compile with zero warnings and pass `test_extended_tests "~*large_message*"` plus all 12 per-parameter API tests. The Catch2 suite checks single-bit tamper rejection across all 11 AES-256 key-schedule words, key-schedule periodicity isolation from all encryption constraints (`W[56]` violating one identity, `W[48]` two, and `W[40]` all three), and individual isolation of all four differential `state_2` constraints with consistent downstream re-encryption. `python/verify_faest256_keysched.py` independently verifies the rank splits, degree-7 S-box identities, and QuickSilver equations over $`\mathbb{F}_{2^{256}}`$ (using a valid $`\mathbb{F}_{2^8}`$ subfield embedding); the C11 Catch2 suite checks $`\mathbb{F}_{2^{128}}`$, $`\mathbb{F}_{2^{192}}`$, and $`\mathbb{F}_{2^{256}}`$ directly against `faest-ref`'s field constants. `*large_message*` test cases and x86-64 SIMD backends were not run.

---

## 4. Notes and Questions on `faest-spec-v3.0.pdf`

1. **Section 10.1.3 (page 72):** Retains FAEST v2's degree-3 constants $`3/2^\lambda`$ and $`2^\lambda/3`$ instead of $`7/2^\lambda`$ and $`2^\lambda/7`$ for degree 7.
2. **Corollary 10.54 (page 139) and unresolved cross-references:** The `FAEST-EM` QROM bound prints $`10 Q^2 \tau \cdot 2^{-\lambda}`$ rather than $`10 Q^2 d_{\mathrm{zk}} \cdot 2^{-\lambda}`$ (compare Lemma 10.49); because $`\tau > d_{\mathrm{zk}}`$, the printed bound is conservative rather than invalid. Four unresolved `??` references also appear on pages 47, 49, 127, and 139.
3. **Question on Theorem 10.42 Game G9 / G11 ordering (pages 118–119):** Game G9 replaces `d := w + u` with uniform `d` and claims perfect indistinguishability from G8, whereas G6 programmed `H_5` at positions offset by `u[0..\lambda)` (which in G8 equals `d[0..\lambda) \oplus w[0..\lambda)`), and the `H_5` programmed-query abort is introduced later in G11. Clarifying whether an explicit bad-event bound (or an earlier preimage/hiding hop on `w[0..\lambda)`) is intended before G9 would help confirm the proof step; any such fix for upstream FAEST should carry over directly under the bijective `(W[0..3], W[8], W[16], W[24], W[32])` prefix.

---

## References

- `[BBB+26]` C. Baum, W. Beullens, L. Braun, C. Delpech de Saint Guilhem, M. Klooß, C. Majenz, S. Mukherjee, E. Orsini, S. Ramacher, C. Rechberger, L. Roy, and P. Scholl. *FAEST v3: Algorithm Specifications (Version 3.0)*. NIST Round 3 Submission, September 1, 2026. https://faest.info/faest-spec-v3.0.pdf.
- `[NIST23]` National Institute of Standards and Technology. *Advanced Encryption Standard (AES)*. FIPS PUB 197-upd1, May 9, 2023.
