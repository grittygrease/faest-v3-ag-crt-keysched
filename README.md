# Two Degree-7 Witness Reductions for FAEST v3

Technical note, proofs, standalone verifier, and opt-in `faest-ref` branch for two degree-7 witness reductions on NIST Round 3 FAEST v3 (`faest-spec-v3.0.pdf`). See [`FIELD_NOTE.md`](FIELD_NOTE.md) for full specification diffs and proofs.

## Summary

Two orthogonal algebraic reductions shrink FAEST v3 signatures at Levels 3 and 5 without changing key generation, keys, proof degree ($`d_{\mathrm{zk}} = 7`$), VOLE masks, grinding, or security assumptions:

1. **Rank-11 AES-256 odd-strand key-schedule collapse (`-Daes256-odd-strand=true`).**
   In FAEST v3, odd round keys enter `ZK.EncCstrnts` only additively into degree-7 checks. Because AES-256 has stride $`N_k = 8`$, its even round keys span an 11-word basis. The four-word odd-strand prefix-XOR recurrence has period 4 over $`\mathbb{F}_2`$, letting all four words of $`k_1`$ recover linearly from those 11 words at degree 7. This cuts `L_ke` from 672 to 352 bits (`-40 B/rep`) and replaces all 104 key-schedule checks with 12 degree-7 byte constraints.
2. **Differential `state_2` sharing for $`\beta = 2`$ (`-Dbeta2-shared-state2=true`).**
   For `FAEST-192` and `FAEST-256`, the two plaintext blocks satisfy $`\mathrm{in}_1 = \mathrm{in}_0 \oplus e_0`$. Because byte 0 diffuses across only one column in round 1, 12 of 16 bytes of Block 1's committed `state_2` equal Block 0's bit for bit. Committing only the four differing bytes `{0, 13, 10, 7}` trims 96 witness bits (`-12 B/rep`), replaces Block 1's 16 round 1–2 constraints with four differential equations that cancel $`k_1`$, and skips 15 forward S-boxes, three `MixColumns` columns, and 12 inverse S-boxes.

Stacked on `FAEST-256`, witness length ($`\ell = 1,792`$) and total constraint count ($`C = 2,017`$) both match `FAEST-EM-256` without leaving standard AES-256 (the remaining 928 B / 1,056 B signature gap comes from BAVC leaf-commitment size $`n_{\mathrm{leafcom}} = 3`$ vs. 2 and $`T_{\mathrm{open}}`$). The other eight parameter sets (`FAEST-128s/f` and all six `FAEST-EM` sets) are unchanged.

Section 4 of [`FIELD_NOTE.md`](FIELD_NOTE.md) also lists minor specification typos and a Game G9/G11 ordering question on `faest-spec-v3.0.pdf`.

## Opt-In `faest-ref` Compare Branch

Single-commit branch sitting directly on upstream `faest-sign/faest-ref` `main` (`57ea4e441baddd0b77352cd6520e8ca87e40ccb2`). Both Meson options (`aes256-odd-strand` and `beta2-shared-state2`) default to `false`, leaving default NIST Round 3 builds, public ABIs, and frozen KATs unchanged. Enabling either option changes `ELL` and `unpacked_sk_t.witness`, so headers and libraries must share matching flags.

- **Branch:** `pr-f1-aes256-odd-strand` (`54aa016`, `-Daes256-odd-strand=true`, `-Dbeta2-shared-state2=true`)
- **Diff:** [Compare 9 files (`+1241 / -84`)](https://github.com/faest-sign/faest-ref/compare/57ea4e441baddd0b77352cd6520e8ca87e40ccb2...grittygrease:faest-ref:pr-f1-aes256-odd-strand)

## Signature Sizes and Apple M2 Timings (`faest-ref` `57ea4e44`)

Measured single-threaded on Apple M2 (`arm64`, Apple clang 21.0.0, NEON fields + ARM AES + `sha3/opt64`, interleaved `CLOCK_THREAD_CPUTIME_ID` rounds; x86-64 AVX2/VAES/GFNI not measured). See [`FIELD_NOTE.md`](FIELD_NOTE.md) Section 3 for IQRs and methodology.

| Scheme | Baseline (`57ea4e44`) | Reduced (Opt-In) | Byte Delta | Paired Sign / Verify |
| :--- | :--- | :--- | ---: | ---: |
| `FAEST-192s` | `9,410 B` (106.5 / 73.2 ms) | **`9,218 B`** (96.6 / 72.4 ms) | **-192 B (-2.04%)** | 0.0% / -1.0% |
| `FAEST-192f` | `11,738 B` (37.2 / 21.6 ms) | **`11,450 B`** (35.5 / 20.9 ms) | **-288 B (-2.45%)** | -4.3% / -3.7% |
| `FAEST-256s` | `16,626 B` (169.0 / 139.1 ms) | **`15,482 B`** (165.9 / 136.6 ms) | **-1,144 B (-6.88%)** | -1.4% / -1.1% |
| `FAEST-256f` | `20,856 B` (64.0 / 37.6 ms) | **`19,140 B`** (59.9 / 35.0 ms) | **-1,716 B (-8.23%)** | -6.4% / -7.0% |

*`FAEST-192s/f` enable `beta2-shared-state2`; `FAEST-256s/f` enable both options (`aes256-odd-strand` alone gives `15,746 B` / `19,536 B`). Timings show `sign / verify` median ms; paired deltas are medians of per-round ratios (on `FAEST-192s`, `w_grind = 12` adds ~17 ms per-key grinding jitter to raw signing medians while deterministic verify stays tight).*

## Repository Layout

| Path | Contents |
| :--- | :--- |
| `FIELD_NOTE.md` | Spec diffs (Sections 7.6–7.8, Table 3.3), soundness proofs, Apple M2 timings, and Section 4 spec notes. |
| `python/verify_faest256_keysched.py` | Pure-Python 3.7+ stdlib verifier (`~3 s`): $`\mathbb{F}_2`$ even-key ranks, $`\Psi^{-1}`$ bijection, degree-7 S-box identities, QuickSilver checks over $`\mathbb{F}_{2^{256}}`$, $`\beta = 2`$ sharing/tamper checks, and signature sizes. |

## Reproduction

### 1. Standalone Python Verifier (stdlib only, Python 3.7+)

```bash
python3 -O -I -B python/verify_faest256_keysched.py
```

### 2. Building and Testing `pr-f1-aes256-odd-strand` (`meson`, `ninja`, C11/C++17)

```bash
git clone --recurse-submodules https://github.com/grittygrease/faest-ref.git
cd faest-ref
git checkout pr-f1-aes256-odd-strand

# Default build (unchanged NIST Round 3 parameters and frozen KATs)
meson setup build-default --buildtype=release -Db_lto=false -Dmarch-native=enabled
ninja -C build-default
./build-default/tests/test_extended_tests "~*large_message*"

# Both reductions enabled
meson setup build-opt -Daes256-odd-strand=true -Dbeta2-shared-state2=true \
  --buildtype=release -Db_lto=false -Dmarch-native=enabled
ninja -C build-opt
./build-opt/tests/test_extended_tests "~*large_message*"
```

On Apple Silicon (`arm64` macOS), Apple clang's `-march=native` omits `__ARM_FEATURE_AES`; drop `-Dmarch-native=enabled` or pass `-Dc_args=-mcpu=native -Dcpp_args=-mcpu=native` to keep hardware ARM AES enabled.
