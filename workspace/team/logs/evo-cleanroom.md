# evo-cleanroom log (clean-room search island, invsqrt)

Seed: copy of work/invsqrt-engineer/builder.py (route A) at work/evo-cleanroom/seed_builder.py.
Clean-room note: while checking the screen log format I saw the first line of runs/evo/invsqrt.jsonl
(the calibration entry for the public base: 62 qubits, ~1294 Toffolis, 41 rotations). No circuit,
notebook or other island note was read. From here on I read only my own island's lines.

Profile of the seed (static Toffolis): norm 105, lookup 254, rows 416 (Y rows 14x20, R rows 8x17),
shift 110, unshift 100, unrows 416, unlookup 25, unnorm 79 (+22 conditional). 33 rotations ~233 T-eq.
Qubit peak 103 during the Y rows (base 83 + 20 adder carries); at phase time 93.

| id | idea | expected | measured | kept |
|---|---|---|---|---|
| 2 | seed as is | - | 181,571 (Q103, C1762.8) | parent |
| 8 | pairs-only normalisation (drop parity flag, mux x13/x20 into address) + x0 low bits as shift ext | -1Q -42 Tof | FAIL: Z_POW on the ext positions also hits x data when s is small (x0 ext needs 9 compensating rotations) | no |
| 9 | same without x0 ext | -1Q -42 Tof | 203,193 (Q117 alloc-order bug; fixed: Q107, C1737): region A slope doubles K1/K2 widths (+4 Q) | no |
| 10 | R split layout: R rows touch only a 12-bit R_lo (k1lo offset chosen so no borrow escapes), one 7-bit carry add into R_hi | -80 Tof +1 Q | 174,598 (Q104, C1678.8) | yes |
| - | AB=6 (128-entry table) with wider f1/fy | -128 Tof | model fails (r 1.07-1.30): the quadratic's error at h=2^-6 eats the budget | no |
| 11 | K2 at 9 fractional bits in 8 qubits (w2=8 f2=9) | -1 Q | 172,911 (Q103, C1678.7) | yes |
| 12 | hisep: phase the table's high Y part (8b) right after the lookup with its own shift, then del_lookup it, so it is not alive during the rows (rows peak 103 -> 95) | -8 Q, +11 rot, +~70 Tof | 169,145 (Q95, C1780.5) | yes |
| 13 | x_norm bit 21 is always 1 after normalisation: flip it to 0 and use it as a carry qubit | -1 Q | 167,364 (Q94, C1780.5) | yes |
| - | sweeps around id 13 (drop2 variants, f1=18, fy/LB/S shifts, f2=8 w2=7, kfit 3) | -1 Q each | all fail the model (r 1.05-1.24) or are infeasible layouts; R-row rounding (9 rows x 0.5 R-ulp x |d|) is the binding error | no |
| - | R layout with no carry bit (RL=RS, K1 searched +-10 to land in the no-overflow window) | -1 Q -14 Tof | infeasible: the window is 37-63% of K1 mod 2^RS and K1 can only move a few ulps | no |
| - | LB=20 (Q range is 1,042,410 < 2^20) | -2 Q -28 Tof | needs S<=12, hi grows to 17 bits: +7 rot, +72 shift Tof; est 169.8k | no |
| - | bold: AB=8 (512-entry table, 13-bit delta, LB=20) | -2 Q | est 183,242 (Q93, C~1970) | no |
| - | bold (analysed, not built): pairs normalisation on top of id 13 | | +3 Q net (x21 carries info, K2 +2b, R +1b) vs -1 flag | no |
| - | bold (analysed, not built): phase K0 early + zero-start windowed accumulator | -154 Tof rows | +18 rot, +150 shift Tof: est 179k | no |
| - | bold (analysed, not built): cubic, 64-entry table, cheap re-lookups | | more rows (16-bit delta) and more registers: worse on both Q and C | no |

## Summary at stop (island best: id 13, screened 167,364 = Q94 x C1780.5; not certified, above 98,844)

Build: `harness/run.sh work/evo-cleanroom/sd.py OUT.kmb RL=12 RS=11 w2=8 f2=9 hisep=1 topfree=1` (cand/a6.kmb).

Where the cost sits (id 13): rotations 44 x 7.1 = 312 T-eq; lookup 254 + two dels 50; Y rows 2 x 280;
R rows 2 x ~105; shifts 220; normalisation 105 + 79 (+22 conditional).
Qubit floor: the peak is the Y-row stage = x 22 + flags 5 + K2 8 + R 19 + Y_low 21 + Gidney carries 19.
Any design that keeps a 18-19 bit multiplicand, a 21-bit accumulator and a Gidney adder at the same time
sits at or above ~86 qubits even with every table register removed. A ~62-qubit circuit must avoid one of
those three: an in-place or consumed multiplicand, a narrow accumulator, or adders without carry ancillas.
Every carry qubit saved with Cuccaro-style adders costs about 28 Toffolis (it is paid in every row, both
directions). At this design point one qubit is worth about 19 Toffolis, so that trade loses.

Ideas worth keeping (novel here):
- hisep: phase the table-only high part of the output right after the lookup, then del_lookup it.
  Costs +11 rotations (the two shifted ranges overlap), saves its qubits at the arithmetic peak.
- Split layouts (k1lo/k0lo offsets) let the rows touch only a narrow low register.
- The always-1 top bit of x_norm, flipped to 0, is a free ancilla.
- X0 ext: use the low bits of x_norm (zero whenever data is shifted into them) as the shift extension.
  It needs about 9 compensating Z_POWs on those x bits, because the fixed-angle rotations also hit x
  data when s is small. It saves 10 qubits at the phase stage only.
- A table bit can be HMR'd at any time and its fixup deferred to one phase lookup at the end.
  The fixup depends only on the address, so measuring early costs nothing.
