p = 'work/invsqrt-engineer/builder.py'; s = open(p).read()
old = s[s.index("    def shift(reg, occ0, inv):"):s.index("    normalize()\n    b.init_lookup")]
new = '''    def shift(reg, occ0, inv):
        # left shift by s = f1 + 2 f2 + 4 f3 + 8 f4 (s <= 10); bits >= occ0 start at zero.
        # P_flag: largest earlier shift when this stage's flag is 1; P_all: largest earlier shift.
        stages = [(1, 1, 0, 0), (2, 2, 1, 1), (3, 4, 3, 3), (4, 8, 2, 7)]
        seq = list(reversed(stages)) if inv else stages
        for k, dd, pf, pa in seq:
            n = occ0 + pf
            idx = list(range(n)) if inv else list(reversed(range(n)))
            for i in idx:
                if i + dd >= occ0 + pa:   # target empty in every shot: a move
                    if inv:
                        b.cx(reg[i + dd], reg[i]); b.del_and(f[k], reg[i], reg[i + dd])
                    else:
                        b.init_and(f[k], reg[i], reg[i + dd]); b.cx(reg[i + dd], reg[i])
                else:
                    b.cswap(f[k], reg[i], reg[i + dd])

'''
s = s.replace(old, new)
open(p, 'w').write(s)
