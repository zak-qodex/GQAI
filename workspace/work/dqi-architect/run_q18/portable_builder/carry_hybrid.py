"""Promise-based q18 carry, adapted from yoyobar's retained r10 patch.

Credit yoyobar for the one-carry history and conjunction ladder. The new
integration keeps q18's complete zero-character repayment and handles group8.
This is exact only where the documented adjacent-flag relation holds.
"""


class CarryBank:
    def __init__(self, builder, start_group, observer=None):
        assert start_group in (6,7,8)
        self.start_group = start_group
        self.observer = observer
        self.builder = builder
        self.masks = {}
        self.flag = None
        self.forward_next = start_group
        self.reverse_next = 16
        self.trace = []

    def push(self, token, group):
        assert group == self.forward_next
        self.forward_next += 1
        flag = token.pop("pole")
        if self.observer is not None:
            self.observer(self.builder, flag, group)
        if group == 16:
            self.flag = flag
        else:
            mask = self.builder.alloc_bits(1)
            self.builder.hmr(flag, mask[0])
            self.builder.free(flag)
            self.masks[group] = mask
        token["carry_bank"] = self
        self.trace.append(dict(event="push", group=group))

    def take(self, group):
        assert self.forward_next == 17 and self.reverse_next == group
        assert self.flag is not None
        if group < 16:
            mask = self.masks.pop(group)
            self.builder.cz(self.flag, mask[0])
            self.builder.free(mask)
        return self.flag

    def advance(self, group, next_flag):
        assert group == self.reverse_next
        self.reverse_next -= 1
        self.flag = next_flag
        self.trace.append(dict(event="advance", group=group))
        if group == self.start_group:
            assert self.flag is None and not self.masks


def previous_pole(builder, current, marker):
    """Return current AND zero(marker), restoring all borrowed input words."""
    assert len(marker) == 24
    builder.x(marker)
    controls = [current] + list(marker)
    ladder = builder.alloc_qubits(24)
    builder.init_and(controls[0], controls[1], ladder[0])
    for i in range(1, 24):
        builder.init_and(ladder[i-1], controls[i+1], ladder[i])
    for i in reversed(range(23)):
        if i:
            builder.del_and(ladder[i-1], controls[i+1], ladder[i])
        else:
            builder.del_and(controls[0], controls[1], ladder[0])
    builder.free(ladder[:-1])
    builder.x(marker)
    return ladder[-1]


class CarryManager:
    """Construction-only bookkeeping; never inspects quantum/sample values."""
    def __init__(self, start_group, observer=None):
        assert start_group in (6,7,8)
        self.start_group = start_group
        self.observer = observer
        self.active = {}
        self.banks = []

    def push(self, builder, token, group):
        key = id(builder)
        if group == self.start_group:
            assert key not in self.active
            self.active[key] = CarryBank(builder, self.start_group, self.observer)
            self.banks.append(self.active[key])
        bank = self.active[key]
        assert bank.builder is builder
        bank.push(token, group)
        if group == 16:
            del self.active[key]

    def receipt(self):
        assert not self.active and len(self.banks) == 1
        bank = self.banks[0]
        assert not bank.masks and bank.flag is None and bank.reverse_next == self.start_group-1
        return dict(empty=True, start_group=self.start_group, forward_groups=17-self.start_group, reconstructed_flags=16-self.start_group,
                    trace=bank.trace)
