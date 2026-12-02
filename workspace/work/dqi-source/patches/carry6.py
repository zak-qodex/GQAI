"""dqi-source patch: carry group 6's pole in the bank too (carry_start 7 -> 6; public keeps P6 explicit)."""
def apply(work):
    p = work / 'portable_builder/transform.py'
    t = p.read_text()
    edits = [("homogeneous_start, carry_start, guard = 6, 7, ", "homogeneous_start, carry_start, guard = 6, 6, "),
             ("    bank = None if gi == 6 else token['carry_bank']", "    bank = None if gi < _carry_start else token['carry_bank']"),
             ("explicit_retained_groups=[6]", "explicit_retained_groups=[]")]
    for a, b in edits:
        assert t.count(a) == 1, a
        t = t.replace(a, b)
    p.write_text(t)
