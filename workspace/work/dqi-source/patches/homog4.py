"""dqi-source patch: homogeneous chains from group 4 (public: 6); groups 4..6 keep explicit poles, bank 7..16."""
def apply(work):
    p = work / 'portable_builder/transform.py'
    t = p.read_text()
    edits = [("homogeneous_start, carry_start, guard = 6, 7, 893", "homogeneous_start, carry_start, guard = 4, 7, 893"),
             ("    bank = None if gi == 6 else token['carry_bank']", "    bank = None if gi < _carry_start else token['carry_bank']")]
    for a, b in edits:
        assert t.count(a) == 1, a
        t = t.replace(a, b)
    p.write_text(t)
