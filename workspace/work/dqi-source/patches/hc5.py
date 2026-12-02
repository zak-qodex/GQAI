"""dqi-source patch: homogeneous chains and pole carry from group 5 (public: homogeneous 6, carry 7)."""
import re
def apply(work):
    p = work / 'portable_builder/transform.py'
    t = p.read_text()
    t2 = re.sub(r"homogeneous_start, carry_start, guard = 6, 7, (\d+)", r"homogeneous_start, carry_start, guard = 5, 5, \1", t)
    assert t2 != t
    for a, b in [("    bank = None if gi == 6 else token['carry_bank']", "    bank = None if gi < _carry_start else token['carry_bank']"),
                 ("explicit_retained_groups=[6]", "explicit_retained_groups=[]")]:
        assert t2.count(a) == 1, a
        t2 = t2.replace(a, b)
    p.write_text(t2)
    c = work / 'portable_builder/carry_hybrid.py'
    s = c.read_text()
    assert s.count("assert start_group in (6,7,8)") == 2
    c.write_text(s.replace("assert start_group in (6,7,8)", "assert start_group in (4,5,6,7,8)"))
