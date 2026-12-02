"""Retain P6 explicitly while carrying groups7..16 in the homogeneous q18 shell."""
import difflib

from carry_hybrid import CarryManager, previous_pole
from source_utils import code_of, definition, signature


def install(entry, source, observer=None):
    homogeneous_start, carry_start, guard = 6, 7, 893
    import walk_bound
    from source_utils import describe

    original = definition(source / "exp/new/a01/companion.py", "external_node_chain")
    begin = original.index("    with b.mark('companion_normalize'):")
    end = original.index("    b.cswap(pole, N, D)", begin)
    original = original[:begin] + """    with b.mark('companion_normalize'):
        norm, F = normalize_three(b,N,D,L,R)
    with b.mark('companion_fused_chart'):
        original = finish_fused(b,D,F,token['norm'],norm,N,L,R,heads[0],gn['c'])
""" + original[end:]
    changed = original
    replacements = [
        ("        return forward_original(b, words, gi, reverse, token, normalizer)",
         "        result = forward_original(b, words, gi, reverse, token, normalizer)\n"
         "        if not reverse and gi >= _carry_start and gi in SELECT:\n"
         "            _carry_manager.push(b, result, gi)\n"
         "        elif not reverse and gi == 6 and _explicit_observer is not None:\n"
         "            _explicit_observer(b, result['pole'], gi)\n"
         "        return result"),
        ("    pole = token['pole']", "    bank = None if gi == 6 else token['carry_bank']\n"
         "    pole = token['pole'] if bank is None else bank.take(gi)"),
        ("    b.cswap(pole, N, D)\n    fm = b.alloc_bits(1)",
         "    b.cswap(pole, N, D)\n"
         "    if bank is not None:\n"
         "        next_pole = _previous_pole(b, pole, combine(words[4*(gi-1):4*(gi-1)+2])) if gi > _carry_start else None\n"
         "        bank.advance(gi, next_pole)\n"
         "    fm = b.alloc_bits(1)"),
    ]
    for before, after in replacements:
        assert changed.count(before) == 1, before
        changed = changed.replace(before, after)
    reference = code_of(original, "<reference-q18>")
    replacement = code_of(changed, "<hybrid6-q18>")
    nodes = [fn for fn in walk_bound.functions(entry)
             if fn.__name__ == "external_node_chain"
             and {"finish_fused", "SELECT", "forward_original"} <= set(fn.__code__.co_names)
             and fn.__globals__["finish_fused"].__code__.co_filename.endswith("finish_character.py")]
    assert nodes
    manager = CarryManager(carry_start, observer)
    owners = []
    for fn in nodes:
        assert signature(fn.__code__) == signature(reference), describe(fn)
        assert fn.__globals__["SELECT"] == frozenset(range(8, 17))
        owners.append(describe(fn))
        fn.__globals__.update(_carry_manager=manager, _previous_pole=previous_pole,
                             _carry_start=carry_start, _explicit_observer=observer)
        fn.__code__ = replacement
    memberships=[]
    scopes={id(fn.__globals__):fn.__globals__ for fn in walk_bound.functions(entry)}
    for scope in scopes.values():
        changed_keys=[]
        for key in ('EXTERNAL_HOMOGENEOUS','SELECT'):
            if scope.get(key)==frozenset(range(8,17)):
                scope[key]=frozenset(range(homogeneous_start,17))
                changed_keys.append(key)
        if changed_keys:
            memberships.append(dict(globals_name=scope.get('__name__'),keys=changed_keys,
                                    value=list(range(homogeneous_start,17))))
    assert any('EXTERNAL_HOMOGENEOUS' in row['keys'] for row in memberships)
    assert any('SELECT' in row['keys'] for row in memberships)
    assert all(fn.__globals__['SELECT']==frozenset(range(homogeneous_start,17)) for fn in nodes)
    edits, seen_cells = [], set()
    for fn in walk_bound.functions(entry):
        code = fn.__code__
        if "num_allocated_qubits" not in code.co_names:
            continue
        changes = []
        if any(type(value) is int and value == 900 for value in code.co_consts):
            fn.__code__ = code.replace(co_consts=tuple(
                guard if type(value) is int and value == 900 else value for value in code.co_consts))
            changes.append("guard_constant")
        for name, cell in zip(code.co_freevars, fn.__closure__ or ()):
            if name == "ceiling" and id(cell) not in seen_cells and cell.cell_contents == 900:
                cell.cell_contents = guard
                seen_cells.add(id(cell))
                changes.append("ceiling_closure")
        if fn.__defaults__ and "ceiling" in code.co_varnames[:code.co_argcount]:
            if any(type(value) is int and value == 900 for value in fn.__defaults__):
                fn.__defaults__ = tuple(guard if type(value) is int and value == 900 else value
                                        for value in fn.__defaults__)
                changes.append("ceiling_default")
        if changes:
            edits.append(dict(owner=describe(fn), changes=changes))
    assert edits
    receipt = dict(homogeneous_start=homogeneous_start, carry_start=carry_start,
        explicit_retained_groups=[6], guard=guard, owners=owners, guard_edits=edits, membership_edits=memberships,
        scope="Homogeneous groups6..16, explicit P6, bank7..16; all pole swaps and zero-character corrections retained",
        source_diff="".join(difflib.unified_diff(original.splitlines(True), changed.splitlines(True),
                                              "q18-original", "q18-hybrid6-guard893")))
    return manager, receipt
