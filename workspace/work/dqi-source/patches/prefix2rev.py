"""dqi-source patch (needs prefix2): skip the head-1..P L-products in the homogeneous reverse chain too, and undo
the batch after the lowest homogeneous group's reverse (L_g = v_g + Delta_g -> v_g). Edits companion.py, whose
external_node_chain text the carry transform recompiles."""


def apply(work):
    p = work / 'blocks/dqi/pro-q18-900/source/exp/new/a01/companion.py'
    t = p.read_text()
    edits = [
        ("from replay_erase import scalar_erase_second24\n",
         "from replay_erase import scalar_erase_second24\nimport dqs_prefix\n"),
        ("    for head, (q, c) in reversed(list(zip(heads, params))[1:]):\n"
         "        ref.external_chain_step(b, head, N, D, L, q, gn['c'], c, True)\n",
         "    dqs_prefix.trace('revloop', b, gi)\n"
         "    for k_, (head, (q, c)) in reversed(list(enumerate(zip(heads, params)))[1:]):\n"
         "        dqs_prefix.trace(('k', k_, dqs_prefix.skip(b, gi, k_)), b, gi)\n"
         "        if dqs_prefix.skip(b, gi, k_):\n"
         "            dqs_prefix.step_noL_rev(b, head, N, D, L, q, gn['c'])\n"
         "        else:\n"
         "            ref.external_chain_step(b, head, N, D, L, q, gn['c'], c, True)\n"),
        ("    b.cz(N, original)\n    b.free(original)\n",
         "    b.cz(N, original)\n    b.free(original)\n"
         "    if gi == dqs_prefix.first(b):\n"
         "        dqs_prefix.unbatch(b, words)\n"),
    ]
    for a, b in edits:
        assert t.count(a) == 1, a
        t = t.replace(a, b)
    p.write_text(t)
