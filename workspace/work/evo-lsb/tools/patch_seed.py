p='work/evo-lsb/seed/generate.py'
s=open(p).read()
s=s.replace("""    if args.replay_upstream:
        source, inherited_receipt = inherited_rebuild(out)
""","""    if args.replay_upstream:
        raise RuntimeError('evo-lsb copy: --replay-upstream disabled (runs downloaded code via subprocess)')
""")
s=s.replace("""    sdk_dir = ROOT / 'official/kickmix'
    verifier = ROOT / 'official/invsqrt/verify_submission_invsqrt.py'
    require_hash(sdk_dir / 'kickmix.so', CONFIG['official_kickmix_sha256'])
    require_hash(verifier, CONFIG['official_verifier_sha256'])
""","")
s=s.replace("""    sys.path.insert(0, str(sdk_dir))
    import kickmix as km""","""    import kickmix as km  # evo-lsb: project's competition kickmix via harness PYTHONPATH""")
i=s.index("    if args.verify:")
j=s.index("if __name__ == '__main__':")
s=s[:i]+"    if args.verify:\n        raise RuntimeError('evo-lsb copy: --verify disabled; use harness/certify.py')\n\n\n"+s[j:]
open(p,'w').write(s)
