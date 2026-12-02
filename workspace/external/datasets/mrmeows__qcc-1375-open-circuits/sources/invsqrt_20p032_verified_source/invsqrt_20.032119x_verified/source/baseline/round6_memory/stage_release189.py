#!/usr/bin/env python3
"""Assemble the compact, frozen189 reproducibility stage; no external writes."""
from pathlib import Path
import hashlib,json,os,shutil,zipfile

ROOT=Path(__file__).resolve().parents[1]
DEST=ROOT/'round6_memory/release189_stage'
SOURCE_SHA='a1f2fb46317a45a9f980717e45751525934206d4486aaf37e7b135c5dda2afc5'
KMB_SHA='177b9308c3c7c129d958073d79cfb09b6594a442e673a75e8a91e68eb0f41e77'
KMX_SHA='a698cbc40c96c1a481d5ee5d1a8bfea801aabbd426dfb4d358d5e9bee420f812'

def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def install(src,relative,link=False):
    dst=DEST/relative;dst.parent.mkdir(parents=True,exist_ok=True)
    if dst.exists():
        assert digest(src)==digest(dst),f'Existing staged file differs: {relative}'
        return
    if link:os.link(src,dst)
    else:shutil.copyfile(src,dst)

def main():
    assert digest(ROOT/'round5_root/restored66_final.kmx')==SOURCE_SHA
    assert digest(ROOT/'round6_root/lookup189_clean66.kmb')==KMB_SHA
    assert digest(ROOT/'round6_root/lookup189_clean66.kmx')==KMX_SHA
    scripts='''round6_root/defer_phase.py
round6_root/phase_cone.py
round6_root/combine_lookup.py
round5_memory/quadratic_phase.py
round6_memory/bootstrap_lookup.py
round6_memory/parity_bootstrap_lookup.py
round6_memory/subspace_bootstrap_lookup.py
round6_memory/subspace_products.cpp
round6_memory/refine_subspace_lookup.py
round6_memory/subspace35.proof.json.gz
round6_memory/subspace35_refined.proof.json.gz
radical_phase/address_quadratic.py
radical_phase/address_probe.py
radical_norm/borrow_allocator.py
round3_arithmetic/anf_qrom.py
qubit/implicit_curvature.py
qubit/implicit_highword.py
qubit/cache_products_general.py
qubit/optimize_memory.py
qrom/dirty_leaf.py
gate/dirty_complement.py
gate/exact_opt.py
official/kickmix/LICENSE.txt
official/invsqrt/__init__.py
official/invsqrt/verify_submission_invsqrt.py
official/invsqrt/nr_reference_circuit.py'''.splitlines()
    for p in scripts:install(ROOT/p,p)
    for src,dst in [
        ('round5_root/restored66_final.kmx','round5_root/restored66_final.kmx'),
        ('official/kickmix/kickmix.so','official/kickmix/kickmix.so'),
        ('round6_root/lookup189_clean66.kmb','invsqrt.kmb'),
        ('round6_root/lookup189_clean66.kmx','invsqrt.kmx'),
        ('delivery_round5/invsqrt_verified_66q.zip','provenance/invsqrt_verified_66q.zip'),
    ]:install(ROOT/src,dst,link=True)
    for src,dst in [
        ('round6_memory/release189_generate.py','generate.py'),
        ('round6_memory/release189_README.md','README.md'),
        ('round6_root/deferred66.json','certificates/deferred_phase.json'),
        ('round6_root/lookup189_deferred66.build.json.gz','certificates/lookup189.json.gz'),
        ('round5_root/restored66_full_verify.json','certificates/prior66_verification.json'),
        ('round6_root/lookup189_clean66_full_verify.json','official_verifier_output.json'),
        ('round6_memory/RESULTS.txt','certificates/lookup_research.txt'),
    ]:install(ROOT/src,dst)
    with zipfile.ZipFile(DEST/'provenance/invsqrt_verified_66q.zip') as z:
        assert z.testzip() is None
        archive_files=len(z.infolist())
    config=dict(source_sha256=SOURCE_SHA,final_artifact='lookup189_clean66.kmb',final_sha256=KMB_SHA,stages=[
        dict(name='defer_phase',script='round6_root/defer_phase.py',arguments=[
            '{root}/round5_root/restored66_final.kmx','{build}/deferred66','--quadratic-stride','8','--window','0'],
            sha256={'deferred66.kmx':'735650d7082ba432447a0850d83263f7913d0e089b9f5a852054882114975aad',
                    'deferred66.kmb':'908ba689a0b5b167c8fbe91c7d13cbb25075936975dff117861b1b78b536edf9'}),
        dict(name='lookup189',script='round6_root/combine_lookup.py',arguments=[
            '--input','{build}/deferred66.kmx','--certificate','{root}/round6_memory/subspace35_refined.proof.json.gz',
            '--parity','--output','{build}/lookup189_deferred66'],
            sha256={'lookup189_deferred66.kmx':'19952cc53739908187ea422441ae04d2bc44ed0505ea308c3c70eae3771b0155',
                    'lookup189_deferred66.kmb':'1e6326a89bd2fc966b5ee0cc17270a1f84e9bf7bf05ac04ce59b2fce37195722'}),
        dict(name='exact_cleanup',script='gate/exact_opt.py',arguments=[
            '{build}/lookup189_deferred66.kmx','{build}/lookup189_clean66.kmx','--simplify-zero','--decompose-swaps'],
            sha256={'lookup189_clean66.kmx':KMX_SHA,'lookup189_clean66.kmb':KMB_SHA})])
    (DEST/'build_config.json').write_text(json.dumps(config,indent=2)+'\n')
    (DEST/'requirements.txt').write_text('numpy==2.5.4\nscipy==1.18.1\n')
    manifest=dict(files={str(p.relative_to(DEST)):digest(p) for p in sorted(DEST.rglob('*')) if p.is_file() and p.name!='source_hashes.json'})
    (DEST/'source_hashes.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(json.dumps(dict(stage=str(DEST),files=len(manifest['files']),total_logical_bytes=sum(p.stat().st_size for p in DEST.rglob('*')if p.is_file()),
                         circuit_sha256=KMB_SHA,prior_archive_entries=archive_files,prior_archive_integrity='PASS'),indent=2),flush=True)

if __name__=='__main__':main()
