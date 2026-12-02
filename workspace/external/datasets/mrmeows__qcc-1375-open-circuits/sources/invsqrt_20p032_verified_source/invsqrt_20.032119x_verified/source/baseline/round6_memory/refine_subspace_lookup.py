"""Bounded longer four-product search, preserving the frozen194T artifact."""
import gzip,json,sys
from pathlib import Path
import parity_bootstrap_lookup as P
import subspace_bootstrap_lookup as S

if __name__=='__main__':
    frozen=json.loads(gzip.decompress((P.ROOT/'round6_memory/subspace35.proof.json.gz').read_bytes()))
    P.D.bootstrap=lambda count,seed,tries=64:frozen['bootstrap']
    P.decode=S.decode
    if '--output'not in sys.argv:sys.argv+=['--output','round6_memory/subspace35_refined']
    if '--seeds'not in sys.argv:sys.argv+=['--seeds','35']
    if '--seconds'not in sys.argv:sys.argv+=['--seconds','10']
    P.main()
