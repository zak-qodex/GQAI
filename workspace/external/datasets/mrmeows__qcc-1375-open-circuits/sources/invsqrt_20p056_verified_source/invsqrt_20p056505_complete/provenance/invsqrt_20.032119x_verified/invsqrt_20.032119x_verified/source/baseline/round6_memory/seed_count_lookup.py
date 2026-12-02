"""Compare smaller prefixes of the frozen bootstrap feature network."""
import gzip,json,sys
import parity_bootstrap_lookup as P
import subspace_bootstrap_lookup as S

if __name__=='__main__':
    frozen=json.loads(gzip.decompress((P.ROOT/'round6_memory/subspace35.proof.json.gz').read_bytes()))
    def prefix(count,seed,tries=64):
        assert 17<=count<=35
        return frozen['bootstrap'][:count]
    P.D.bootstrap=prefix;P.decode=S.decode
    if '--seconds'not in sys.argv:sys.argv+=['--seconds','10']
    assert '--output'in sys.argv and '--seeds'in sys.argv
    P.main()
