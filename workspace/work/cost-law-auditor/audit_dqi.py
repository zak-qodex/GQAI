# Stream the dqi best file as kmx text through a sink; find used qubit ids and op mix.
import re, kickmix as km
c = km.Circuit.from_file('best/dqi/candidate.kmb')
st = c.operation_statistics()
print('num_qubits', c.num_qubits, 'num_bits', c.num_bits, 'static', dict(st), 'toff', st.num_toffoli_like)
pat = re.compile(rb'\bq(\d+)')
class Sink:
    def __init__(s): s.seen = bytearray(c.num_qubits + 1); s.tail = b''; s.ifs = 0; s.n = 0
    def write(s, data):
        data = bytes(data)
        buf = s.tail + data
        cut = buf.rfind(b'\n') + 1
        s.tail = buf[cut:]
        chunk = buf[:cut]
        for m in pat.findall(chunk):
            s.seen[int(m)] = 1
        s.n += len(chunk)
        return len(data)
    def flush(s): pass
sink = Sink()
c.to_file(sink, format='kmx')
for m in pat.findall(sink.tail): sink.seen[int(m)] = 1
unused = [i for i in range(c.num_qubits) if not sink.seen[i]]
print('text bytes', sink.n, 'unused qubit ids', len(unused), unused[:30])
regs = c.register_data
S = set(q for i in range(70) for q in regs[f'S{i}'])
ids = sorted(q.id for q in S)
print('syndrome id range', ids[0], ids[-1], 'ancilla count', c.num_qubits - len(S))
