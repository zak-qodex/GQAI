"""Extract embedded COMPILER_SOURCE json from a notebook text dump (read-only data)."""
import json, re, sys
from pathlib import Path
src, out = Path(sys.argv[1]), Path(sys.argv[2])
text = src.read_text(encoding="utf-8")
out.mkdir(parents=True, exist_ok=True)
for m in re.finditer(r"(\w+)=json\.loads\(r'''(.*?)'''\)", text, re.S):
    name, body = m.group(1), m.group(2)
    try:
        obj = json.loads(body)
    except Exception as e:
        print("skip", name, e); continue
    if isinstance(obj, dict) and all(isinstance(v, str) for v in obj.values()) and any(k.endswith('.py') for k in obj):
        for k, v in obj.items():
            (out / (k + ".txt")).write_text(v, encoding="utf-8")
            print(name, k, len(v))
    else:
        (out / (name + ".json")).write_text(json.dumps(obj, indent=1)[:2000000], encoding="utf-8")
        print("json", name)
