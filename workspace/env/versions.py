import hashlib, json, os, platform, sys
import numpy, scipy, kickmix
so = kickmix.__file__
print(json.dumps({'python': sys.version.split()[0], 'numpy': numpy.__version__, 'scipy': scipy.__version__,
                  'kickmix_file': so, 'kickmix_sha256': hashlib.sha256(open(so, 'rb').read()).hexdigest(),
                  'platform': platform.platform(), 'cpus': os.cpu_count(),
                  'ram_gb': round(os.sysconf('SC_PAGE_SIZE') * os.sysconf('SC_PHYS_PAGES') / 2**30, 1)}))
