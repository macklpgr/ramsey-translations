"""Read the two upstream checkouts specified in the paper."""
from pathlib import Path
import os,hashlib,json
here=Path(__file__).resolve().parent
UP=Path(os.environ.get('SWARM',here.parent/'swarm-math'))/'diagonal-ramsey-2.9921/RamseyLean/Subthree'
PUB=Path(os.environ.get('POOLED',here.parent/'ramsey-pooled-prices'))
if not __debug__:raise RuntimeError('enable assertions')
for name,root in [('swarm',UP),('pooled',PUB)]:
 for file,digest in json.loads((here/'pins.json').read_text())[name].items():
  assert hashlib.sha256((root/file).read_bytes()).hexdigest()==digest, file
