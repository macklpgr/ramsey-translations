"""Recover exact inputs from two local git repositories and replay all tests."""
import json, os, subprocess, sys, tempfile
from pathlib import Path
base=Path(__file__).resolve().parent
if not __debug__:raise RuntimeError('enable assertions')
pins=json.loads((base/'pins.json').read_text())
data=json.loads((base/'budgets.json').read_text())
source=(base/'Ledger.lean').read_text()
assert [[int(i) for i in l.strip().strip(',').strip('⟨⟩]').split(',')] for l in source.splitlines() if l.strip().startswith('⟨')]==data
tex=(base/'main.tex').read_text()
for file in ('off.json','strong.json','descent.json'):
    body=tex.split('% BEGIN '+file+'\n')[1].split('% END '+file)[0]
    assert ''.join(line[2:] for line in body.splitlines())+'\n'==(base/file).read_text()
with tempfile.TemporaryDirectory() as temp:
    env=os.environ.copy()
    for key,default,commit,sub in [
        ('SWARM','swarm-math','f1ae579423838533405f9c3c84d616667760427a','diagonal-ramsey-2.9921/RamseyLean/Subthree/'),
        ('POOLED','ramsey-pooled-prices','7d6658d7ac5511deeae0b3347d764a5555c1f050','')]:
        repo=Path(env.get(key,base.parent/default)).resolve()
        prefix=Path(temp)/key
        env[key]=str(prefix)
        for f in pins[key.lower()]:
            dest=prefix/sub/f
            dest.parent.mkdir(parents=True,exist_ok=True)
            if f.startswith('upstream/'):
                datafile=Path(temp)/'SWARM'/'diagonal-ramsey-2.9921/RamseyLean/Subthree/Table'/Path(f).name
                dest.write_bytes(datafile.read_bytes())
            else:
                dest.write_bytes(subprocess.check_output(['git','show',commit+':'+sub+f],cwd=repo))
    for f in ('reject.py','strongcheck.py'):
        subprocess.run([sys.executable,'-B',str(base/f)],env=env,check=True)
