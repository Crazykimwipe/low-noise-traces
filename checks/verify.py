"""Reproduce Section VII with the Python standard library (CPython 3.12)."""
import csv,hashlib,json,sys,subprocess,tempfile
from pathlib import Path
root=Path(__file__).resolve().parent
if not __debug__:raise SystemExit("Run without -O so assertions are active.")
def fingerprint(path):
    h=hashlib.sha256()
    with path.open(encoding='utf-8',newline='') as f:
        rows=csv.reader(f)
        assert next(rows)[-1]=='elapsed_ns'
        for count,row in enumerate(rows,1):
            h.update((','.join(row[:-1])+'\n').encode())
    return count,h.hexdigest()
def main():
    with tempfile.TemporaryDirectory() as tmp:
        for name in ('test_trace','shaping','interval','test_transfer','trace_checker','helly',
                     'check_vt_helly','independent_interval','boundary','degrade_check','trace_bench'):
            command=[sys.executable,'-B',str(root/(name+'.py'))]
            if name=='trace_bench':command.append(tmp)
            out=subprocess.check_output(command,cwd=root).decode('utf8').splitlines()
            if name=='trace_bench':
                ref=json.loads((root/'reference.json').read_text())
                n,digest=fingerprint(Path(tmp)/'traces.csv')
                assert n==ref['records'] and digest==ref['sha256']
                print(n,'trial-method records match (time excluded)')
            else:
                ref=(root/(name+'.log')).read_text(encoding='utf-8-sig').splitlines()
                assert out==ref,(name,out[:3],ref[:3])
            print('PASS',name,flush=True)
if __name__=='__main__':main()
