"""Pack, verify and restore the exact historical prepared-input replay bundle.
No network or Git operations. No unsafe archive extraction or model unpickling.
"""
import argparse
import hashlib
import json
import platform
import sys
import zipfile
from pathlib import Path, PurePosixPath
from importlib import metadata

ROOT = Path(__file__).resolve().parents[3]
RUNS = {
 'semiconductor_integrated_v28': {
  'gate_manifest.json':'523466e86381575df5fec81279cc57e2283f3977f04cb23c44d713122cf0422c',
  'training_manifest.json':'34b9ab2e4f46ddd84a1e1db23c70a0718c904bee30cf3b284b80558778f3a06c',
  'evaluation_manifest.json':'e17e927f665b5e57d1f1aa76475d039b70c6fc67dc811a9890f75cce041ccba9'},
 'semiconductor_fewshot_v29_fix1': {
  'audit_manifest.json':'b7d3b8373b74bf97cb36c5f73a53f475409d350c5e37bb93bd70709154a1946d',
  'cv_manifest.json':'4a6a6b5b5807ffcf190ea240652d13d0d1bd186dae0f03d6566f7d6e83a225d9',
  'fixed_manifest.json':'ee60be93589453c201739e72f1fe65a9527d5ebe2a941e11749f19fafe359200'},
 'semiconductor_readacross_v30': {
  'run_manifest.json':'235ba346da4701784db798586d2079a109fabe7cfc7da91bc6015577c3ae47de'},
 'semiconductor_robustness_v31': {
  'run_manifest.json':'d5ef732abc8ae9567b5fe5829933f98939f11152d98b84c7bfa787b169bf6bc0'},
}

def sha(b): return hashlib.sha256(b).hexdigest()

def expected(read):
    """Manifest-derived allowlist, anchored to original SHA-256 locks."""
    lock = {}
    for run, manifests in RUNS.items():
        for name, h in manifests.items():
            key=f'{run}/{name}'
            b=read(key)
            if b is None or sha(b)!=h: raise ValueError('Missing or altered manifest: '+key)
            lock[key]=h
            for n,v in json.loads(b)['hashes'].items():
                if PurePosixPath(n).name!=n or '\\' in n or not n.endswith(('.csv','.json')):
                    raise ValueError('Unexpected manifest path: '+n)
                k=f'{run}/{n}'
                if k in lock and lock[k]!=v: raise ValueError('Conflicting manifest hash: '+k)
                lock[k]=v
    if len(lock)!=61: raise ValueError('Unexpected file count in frozen manifests')
    return lock

def validate(read, allow_partial=False):
    lock=expected(read); blobs={}; missing=[]
    for key,h in sorted(lock.items()):
        b=read(key)
        if b is None: missing.append(key);continue
        if sha(b)!=h: raise ValueError('Hash mismatch: '+key)
        blobs[key]=b
    print(f'Validated {len(blobs)}/{len(lock)} frozen files')
    for key in missing: print('MISSING',key)
    if missing and not allow_partial: raise ValueError('Incomplete replay bundle; no files written')
    return blobs,missing

def local_reader(root):
    base=root/'outputs'/'kosha_msds'
    def read(key):
        p=base/key
        return p.read_bytes() if p.is_file() else None
    return read

def zip_reader(z):
    names=z.namelist()
    if len(names)!=len(set(names)): raise ValueError('Duplicate archive paths')
    allow=set(names)
    def read(key): return z.read(key) if key in allow else None
    return read

def bundle(path, root):
    blobs,missing=validate(local_reader(root))
    versions={}
    for name in ('numpy','scikit-learn','scipy','rdkit','torch','tabpfn','joblib'):
        try: versions[name]=metadata.version(name)
        except metadata.PackageNotFoundError: versions[name]=None
    env={'python':sys.version.split()[0],'platform':platform.system(),'machine':platform.machine(),'packages':versions,
         'note':'Export environment; original experiment versions are in frozen manifests. No credentials, environment variables or private paths.'}
    path.parent.mkdir(parents=True,exist_ok=True)
    with zipfile.ZipFile(path,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as z:
        for k,b in blobs.items():z.writestr(k,b)
        z.writestr('export_environment.json',json.dumps(env,indent=2)+'\n')
    print('WROTE',path,'SHA256',sha(path.read_bytes()))
    print('Review third-party data rights before public redistribution. Do not upload private source files or model checkpoints.')

def verify_or_restore(path,root,restore,allow_partial):
    with zipfile.ZipFile(path) as z:
        if z.testzip() is not None:raise ValueError('Archive CRC failed')
        read=zip_reader(z);blobs,missing=validate(read,allow_partial and not restore)
        allowed=set(expected(read))|{'export_environment.json'}
        if set(z.namelist())-allowed:raise ValueError('Unexpected bundle members')
    if not restore:return
    base=root/'outputs'/'kosha_msds'
    for k,b in blobs.items():
        p=base/k
        if p.exists() and (not p.is_file() or sha(p.read_bytes())!=sha(b)):
            raise ValueError('Refuse to overwrite different file: '+str(p))
    for k,b in blobs.items():
        p=base/k;p.parent.mkdir(parents=True,exist_ok=True)
        if not p.exists():
            with p.open('xb') as f:f.write(b)
    print('RESTORE OK: verified original files installed; existing identical files preserved')

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('command',choices=('check-local','export','verify','restore'))
    p.add_argument('--root',type=Path,default=ROOT,help='Repository root, defaults to this repository')
    p.add_argument('--bundle',type=Path,help='Replay ZIP path');p.add_argument('--allow-partial',action='store_true',help='Report missing files during verification only')
    a=p.parse_args();root=a.root.resolve()
    if a.command=='check-local':validate(local_reader(root),a.allow_partial);return
    if a.bundle is None:p.error('--bundle is required')
    if a.command=='export':bundle(a.bundle,root)
    else:verify_or_restore(a.bundle,root,a.command=='restore',a.allow_partial)
if __name__=='__main__':main()
