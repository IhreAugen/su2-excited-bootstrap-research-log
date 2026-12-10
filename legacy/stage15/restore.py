"""Restore original, unchanged research packages beside the new stage, idempotently."""
from pathlib import Path
from zipfile import ZipFile
from hashlib import sha256
ROOT=Path(__file__).resolve().parent.parent
NAMES=['SU2_无限格点标量激发_四阶系数与六阶余项_复现包.zip',
       'SU2_无限格点激发谱可计算性_证明与证书.zip',
       'SU2_三空间维全格BTSP_四阶余项与全体积证书_20261114.zip']
EXPECTED=['cc9a6078bd17a2dc31fa37e84141136d32124feba09d136502eb2167a51eaf32',
          '2660e5c8a2d5c5a69e936191e6fabc7ef211638f0e21f7d7e528acb87d4d1ef1','262a8267c12599856cb48ab1fc2049e971e97bda061bccb269f05ab6607f233c']
def main():
    for name,digest in zip(NAMES,EXPECTED):
        p=ROOT/name
        if not p.exists() and (ROOT/'output'/name).exists():p=ROOT/'output'/name
        blob=p.read_bytes()
        if digest and sha256(blob).hexdigest()!=digest:raise ValueError('Archived input hash mismatch: '+name)
        with ZipFile(p) as z:
            if z.testzip():raise ValueError('Invalid stored archive: '+name)
            for fn in z.namelist():
                path=ROOT/fn
                if not path.resolve().is_relative_to(ROOT) or path.suffix=='.pyc':raise ValueError(fn)
                if fn.endswith('/') or path.exists():continue
                path.parent.mkdir(exist_ok=True,parents=True)
                path.write_bytes(z.read(fn))
        print('Restored',name)
if __name__=='__main__':main()
