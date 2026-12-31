from common import *
import zipfile

def main():
 hashes=load('data/parent.json');assert len(hashes)==127
 for name,h in hashes.items():assert hashlib.sha256((ROOT/'parent'/name).read_bytes()).hexdigest()==h,name
 print('PASS 127 unchanged scientific files from v3.17; includes 91 from v3.16 and 55 from v3.15')
 if len(sys.argv)==2:
  zpath=Path(sys.argv[1]);assert hashlib.sha256(zpath.read_bytes()).hexdigest()=='b3113320eb2afb37ff1efae617efebb3c4544bc50cf2e5e5bae157c5792b08e8'
  with zipfile.ZipFile(zpath) as z:
   for name in hashes:assert z.read(name)==(ROOT/'parent'/name).read_bytes()
  print('PASS exact final v3.17 ZIP and all 127 inherited byte strings')

if __name__=='__main__':main()
