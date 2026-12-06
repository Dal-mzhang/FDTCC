"""MiniSEED fixtures shared by the release regression suites."""
from pathlib import Path
import shutil
ROOT=Path(__file__).resolve().parents[1]
DEMO=ROOT/'Demo'
OPTIONS=['-B2/8','-C1/1/1','-W0.2/1.0/0.3/0.5/1.5/0.5','-D0.01/0.7/1/2','-G3/20/0.02/2']
def fixture(case,mode,fmt='mseed'):
    assert fmt=='mseed','This release accepts MiniSEED only'
    for folder in (['1','7'] if mode else ['20190704']):
        dest=case/'waves'/folder
        dest.mkdir(parents=True)
        from obspy import read,Stream
        stream=Stream()
        for path in sorted((DEMO/'waveforms/20190704').glob('*.mseed')):
            stream+=read(str(path),format='MSEED')
        stream.write(str(dest/'bundle.ms'),format='MSEED',encoding='FLOAT32',reclen=512)
if __name__=='__main__':
    import subprocess,sys
    raise SystemExit(subprocess.call([sys.executable,str(ROOT/'tests/test_release.py')]))
