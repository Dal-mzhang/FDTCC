"""Additional independent end-to-end checks for the FDTCC release candidate."""
from pathlib import Path
import contextlib
import hashlib
import importlib.util
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time

ROOT=Path(__file__).resolve().parents[1]
CANDIDATE=ROOT
os.environ.setdefault('OMP_NUM_THREADS','2')
import numpy as np
from obspy import Stream,Trace,UTCDateTime,read

spec=importlib.util.spec_from_file_location('format_fixtures',CANDIDATE/'tests/formats.py')
fixtures=importlib.util.module_from_spec(spec);spec.loader.exec_module(fixtures)
@contextlib.contextmanager
def fixture(mode=1):
    with tempfile.TemporaryDirectory(prefix='extra-',dir=None) as tmp:
        case=Path(tmp)
        fixtures.fixture(case,mode,'mseed')
        for name in ['station.dat','event.sel','dt.ct','hypoDD.pha']:
            shutil.copy2(CANDIDATE/'Demo'/name,case/name)
        (case/'ttdb.txt').symlink_to(CANDIDATE/'Demo/tt_db/ttdb.txt')
        yield case

def command(case,mode=1,flags=None,exe=None):
    args=[f'-F{mode}',*fixtures.OPTIONS]
    for flag,value in (flags or {}).items():
        args=[value if x.startswith(flag) else x for x in args]
    return [sys.executable,str(exe or CANDIDATE/'bin/FDTCC'),*args,
        'station.dat','ttdb.txt','waves','event.sel','dt.ct','hypoDD.pha']

def invoke(case,mode=1,flags=None,exe=None,threads=2):
    return subprocess.run(command(case,mode,flags,exe),cwd=case,
        env={**os.environ,'OMP_NUM_THREADS':str(threads)},text=True,capture_output=True,timeout=20)

def success(case,**kw):
    proc=invoke(case,**kw)
    assert proc.returncode==0,proc.stderr[-3000:]
    return (case/'dt.cc').read_bytes()

def negative(name,flags=None,mutate=None,mode=1,asan=False):
    with fixture(mode) as case:
        if mutate:mutate(case)
        sentinel=b'previous valid dt.cc must survive\n'
        (case/'dt.cc').write_bytes(sentinel)
        proc=invoke(case,mode=mode,flags=flags,exe=None)
        assert proc.returncode!=0,f'Invalid input accepted with status 0. stderr={proc.stderr[-700:]}'
        assert (case/'dt.cc').read_bytes()==sentinel,'Failed run changed prior dt.cc'
        assert 'AddressSanitizer' not in proc.stderr and 'runtime error:' not in proc.stderr,proc.stderr[-2500:]
        return dict(returncode=proc.returncode,message=proc.stderr[-450:])

def demo(mode,threads):
    with tempfile.TemporaryDirectory(prefix='demo with spaces-',dir=None) as tmp:
        proc=subprocess.run([sys.executable,str(CANDIDATE/'Demo/runFDTCC.py'),
            '--mode',str(mode),'--threads',str(threads),'--output-dir',tmp],
            cwd=ROOT,env=os.environ,text=True,capture_output=True,timeout=20)
        assert proc.returncode==0,proc.stderr
        assert (Path(tmp)/'dt.cc').read_bytes()==(CANDIDATE/'Demo/dt.cc').read_bytes()
        return dict(mode=mode,threads=threads,reference_match=True)

def demo_invalid():
    for options in [['--mode','9'],['--threads','0'],['--waveforms',str(ROOT/'absent')]]:
        proc=subprocess.run([sys.executable,str(CANDIDATE/'Demo/runFDTCC.py'),*options],
            cwd=ROOT,env=os.environ,text=True,capture_output=True,timeout=10)
        assert proc.returncode==2,(options,proc.stderr)
    with tempfile.TemporaryDirectory(dir=None) as tmp:
        dest=Path(tmp)/'not-created'
        proc=subprocess.run([sys.executable,str(CANDIDATE/'Demo/runFDTCC.py'),
            '--dry-run','--output-dir',str(dest)],cwd=ROOT,env=os.environ,capture_output=True)
        assert proc.returncode==0 and not dest.exists()

def order_invariance():
    with fixture() as case:
        baseline=success(case)
        path=case/'event.sel';path.write_text('\n'.join(reversed(path.read_text().splitlines()))+'\n')
        blocks=[]
        for line in (case/'hypoDD.pha').read_text().splitlines():
            if line.startswith('#'):blocks.append([line])
            else:blocks[-1].append(line)
        (case/'hypoDD.pha').write_text('\n'.join(line for block in reversed(blocks)
            for line in [block[0],*reversed(block[1:])])+'\n')
        for threads in [1,2,4]:assert success(case,threads=threads)==baseline

def overlap_identical():
    with fixture() as case:
        baseline=success(case)
        p=case/'waves/7/bundle.ms';stream=read(str(p));tr=stream[0].copy()
        tr.data=tr.data[100:700].copy();tr.stats.starttime+=100*tr.stats.delta
        Stream([tr]).write(str(p.with_name('identical_overlap.ms')),format='MSEED')
        assert success(case)==baseline

def mismatch_grid(case):
    p=case/'waves/7/bundle.ms';stream=read(str(p));tr=stream[0].copy()
    tr.data=tr.data[500:].copy();tr.stats.starttime+=500*tr.stats.delta+.005
    Stream([tr]).write(str(p.with_name('offgrid.ms')),format='MSEED')

def mismatch_rate(case):
    p=case/'waves/7/bundle.ms';tr=read(str(p))[0].copy();tr.stats.sampling_rate=80
    Stream([tr]).write(str(p.with_name('wrongrate.ms')),format='MSEED')

def change_catalog(case,duplicate=False):
    p=case/'event.sel';lines=p.read_text().splitlines()
    p.write_text('\n'.join([*lines,lines[0]])+'\n' if duplicate else '\n'.join(lines)+'\n')

def nan_table(case):
    p=case/'ttdb.txt';rows=p.read_text().splitlines();p.unlink()
    p.write_text('\n'.join(' '.join([*f[:2],'nan',*f[3:]]) for row in rows if (f:=row.split()))+'\n')
    phase=case/'hypoDD.pha'
    phase.write_text('\n'.join(row for row in phase.read_text().splitlines() if row.startswith('#'))+'\n')

def synthetic(mode,delta,p_shift,s_shift,components='ENZ',flip=False,
              encoding='FLOAT32',amplitude_scale=1.,band='-1/-1',reverse=False):
    with tempfile.TemporaryDirectory(prefix='synthetic-',dir=None) as tmp:
        case=Path(tmp);(case/'waves').mkdir()
        origins=[UTCDateTime('2019-07-04T23:59:40'),UTCDateTime('2019-07-05T00:00:20')]
        (case/'station.dat').write_text('-117.5057 35.7091 XX TEST HHZ 0\n')
        (case/'ttdb.txt').symlink_to(CANDIDATE/'Demo/tt_db/ttdb.txt')
        catalog=[];phases=[]
        for index,(eid,origin) in enumerate(zip([101,9001],origins)):
            catalog.append(f'{origin.strftime("%Y%m%d")} {origin.strftime("%H%M%S")}00 35.7091 -117.5057 10 0 0 0 0 {eid}')
            phases.extend([f'# {origin.year} {origin.month} {origin.day} {origin.hour} {origin.minute} {origin.second} 35.7091 -117.5057 10 0 0 0 0 {eid}',
                           'TEST 3 1 P','TEST 8 1 S'])
            folder=case/'waves'/(str(eid) if mode else origin.strftime('%Y%m%d'));folder.mkdir(exist_ok=True)
            streams=Stream()
            for comp in components:
                data=np.full(round(20/delta)+1,.001,dtype=np.float32)
                offsets=[0,0] if index==0 else [p_shift,s_shift]
                data[round((5+3+.4+offsets[0])/delta)]=10
                data[round((5+8+.6+offsets[1])/delta)]=10
                if index and flip:data=-data
                data=np.asarray(data*amplitude_scale,dtype=np.float64 if encoding=='FLOAT64' else np.float32)
                if encoding in ['STEIM1','STEIM2','INT32']:data=np.rint(data*1000).astype(np.int32)
                tr=Trace(data,header=dict(network='XX',station='TEST',channel='HH'+comp,
                    delta=delta,starttime=origin-5))
                streams+=tr
            streams.write(str(folder/'native.ms'),format='MSEED',encoding=encoding,reclen=512)
        (case/'event.sel').write_text('\n'.join(catalog)+'\n')
        (case/'hypoDD.pha').write_text('\n'.join(phases)+'\n')
        (case/'dt.ct').write_text(('# 9001 101' if reverse else '# 101 9001')+'\nTEST 3 3 1 P\nTEST 8 8 1 S\n')
        body=success(case,mode=mode,flags={'-B':f'-B{band}','-D':f'-D{delta}/0.5/1/2'})
        actual={f[-1]:float(f[1]) for row in body.decode().splitlines() if (f:=row.split())[0]!='#'}
        expected={'P':-p_shift,'S':-s_shift}
        if reverse:expected={k:-v for k,v in expected.items()}
        if 'Z' not in components:expected.pop('P')
        assert actual.keys()==expected.keys(),(actual,expected)
        assert all(abs(actual[k]-expected[k])<=delta/2+.00011 for k in expected),(actual,expected)
        return dict(mode=mode,sample_interval=delta,expected=expected,actual=actual,polarity_reversed=flip,
                    encoding=encoding,amplitude_scale=amplitude_scale,bandpass=band,pair_reversed=reverse)
