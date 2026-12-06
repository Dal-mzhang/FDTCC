"""Portable MiniSEED-only release tests. Run with the active ObsPy interpreter."""
import argparse
import concurrent.futures
import itertools
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time
import traceback

import numpy as np
from obspy import read,Stream
import support as s

ROOT=s.ROOT

def bundle(case):return case/'waves/7/bundle.ms'

def split_and_gap(cut,gap,retained):
    with s.fixture() as case:
        baseline=s.success(case);path=bundle(case);stream=read(str(path),format='MSEED')
        tr=stream.select(station='B918',channel='EHZ')[0];others=stream.copy();others.remove(others.select(id=tr.id)[0])
        if not retained:
            from obspy import UTCDateTime
            origin=UTCDateTime('2019-07-04T17:09:20.20')
            cut=round((origin+4.6652-tr.stats.starttime)*tr.stats.sampling_rate)-3
        def section(start,stop):
            part=tr.copy();part.data=part.data[start:stop].copy();part.stats.starttime+=start*part.stats.delta;return part
        (others+section(0,cut)).write(str(path),format='MSEED',reclen=512)
        section(cut+gap,len(tr)).write(str(path.with_name('part2.ms')),format='MSEED',reclen=512)
        result=s.success(case)
        filtered=b''.join(row for row in baseline.splitlines(keepends=True)
            if not (row.split()[0]==b'B918' and row.split()[-1]==b'P'))
        assert result==(baseline if retained else filtered),(cut,gap,result,baseline)

def negative_mutation(kind):
    def mutate(case):
        if kind=='location':
            tr=read(str(bundle(case)),format='MSEED')[0].copy();tr.stats.location='02'
            tr.write(str(bundle(case).with_name('other_location.ms')),format='MSEED')
        elif kind=='overlap':
            tr=read(str(bundle(case)),format='MSEED')[0].copy();tr.data=tr.data+1
            tr.write(str(bundle(case).with_name('bad_overlap.ms')),format='MSEED')
        elif kind=='nonfinite_samples':
            stream=read(str(bundle(case)),format='MSEED');stream[0].data[1200]=np.nan
            stream.write(str(bundle(case)),format='MSEED',encoding='FLOAT32')
        elif kind=='corrupt_file':(bundle(case).with_name('bad.mseed')).write_bytes(b'not a MiniSEED record')
        elif kind=='duplicate_station':
            p=case/'station.dat';p.write_text(p.read_text()+p.read_text().splitlines()[0]+'\n')
        elif kind=='duplicate_phase':
            p=case/'hypoDD.pha';p.write_text(p.read_text()+'B918 999 1 P\nB918 998 1 P\n')
        elif kind=='self_pair':(case/'dt.ct').write_text('# 1 1\n')
        elif kind=='empty_pairs':(case/'dt.ct').write_text('')
        elif kind=='ascii_numeric_underscore':
            p=case/'station.dat';p.write_text(p.read_text().replace('0.908','0.9_08'))
        elif kind=='sac_file':
            # Fake non-MiniSEED bytes ensure no format auto-detection fallback.
            (bundle(case).with_name('forbidden.sac')).write_bytes(bytes(632))
        elif kind=='truncated_file':
            p=bundle(case);p.write_bytes(p.read_bytes()[:40])
        else:raise ValueError(kind)
    return s.negative(kind,mutate=mutate)

def defaults_and_switches():
    with s.fixture() as case:
        reference=s.success(case)
        (case/'phase.dat').write_bytes((case/'hypoDD.pha').read_bytes())
        for bits in itertools.product([0,1],repeat=3):
            opts=[x for x in s.fixtures.OPTIONS if not x.startswith('-C')]
            args=[sys.executable,str(ROOT/'bin/FDTCC'),'-F1',*opts,'-C'+'/'.join(map(str,bits)),
                  'station.dat','ttdb.txt','waves']
            args += [name for use,name in zip(bits,['event.sel','dt.ct','phase.dat']) if use]
            proc=subprocess.run(args,cwd=case,capture_output=True,text=True,timeout=20)
            assert proc.returncode==0,(bits,proc.stderr)
            assert (case/'dt.cc').read_bytes()==reference

def absolute_paths_with_spaces():
    with s.fixture() as case:
        expected=s.success(case)
        with tempfile.TemporaryDirectory(prefix='FDTCC path with spaces ') as directory:
            dest=Path(directory)/('long path '+('x'*90));shutil.copytree(case,dest)
            args=s.command(dest)
            args[-6:]=[str(dest/x) for x in ['station.dat','ttdb.txt','waves','event.sel','dt.ct','hypoDD.pha']]
            proc=subprocess.run(args,cwd=dest,capture_output=True,text=True,timeout=20)
            assert proc.returncode==0,proc.stderr
            assert (dest/'dt.cc').read_bytes()==expected

def parallel_runs():
    with s.fixture() as a,s.fixture() as b:
        with concurrent.futures.ThreadPoolExecutor(2) as pool:
            results=list(pool.map(s.success,[a,b]))
        assert results[0]==results[1]==(ROOT/'Demo/dt.cc').read_bytes()

def no_waveform_staging():
    with s.fixture() as case:
        temp=case/'tmp';temp.mkdir()
        proc=subprocess.run(s.command(case),cwd=case,capture_output=True,text=True,
            env={**os.environ,'TMPDIR':str(temp),'OMP_NUM_THREADS':'2'},timeout=20)
        assert proc.returncode==0,proc.stderr
        assert not list(temp.glob('fdtcc-*')),'FDTCC processing directory was not cleaned'
        report=json.loads((case/'dt.cc.json').read_text())
        assert report['input_format']=='MiniSEED 2' and report['sac_files_read']==report['sac_files_written']==0
        assert len(report['waveform_files'])==2
        source=(ROOT/'python/fdtcc.py').read_text()
        assert 'SACTrace' not in source and "format='MSEED'" in source
        assert all(p.suffix.lower() not in ['.sac'] for p in case.rglob('*'))

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--report',type=Path,help='optional JSON results file')
    args=parser.parse_args();records=[]
    def check(name,fn):
        started=time.monotonic()
        try:
            details=fn();record=dict(name=name,passed=True,details=details)
        except Exception:
            record=dict(name=name,passed=False,error=traceback.format_exc())
        record['seconds']=round(time.monotonic()-started,3);records.append(record)
        print(('PASS ' if record['passed'] else 'FAIL ')+name,flush=True)
        if not record['passed']:print(record['error'],flush=True)
    for mode in [0,1]:
        for threads in [1,4]:check(f'python_demo_mode{mode}_threads{threads}',lambda m=mode,t=threads:s.demo(m,t))
    check('demo_invalid_arguments_and_dry_run',s.demo_invalid)
    check('catalog_phase_order_and_thread_invariance',s.order_invariance)
    check('identical_partial_overlap',s.overlap_identical)
    for cut,gap,retained in [(2000,0,True),(2000,1,True),(965,15,False)]:
        check(f'split_cut{cut}_gap{gap}',lambda c=cut,g=gap,r=retained:split_and_gap(c,g,r))
    negatives={
      'incomplete_window':{'-W':'-W0.2/1'},'incomplete_thresholds':{'-D':'-D0.01/0.7'},
      'nan_threshold':{'-D':'-D0.01/nan/1/2'},'correlation_above_one':{'-D':'-D0.01/1.2/1/2'},
      'negative_max_time':{'-D':'-D0.01/0.7/1/-2'},'reversed_bandpass':{'-B':'-B8/2'},
      'bandpass_nyquist':{'-B':'-B2/50'},'mixed_disabled_bandpass':{'-B':'-B-1/8'},
      'nan_bandpass':{'-B':'-Bnan/8'},'trailing_option_junk':{'-W':'-W0.2/1/0.3/0.5/1.5/0.5junk'},
      'underscore_option':{'-D':'-D0.0_1/0.7/1/2'},'zero_interval':{'-D':'-D0/0.7/1/2'},
      'wrong_grid_spacing':{'-G':'-G3/20/0.03/2'}}
    for name,flags in negatives.items():check(name,lambda n=name,f=flags:s.negative(n,flags=f))
    for kind in ['location','overlap','nonfinite_samples','corrupt_file','duplicate_station',
                 'duplicate_phase','self_pair','empty_pairs','ascii_numeric_underscore','sac_file','truncated_file']:
        check(kind,lambda k=kind:negative_mutation(k))
    check('off_sample_grid',lambda:s.negative('offgrid',mutate=s.mismatch_grid))
    check('conflicting_sample_rates',lambda:s.negative('rate',mutate=s.mismatch_rate))
    check('duplicate_catalog_id',lambda:s.negative('duplicate',mode=0,mutate=lambda c:s.change_catalog(c,True)))
    check('unknown_pair_id',lambda:s.negative('unknown',mutate=lambda c:(c/'dt.ct').write_text('# 101 7\n')))
    check('nonfinite_travel_times',lambda:s.negative('table',mutate=s.nan_table))
    for mode in [0,1]:
        for delta in [.001,.002,.004,.005,.01,.02]:check(f'midnight_timing_mode{mode}_delta{delta}',lambda m=mode,d=delta:s.synthetic(m,d,.02,-.04))
        for encoding in ['STEIM1','STEIM2','INT32','FLOAT32','FLOAT64']:check(f'encoding_{encoding}_mode{mode}',lambda m=mode,e=encoding:s.synthetic(m,.01,.02,-.04,encoding=e))
        for scale in [1e-25,1e25]:check(f'amplitude_{scale}_mode{mode}',lambda m=mode,a=scale:s.synthetic(m,.01,.02,-.04,amplitude_scale=a))
        for label,opts in [('filtered',dict(band='2/8')),('reversed_pair',dict(reverse=True)),
                           ('reversed_polarity',dict(flip=True)),('Z_only',dict(components='Z'))]:
            check(f'{label}_mode{mode}',lambda m=mode,o=opts:s.synthetic(m,.01,.02,-.04,**o))
        check(f'lag_endpoints_mode{mode}',lambda m=mode:s.synthetic(m,.01,.3,-.5))
        check(f'fractional_lag_mode{mode}',lambda m=mode:s.synthetic(m,.01,.025,-.035))
    check('all_C_switch_combinations',defaults_and_switches)
    check('long_paths_and_spaces',absolute_paths_with_spaces)
    check('simultaneous_runs',parallel_runs)
    check('no_SAC_staging_and_temp_cleanup',no_waveform_staging)
    report=dict(tests=len(records),passed=sum(r['passed'] for r in records),
                failed=sum(not r['passed'] for r in records),results=records)
    if args.report:args.report.write_text(json.dumps(report,indent=2)+'\n')
    print(f'{report["passed"]}/{report["tests"]} checks passed.',flush=True)
    return bool(report['failed'])

if __name__=='__main__':raise SystemExit(main())
