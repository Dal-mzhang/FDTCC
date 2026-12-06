"""MiniSEED-only FDTCC input, validation, and in-memory C-kernel interface."""
import bisect
from collections import defaultdict
import ctypes as ct
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import threading

import numpy as np
from obspy import UTCDateTime, read

ROOT=Path(__file__).resolve().parents[1]
NUMBER=re.compile(r'[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?')

USAGE='FDTCC -F0|1 -B... -C... -W... -D... -G... station.dat ttdb.txt waveforms [enabled -C input paths]'

def numbers(text,count,label):
    fields=text.split('/')
    if len(fields)!=count:raise ValueError(f'{label} requires {count} slash-separated numbers')
    if not all(NUMBER.fullmatch(x) for x in fields):raise ValueError(f'Invalid numeric value in {label}')
    try:values=[float(x) for x in fields]
    except ValueError:raise ValueError(f'Invalid numeric value in {label}')
    if not all(math.isfinite(x) for x in values):raise ValueError(f'{label} values must be finite')
    return values

def parse(args):
    if len(args)<9:raise ValueError(USAGE)
    flags={x[:2]:x[2:] for x in args[:6]}
    if len(flags)!=6 or set(flags)!={'-F','-B','-C','-W','-D','-G'}:raise ValueError('Supply exactly the six FDTCC flags')
    if flags['-F'] not in ['0','1']:raise ValueError('-F must be 0 or 1')
    switches=flags['-C'].split('/')
    if len(switches)!=3 or any(x not in ['0','1'] for x in switches):raise ValueError('-C requires three 0/1 switches')
    if len(args)!=9+sum(x=='1' for x in switches):raise ValueError('Wrong number of paths for the -C switches')
    window=numbers(flags['-W'],6,'-W');delta,cc,snr,shift=numbers(flags['-D'],4,'-D')
    low,high=numbers(flags['-B'],2,'-B');grid=numbers(flags['-G'],4,'-G')
    if delta<=0 or not 0<=cc<=1 or shift<0:raise ValueError('-D requires delta > 0, correlation in [0,1], and maximum time difference >= 0')
    if min(window)<0 or window[0]+window[1]<=0 or window[3]+window[4]<=0:raise ValueError('-W requires nonnegative, nonempty phase windows')
    if (max(window[0]+window[1],window[3]+window[4])+2)/delta>10000000:raise ValueError('Analysis window exceeds 10 million samples')
    if (low,high)!=(-1.,-1.) and not 0<low<high<.5/delta:raise ValueError('-B must be -1/-1 or 0 < low < high < Nyquist')
    if grid[0]<=0 or grid[1]<0 or min(grid[2:])<=0:raise ValueError('-G ranges and spacings must be positive (depth range may be zero)')
    paths=[Path(x).resolve() for x in args[6:9]]
    explicit=iter(args[9:])
    paths += [Path(next(explicit) if x=='1' else name).resolve()
              for x,name in zip(switches,['event.sel','dt.ct','phase.dat'])]
    for i,path in enumerate(paths):
        if not (path.is_dir() if i==2 else path.is_file()):raise ValueError(f'Input not found: {path}')
    normalized=[f'-F{flags["-F"]}',f'-B{flags["-B"]}','-C1/1/1',f'-W{flags["-W"]}',f'-D{flags["-D"]}',f'-G{flags["-G"]}']
    return dict(flags=normalized,mode=int(flags['-F']),delta=delta,paths=list(map(str,paths)))

def lines(path):
    return [(i,row.split()) for i,row in enumerate(Path(path).read_text().splitlines(),1) if row.strip()]

def finite(fields,label):
    if not all(NUMBER.fullmatch(x) for x in fields):raise ValueError(f'Invalid numeric value in {label}')
    try:values=[float(x) for x in fields]
    except ValueError:raise ValueError(f'Invalid number in {label}')
    if not all(math.isfinite(x) for x in values):raise ValueError(f'Nonfinite value in {label}')
    return values

def event_id(value):
    if not re.fullmatch(r'[0-9]+',value) or not 1<=int(value)<=2147483647:raise ValueError(f'Invalid positive 32-bit event ID: {value}')
    return int(value)

def validate(job):
    station,table,waves,catalog,pairs,phases=map(Path,job['paths'])
    wanted=set();stations=set()
    for line,f in lines(station):
        if len(' '.join(f))>=98:raise ValueError(f'Station record too long at line {line}')
        if len(f)!=6:raise ValueError(f'Invalid station record at line {line}')
        lon,lat=finite(f[:2],'station coordinates');finite([f[5]],'station elevation')
        net,sta,channel=f[2:5]
        if not -180<=lon<=180 or not -90<=lat<=90:raise ValueError('Station coordinates outside valid range')
        if not re.fullmatch(r'[A-Za-z0-9_]{1,4}',net) or not re.fullmatch(r'[A-Za-z0-9_]{1,7}',sta) or not re.fullmatch(r'[A-Za-z0-9]{3}',channel):raise ValueError('Unsupported station/network/channel code')
        if sta in stations:raise ValueError(f'Duplicate or ambiguous station code: {sta}')
        stations.add(sta);wanted.update(f'{net}.{sta}.{channel[:2]}{c}' for c in 'ENZ')
    if not stations or len(stations)>120:raise ValueError('Station count must be 1..120')
    events={};folders={}
    for line,f in lines(catalog):
        if len(f)!=10 or not re.fullmatch(r'[0-9]{8}',f[0]) or not re.fullmatch(r'[0-9]{1,8}',f[1]):raise ValueError(f'Invalid event.sel record at line {line}')
        if len(' '.join(f))>=98:raise ValueError(f'Event record too long at line {line}')
        eid=event_id(f[-1])
        if eid in events:raise ValueError(f'Duplicate event ID {eid}')
        value=finite(f[2:9],'event catalog')
        if not -90<=value[0]<=90 or not -180<=value[1]<=180 or value[2]<0:raise ValueError('Invalid event coordinates or depth')
        clock=f[1].zfill(8)
        origin=UTCDateTime.strptime(f[0]+clock[:6],'%Y%m%d%H%M%S')+int(clock[6:])/100
        midnight=UTCDateTime.strptime(f[0],'%Y%m%d')
        events[eid]=origin
        folder=f[0] if job['mode']==0 else str(eid)
        folders[folder]=str(midnight if job['mode']==0 else origin)
    if not events or len(events)>30000:raise ValueError('Event count must be 1..30000')
    seen_pairs=set();has_pair=False
    for line,f in lines(pairs):
        if f[0]=='#':
            if len(f) not in [3,4]:raise ValueError(f'Invalid pair header at line {line}')
            a,b=map(event_id,f[1:3])
            if a not in events or b not in events:raise ValueError(f'Pair {a} {b} refers to an unknown event ID')
            if a==b:raise ValueError('An event cannot be paired with itself')
            if (a,b) in seen_pairs:raise ValueError(f'Duplicate event pair {a} {b}')
            seen_pairs.add((a,b));has_pair=True
        else:
            if not has_pair or len(f)!=5 or f[-1] not in ['P','S']:raise ValueError(f'Invalid pair observation at line {line}')
            finite(f[1:4],'pair observation')
    if len(seen_pairs)>1700000:raise ValueError('Too many event pairs')
    if not seen_pairs:raise ValueError('At least one event pair is required')
    current=None;observed={}
    for line,f in lines(phases):
        if f[0]=='#':
            if len(f)!=15:raise ValueError(f'Invalid phase header at line {line}')
            finite(f[1:-1],'phase header');current=event_id(f[-1])
        else:
            if current is None or len(f)!=4 or len(f[0])>7 or f[-1] not in ['P','S']:raise ValueError(f'Invalid phase pick at line {line}')
            travel,weight=finite(f[1:3],'phase pick')
            if not 0<travel<=172800:raise ValueError('Phase travel time must be positive and no greater than two days')
            key=(current,f[0],f[-1])
            if key in observed and observed[key]!=travel:raise ValueError(f'Conflicting duplicate phase pick: {key}')
            observed[key]=travel
    table_rows=0
    for line,f in lines(table):
        table_rows+=1
        if len(' '.join(f))>=298:raise ValueError(f'Travel-time table record too long at line {line}')
        if len(f)!=10:raise ValueError(f'Invalid travel-time table record at line {line}')
        finite(f[:8],'travel-time table')
        if max(map(len,f[8:]))>9:raise ValueError('Travel-time phase code is too long')
    if not 1<=table_rows<=100000:raise ValueError('Travel-time table must have 1..100000 rows')
    index={};inventory=[]
    for folder,reference in folders.items():
        directory=waves/folder
        if not directory.is_dir():continue
        physical=str(directory.resolve())
        if physical in index:continue
        owners={};groups=defaultdict(list)
        for path in sorted(directory.iterdir()):
            if not path.is_file() or path.name.startswith('.') or path.suffix.lower() in ['.txt','.xml','.json','.log']:continue
            try:stream=read(str(path),format='MSEED',headonly=True)
            except Exception as exc:raise ValueError(f'MiniSEED-only input: cannot decode {path.name}: {exc}') from exc
            selected=False
            for tr in stream:
                name='.'.join([tr.stats.network,tr.stats.station,tr.stats.channel])
                if name not in wanted:continue
                if name in owners and owners[name]!=tr.id:raise ValueError(f'Ambiguous location codes for {folder}/{name}')
                if abs(tr.stats.delta-job['delta'])>1e-5*job['delta']:raise ValueError(f'Incompatible sample interval for {tr.id}; resample explicitly before FDTCC')
                owners[name]=tr.id;selected=True
                resolved=str(path.resolve())
                if resolved not in groups[tr.id]:groups[tr.id].append(resolved)
            if selected:inventory.append(str(path.resolve()))
        index[physical]=dict(groups)
    if not any(index.values()):raise ValueError('No matching MiniSEED channels were found')
    job.update(folders={f:dict(directory=str((waves/f).resolve()),reference=t) for f,t in folders.items()},
               index=index,waveforms=sorted(set(inventory)))

class Waveforms:
    def __init__(self,job):
        self.job=job;self.cache={};self.lock=threading.RLock();self.windows=0;self.unavailable=0

    def load(self,directory):
        if directory in self.cache:return self.cache[directory]
        groups=self.job['index'].get(directory,{})
        parts=defaultdict(list)
        for path in sorted({p for paths in groups.values() for p in paths}):
            for tr in read(path,format='MSEED'):
                if tr.id in groups and path in groups[tr.id]:parts[tr.id].append(tr)
        channels={}
        for trace_id,traces in parts.items():
            traces.sort(key=lambda tr:tr.stats.starttime)
            start=traces[0].stats.starttime;rate=traces[0].stats.sampling_rate;segments=[]
            for tr in traces:
                raw_offset=(tr.stats.starttime-start)*rate;offset=round(raw_offset)
                if tr.stats.sampling_rate!=rate or abs(raw_offset-offset)>.01:raise ValueError(f'Conflicting sample rates or timing in {trace_id}')
                with np.errstate(over='ignore',invalid='ignore'):
                    data=np.asarray(tr.data,dtype=np.float32)
                if not np.isfinite(data).all():raise ValueError(f'Nonfinite or float32-overflow samples in {trace_id}')
                if not segments or offset>segments[-1][0]+len(segments[-1][1]):segments.append((offset,data))
                else:
                    previous,values=segments[-1];overlap=min(len(values)-(offset-previous),len(data))
                    if not np.array_equal(values[offset-previous:offset-previous+overlap],data[:overlap]):raise ValueError(f'Conflicting overlapping samples in {trace_id}')
                    if overlap<len(data):segments[-1]=(previous,np.concatenate([values,data[overlap:]]))
            net,sta,loc,channel=trace_id.split('.')
            channels[f'{net}.{sta}.{channel}']=(start,rate,segments,[s[0] for s in segments])
        self.cache[directory]=channels
        return channels

    def cut(self,name,begin,end):
        path=Path(name);folder=path.parent.name
        spec=self.job['folders'][folder]
        with self.lock:
            channel=self.load(spec['directory']).get(path.name)
            if channel is None:self.unavailable+=1;return None
            start,rate,segments,starts=channel
            reference=UTCDateTime(spec['reference'])
            first=round((begin-(start.ns-reference.ns)/1e9)*rate)
            count=round((end-begin)*rate)
            i=bisect.bisect_right(starts,first)-1
            if count<=0 or i<0:self.unavailable+=1;return None
            offset,data=segments[i];relative=first-offset
            if relative+count>len(data):self.unavailable+=1;return None
            self.windows+=1
            return np.ascontiguousarray(data[relative:relative+count],dtype=np.float32),1/rate

def worker(jobfile):
    job=json.loads(Path(jobfile).read_text());os.chdir(Path(jobfile).parent)
    library=ct.CDLL(job['library']);store=Waveforms(job);errors=[]
    library.fdtcc_alloc_samples.argtypes=[ct.c_int];library.fdtcc_alloc_samples.restype=ct.c_void_p
    reader_type=ct.CFUNCTYPE(ct.c_void_p,ct.c_char_p,ct.c_double,ct.c_double,ct.POINTER(ct.c_float),ct.POINTER(ct.c_int))
    @reader_type
    def reader(name,begin,end,delta_pointer,count_pointer):
        try:
            result=store.cut(name.decode(),begin,end)
            if result is None:return None
            data,interval=result;address=library.fdtcc_alloc_samples(len(data))
            if not address:raise MemoryError('Allocating an analysis window')
            ct.memmove(address,data.ctypes.data,data.nbytes)
            delta_pointer[0]=interval;count_pointer[0]=len(data)
            return address
        except Exception as exc:
            message=str(exc)
            if message not in errors:errors.append(message)
            return None
    library.fdtcc_set_reader.argtypes=[reader_type];library.fdtcc_set_reader(reader)
    library.fdtcc_main.argtypes=[ct.c_int,ct.POINTER(ct.c_char_p)];library.fdtcc_main.restype=ct.c_int
    args=['FDTCC',*job['flags'],'stations','table','waves','event.sel','dt.ct','phase.dat']
    encoded=[s.encode() for s in args];argv=(ct.c_char_p*(len(args)+1))(*encoded,None)
    status=library.fdtcc_main(len(args),argv)
    if errors:raise ValueError('; '.join(sorted(set(errors))))
    if status:return status
    measurements=0
    for line,f in lines('dt.cc'):
        if f[0]=='#':continue
        if len(f)!=4 or f[-1] not in ['P','S']:raise ValueError('Invalid kernel output')
        difference,cc=finite(f[1:3],'kernel output')
        if not 0<cc<=1.000001:raise ValueError('Invalid correlation in kernel output')
        measurements+=1
    report=dict(input_format='MiniSEED 2',sac_files_read=0,sac_files_written=0,
        waveform_files=job['waveforms'],waveform_window_reads=store.windows,
        unavailable_windows=store.unavailable,phase_measurements=measurements,
        flags=job['flags'],sample_interval_seconds=job['delta'])
    Path('run_report.json').write_text(json.dumps(report,indent=2)+'\n')
    return 0

def atomic_copy(source,destination):
    with tempfile.NamedTemporaryFile(dir=destination.parent,prefix='.fdtcc-',delete=False) as out:
        pending=Path(out.name)
        try:
            with source.open('rb') as inp:shutil.copyfileobj(inp,out)
            out.flush();os.fsync(out.fileno());out.close();os.replace(pending,destination)
        finally:pending.unlink(missing_ok=True)

def run(args):
    if args in [['--help'],['-h']]:print(USAGE+'\nMiniSEED 2 input only; no waveform conversion or SAC staging.');return 0
    job=parse(args);validate(job)
    suffix='dylib' if sys.platform=='darwin' else 'so'
    library=ROOT/f'bin/libfdtcc.{suffix}'
    if not library.is_file():raise ValueError('Build the kernel library first: make -C src')
    job['library']=str(library)
    destination=Path.cwd()
    for name in ['dt.cc','dt.cc.json']:
        if (destination/name).exists() and not (destination/name).is_file():
            raise ValueError(f'Output path is not a regular file: {destination/name}')
    with tempfile.TemporaryDirectory(prefix='fdtcc-') as directory:
        case=Path(directory)
        for alias,index in [('stations',0),('table',1),('event.sel',3),('dt.ct',4),('phase.dat',5)]:shutil.copy2(job['paths'][index],case/alias)
        jobfile=case/'job.json';jobfile.write_text(json.dumps(job))
        result=subprocess.run([sys.executable,str(Path(__file__).resolve()),'--worker',str(jobfile)])
        if result.returncode:return result.returncode if result.returncode>0 else 1
        atomic_copy(case/'dt.cc',destination/'dt.cc')
        atomic_copy(case/'run_report.json',destination/'dt.cc.json')
    return 0

def main(args=None):
    try:
        args=sys.argv[1:] if args is None else args
        return worker(args[1]) if args[:1]==['--worker'] else run(args)
    except (OSError,ValueError,MemoryError) as exc:
        print(f'FDTCC: {exc}',file=sys.stderr);return 1

if __name__=='__main__':raise SystemExit(main())
