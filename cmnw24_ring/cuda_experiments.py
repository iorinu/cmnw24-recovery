"""CUDA 実験の資源検査、少量進捗、実寸 pilot。secret 配列は保存しない。"""
from __future__ import annotations

import copy
import json
import math
import os
from pathlib import Path
import platform
import time

from .experiments import budget, peak_rss_bytes, TimeBudget, MemoryBudget
from .params import ADJUSTED_TABLE4, TABLE4, adjustment_info

ROOT = Path(__file__).resolve().parent.parent


def memory_plan(p, sessions):
    d=p.d; dm=p.dims(); unit=d*8; K=p.r0*p.r1
    a=(p.n*dm['A1'][1]+p.n*dm['A2'][1])*unit
    witness=(dm['s1']+dm['s2']+dm['f'])*unit
    rhs=sessions*(dm['y1']+dm['y2'])*unit
    small=sessions*(dm['gamma']+dm['v0']+dm['v1']+p.r0+p.r1)*unit+sessions*(p.l*p.lam+dm['p'])*8
    inverse=sessions*(K+sessions)*unit
    P=p.lam*dm['P'][1]
    # 通常の真値と復元結果の同居、入力/転送タイル、allocator の余裕を含む保守的モデル。
    gpu=witness+2*a+max(3*inverse,
                         2*dm['s2']*unit+2*dm['f']*unit)+256*2**20
    # driver/JIT/pinned staging のホスト側 RSS も見込む（L12 実測で 512 MiB では不足した）。
    host=rhs+small+2*a+3*(dm['s1']+dm['s2']+dm['f'])*unit+inverse+2*P+1024*2**20
    return dict(host_peak_bytes=host,gpu_peak_bytes=gpu,packed_A_bytes=a,witness_bytes=witness,
                observation_rhs_bytes=rhs,projection_one_session_bytes=P,augmented_inverse_bytes=inverse,
                host_fixed_reserve_bytes=1024*2**20,
                memory_model='conservative-live-arrays; allocator pool capped separately; soft host RSS cap')


def validate_run(p,sessions,seconds,mem_gb,gpu_gb):
    p.require_capacity()
    if not all(p.checks().values()):raise ValueError('パラメータ条件が不成立')
    if sessions<1 or not all(math.isfinite(x) and x>0 for x in (seconds,mem_gb,gpu_gb)):
        raise ValueError('sessions と資源上限は正値が必要')
    plan=memory_plan(p,sessions)
    if plan['host_peak_bytes']>mem_gb*2**30:raise ValueError(f'host 予測が上限を超える: {plan}')
    if plan['gpu_peak_bytes']>gpu_gb*2**30:raise ValueError(f'GPU 予測が上限を超える: {plan}')
    return plan


def validate_scale_counts(K,sessions,extra):
    """full scale は計数下界以上を計画し、extra の負値を拒否する。"""
    if type(extra) is not int or extra < 0:
        raise ValueError('recovery validation: extra は非負整数')
    if type(sessions) is not int or sessions<K:
        raise ValueError('recovery validation: sessions が計数下界 K 未満')
    if sessions!=K+extra:
        raise ValueError('recovery validation: planned sessions と extra が不一致')
    return sessions


def validate_recovery_runs(runs):
    """scale の期待される partial/full 行と全自己検査を厳格に照合。"""
    expected=('below_r0','below_r0r1','exactly_r0r1','all_plus_tampered')
    def reject(message):
        raise ValueError(f'recovery validation: {message}')
    if tuple(r.get('name') for r in runs)!=expected:
        reject(f'run cases/order must be {expected}')
    def layer(r,name,status,consistent=None):
        item=r.get('layers',{}).get(name,{})
        if item.get('status')!=status:reject(f"{r['name']} {name} status must be {status}")
        if consistent is not None and item.get('consistent') is not consistent:
            reject(f"{r['name']} {name} consistency must be {consistent}")
    below,partial,exact,tampered=runs
    if below.get('status')!='rank_deficient' or any(below.get('truth',{}).get(k) is not None for k in ('s1','s2','f')):
        reject('below_r0 must be rank_deficient with s1/s2/f absent')
    layer(below,'s1','rank_deficient');layer(below,'s2','rank_deficient')
    if below.get('rejected')!=[]:reject('below_r0 unexpectedly rejected transcripts')
    if partial.get('status')!='rank_deficient' or partial.get('truth',{}).get('s1') is not True:
        reject('below_r0r1 must retain correct recovered s1')
    if partial.get('truth',{}).get('s2') is not None or partial.get('truth',{}).get('f') is not None:
        reject('below_r0r1 must not report s2/f')
    layer(partial,'s1','recovered',True);layer(partial,'s2','rank_deficient')
    if set(partial.get('checks',{}))!={'s1_digits_in_0_delta','t_matches'} or not all(
            value is True for value in partial['checks'].values()):
        reject('below_r0r1 s1 digit/t checks must both pass')
    if partial.get('rejected')!=[]:reject('below_r0r1 unexpectedly rejected transcripts')
    for r,expected_rejected in ((exact,[]),(tampered,[0])):
        if r.get('status')!='recovered':reject(f"{r['name']} status must be recovered")
        if any(r.get('truth',{}).get(k) is not True for k in ('s1','s2','f')):
            reject(f"{r['name']} s1/s2/f must all match truth")
        if set(r.get('checks',{}))!=set(('s1_digits_in_0_delta','t_matches','s2_digits_in_0_delta',
                                          'u_matches','padding_zero','A2_relation','transcripts_reproduced')):
            reject(f"{r['name']} must contain all seven self-checks")
        if not all(value is True for value in r['checks'].values()):
            reject(f"{r['name']} has a failed self-check")
        layer(r,'s1','recovered',True);layer(r,'s2','recovered',True)
        if r.get('rejected')!=expected_rejected:
            reject(f"{r['name']} rejected must equal {expected_rejected}")
    return None


def table5_legacy_gate_rows(runs):
    """Table5 bridge checks を検証し、legacy gate に渡せる行（bridge key を除いた複製）を返す。

    legacy gate は checks が 7 項目と完全一致することを要求するため、派生実験が足した
    bridge check を含む行はそのままでは渡せない。この関数は「追加 check を検証して取り除く」
    だけを担い、legacy gate 自体は呼ばない。legacy gate の適用は apply_full_gates が
    無条件に行う（呼び出し側が legacy gate を呼び忘れても成功にならないようにするため）。
    """
    if not isinstance(runs, (list, tuple)):
        raise ValueError('Table5 recovery validation: runs must be a sequence')
    legacy = copy.deepcopy(list(runs))
    bridge_keys = {'bridge_public', 'bridge_statement_binding'}
    legacy_keys = {'s1_digits_in_0_delta', 't_matches', 's2_digits_in_0_delta',
                   'u_matches', 'padding_zero', 'A2_relation', 'transcripts_reproduced'}
    for original, row in zip(runs, legacy):
        checks = original.get('checks', {})
        if original.get('name') in ('exactly_r0r1', 'all_plus_tampered'):
            if any(checks.get(key) is not True for key in bridge_keys):
                raise ValueError('Table5 recovery validation: bridge checks must be explicitly true')
        row['checks'] = {key: value for key, value in checks.items() if key not in bridge_keys}
        if any(key not in legacy_keys and value is not True for key, value in checks.items()):
            raise ValueError('Table5 recovery validation: unexpected failed check')
    return legacy


def validate_table5_recovery_runs(runs):
    """Table5 bridge checksを追加し、legacy recovery gateも厳密に適用する。"""
    validate_recovery_runs(table5_legacy_gate_rows(runs))


def _check_rows_only_narrowed(rows, legacy_rows):
    """正規化が「追加 check キーの削除」だけに留まっているかを元の行と突き合わせる。

    正規化関数は呼び出し側から渡されるので、これを検査しないと「全部 True の行を作って返す」
    正規化で legacy gate を実質無効化できてしまう。gate の判定材料（name/status/layers/
    truth/rejected と残した check の値）が元の行と一致することを要求し、正規化にできることを
    キーの削除だけに限定する。
    """
    def reject(message):
        raise ValueError(f'recovery validation: {message}')
    if not isinstance(legacy_rows, (list, tuple)) or len(legacy_rows) != len(rows):
        reject('normalized gate rows must keep every run')
    for original, row in zip(rows, legacy_rows):
        for key in ('name', 'status', 'layers', 'truth', 'rejected'):
            if row.get(key) != original.get(key):
                reject(f'normalized gate rows must not change {key}')
        checks = original.get('checks', {})
        if any(key not in checks or checks[key] != value
               for key, value in row.get('checks', {}).items()):
            reject('normalized gate rows must not alter check values')


def apply_full_gates(result, stmt, transcripts, engine, *,
                     normalize_gate_rows=None, extra_full_gate=None):
    """full run の成功 gate をまとめて適用する。legacy gate は callback の有無に関わらず走る。

    以前は extra_full_gate がある場合に legacy gate の呼び出しを callback 側に任せていたため、
    legacy gate を呼ばない callback を渡すと 7 項目の自己検査・status・truth・rejected の
    照合がすべて黙って飛んだまま full 成功が立つ（fail-open）構造だった。ここで legacy gate を
    無条件に実行し、追加 gate はその後に重ねるだけにする。
    """
    rows = result['recover_runs']
    legacy_rows = normalize_gate_rows(rows) if normalize_gate_rows else rows
    if normalize_gate_rows:
        _check_rows_only_narrowed(rows, legacy_rows)
    validate_recovery_runs(legacy_rows)
    if extra_full_gate:
        extra_full_gate(result, stmt, transcripts, engine)
    return None


class Progress:
    """出力を最初に排他的に作成。JSONL は段階ごと flush、最終 JSON は今回作った inode のみ更新。"""
    def __init__(self,path):
        self.path=Path(path).resolve()
        self.log_path=Path(str(self.path)+'.progress.jsonl')
        if ROOT not in self.path.parents or not self.path.parent.is_dir():
            raise ValueError('出力はリポジトリ内の存在するディレクトリが必要')
        if self.path.exists() or self.log_path.exists():raise ValueError('既存出力は上書きしない')
        self.file=self.path.open('x',encoding='utf-8')
        self.log=self.log_path.open('x',encoding='utf-8')
        self.started=time.perf_counter();self.engine=None
        self.gpu_peak_used=0;self.gpu_peak_pool=0
        self.finish({'completed':False,'phase':'initialized','progress':self.log_path.name})
        self.event('initialized')

    def event(self,phase,**values):
        if self.engine:
            self.engine.sync()
            pool=self.engine.cp.get_default_memory_pool()
            values.update(gpu_used_bytes=pool.used_bytes(),gpu_pool_bytes=pool.total_bytes())
            self.gpu_peak_used=max(self.gpu_peak_used,pool.used_bytes())
            self.gpu_peak_pool=max(self.gpu_peak_pool,pool.total_bytes())
        entry=dict(phase=phase,elapsed_s=round(time.perf_counter()-self.started,6),
                   peak_rss_bytes=peak_rss_bytes(),**values)
        self.log.write(json.dumps(entry,ensure_ascii=False)+'\n');self.log.flush()
        os.fsync(self.log.fileno())
        print(json.dumps(entry,ensure_ascii=False),flush=True)

    def finish(self,result):
        self.file.seek(0);self.file.truncate()
        json.dump(result,self.file,ensure_ascii=False,indent=1)
        self.file.flush();os.fsync(self.file.fileno())

    def close(self):
        self.log.close();self.file.close()


def benchmark(e,seed=412):
    """JIT を含まない warmup 後の GPU 時間と転送込み時間、独立 CPU oracle の比較。"""
    import numpy as np
    p=e.p; rng=np.random.Generator(np.random.PCG64(seed))
    a=rng.integers(0,p.q,size=(8,32,p.d),dtype=np.uint64)
    b=rng.integers(0,p.q,size=(32,8,p.d),dtype=np.uint64)
    da,db=e.dev(a),e.dev(b)
    e.mm(da,db);e.sync()
    t=time.perf_counter();got=e.mm(da,db);e.sync();gpu=time.perf_counter()-t
    t=time.perf_counter();actual=e.cpu(e.mm(a,b));transfer=time.perf_counter()-t
    expected=np.empty((8,8,p.d),dtype=np.uint64)
    t=time.perf_counter()
    for i in range(8):
        for j in range(8):expected[i,j]=e.R.dot(a[i].tolist(),b[:,j].tolist())
    cpu=time.perf_counter()-t
    if not np.array_equal(actual,expected):raise ArithmeticError('warmup CPU/GPU 比較が不一致')
    return dict(shape=[8,32,8,p.d],exact_equal=True,cpu_s=cpu,gpu_resident_s=gpu,
                gpu_including_transfer_s=transfer,resident_speedup=cpu/gpu,transfer_speedup=cpu/transfer)


def solve_sample(e,rng,pivots=3):
    """実 K×(K+m) 拡大行列で数 pivot と実 K 内積幅の apply を計測。復元完了とは呼ばない。"""
    import numpy as np
    p=e.p;cp=e.cp;K=p.r0*p.r1;m=K+2
    rows=rng.integers(0,p.q,size=(m,K,p.d),dtype=np.uint64)
    A=cp.zeros((m,K+m,p.d),dtype=cp.uint64);A[:,:K]=e.dev(rows)
    A[cp.arange(m),K+cp.arange(m),0]=1
    e.sync();t=time.perf_counter();solve_s=0.0
    for col in range(min(pivots,K)):
        pivot_start=time.perf_counter()
        vals=e.cpu(A[:,col]);inv=None
        for i in range(col,m):
            inv=e.R.inv(vals[i].tolist())
            if inv is not None:break
        if inv is None:raise ArithmeticError('pilot sample に単元 pivot がない')
        if i!=col:A[[i,col]]=A[[col,i]]
        pivot=e.mm(e.dev(inv).reshape(1,1,p.d),A[col].reshape(1,K+m,p.d))[0]
        A[col]=pivot;factors=A[:,col].copy()
        e.launch('eliminate',A.size,(A,pivot,factors,*e.args(),np.int32(p.d),np.int32(m),np.int32(K+m),np.int32(col)))
        e.sync()
        # 処理済み列が厳密な単位列になることを独立に確認する。
        check=e.cpu(A[:,col]);expected=np.zeros_like(check);expected[col,0]=1
        if not np.array_equal(check,expected):raise ArithmeticError('sample pivot 不一致')
        solve_s+=time.perf_counter()-pivot_start
        e.notify('sample_pivot',column=col,K=K)
    solve_wall_s=time.perf_counter()-t
    del A
    left=rows[:min(4,K)].copy()
    right=rng.integers(0,p.q,size=(K,32,p.d),dtype=np.uint64)
    dl,dr=e.dev(left),e.dev(right)
    e.mm(dl,dr);e.sync();t=time.perf_counter();out=e.cpu(e.mm(dl,dr));apply_s=time.perf_counter()-t
    oracle=e.R.dot(left[0].tolist(),right[:,0].tolist())
    if out[0,0].tolist()!=oracle:raise ArithmeticError('sample apply CPU 不一致')
    W=p.r2*p.n*p.alpha
    return dict(K=K,m=m,pivots=min(pivots,K),pivot_sample_s=solve_s,pivot_sample_wall_s=solve_wall_s,
                pivot_sample_excludes_progress_io=True,
                inverse_pivots_extrapolated_s=solve_s/min(pivots,K)*K,
                apply_shape=[len(left),K,32,p.d],apply_s=apply_s,
                full_apply_extrapolated_s=apply_s*(K/len(left))*(W/32)*(m/K),
                exact_apply_sample_equal=True,includes_full_left_inverse_check=False,
                warning='外挿は測定サンプルのみ。全左逆検算・整合性・再検証・自己検査時間を含まない')


def run_cuda(p,seed,sessions,seconds,mem_gb,gpu_gb,out,pilot=False,*,protocol_factory=None,
             instance_factory=None,metadata=None,normalize_gate_rows=None,extra_full_gate=None):
    import numpy as np
    from .packed import PackedProtocol
    # 大きな割当と CUDA 初期化の前にパラメータ・出力・予測容量を検査する。
    plan=validate_run(p,sessions,seconds,mem_gb,gpu_gb)
    if type(seed) is not int or seed<0:raise ValueError('seed は非負整数が必要')
    if not pilot:validate_scale_counts(p.r0*p.r1,sessions,sessions-p.r0*p.r1)
    if pilot and not 1<=sessions<=3:raise ValueError('pilot は 1〜3 セッション')
    if pilot:
        # pilot の消去サンプルも本番 K+2 行なので、これを含む上界で検査する。
        plan=validate_run(p,max(sessions,p.r0*p.r1+2),seconds,mem_gb,gpu_gb)
    progress=Progress(out)
    result=dict(completed=False,mode='pilot' if pilot else 'scale',params=p.summary(),seed=seed,
                sessions_planned=sessions,memory_plan=plan,
                budget=dict(seconds=seconds,host_gib=mem_gb,gpu_pool_gib=gpu_gb),
                rng=dict(generator='NumPy PCG64 + Generator.integers rejection sampling',
                         numpy=np.__version__,python=platform.python_version(),
                         instance_seed=seed,session_seed_rule='seed + 1 + session_index',
                         projection='public uint64 seed -> random.Random(seed).randbytes -> CHI_TABLE; -1:1/4,0:1/2,1:1/4',
                          sequence_matches_cpu=False),stages={})
    if metadata:
        result['profile_metadata']=metadata
        result['params'].pop('soundness_error_log2', None)
        result['rng'] = dict(generator='NumPy PCG64; challenge positions via Generator.choice(replace=False), signs via Generator.integers(0,2)',
                             numpy=np.__version__,python=platform.python_version(),
                             instance_seed=seed,session_seed_rule='seed + 1 + session_index',
                             bridge_x='NumPy PCG64(seed XOR 0x5A17); one canonical Z_q scalar',
                             challenge='39 distinct positions uniformly sampled; independent uniform signs; canonical -1=q-1,+1=1',
                             projection='public uint64 seed -> random.Random(seed).randbytes -> CHI_TABLE; -1:1/4,0:1/2,1:1/4',
                             sequence_matches_cpu=False)
    if p.label in ADJUSTED_TABLE4:result['adjusted_from_table4']=adjustment_info(p.label)
    elif p.label.startswith('table4-L2^'):result['table4_row']=TABLE4[int(p.label.split('^')[1])]
    # 強制終了でもどの次元・seed・予算だったかが初期 summary に残るよう先に書く。
    progress.finish(result)
    t0=time.perf_counter()
    try:
        with budget(seconds,int(mem_gb*2**30)):
            e=(protocol_factory(p,notify=progress.event) if protocol_factory else
               PackedProtocol(p,notify=progress.event));progress.engine=e
            free,total=e.cp.cuda.runtime.memGetInfo()
            available_host=os.sysconf('SC_AVPHYS_PAGES')*os.sysconf('SC_PAGE_SIZE')
            if plan['gpu_peak_bytes']>free-256*2**20:raise MemoryError('現在の GPU 空き容量が不足')
            if plan['host_peak_bytes']>available_host:raise MemoryError('現在の host 空き RAM が不足')
            e.cp.get_default_memory_pool().set_limit(size=int(gpu_gb*2**30))
            result['device']={**e.backend.metadata,'free_bytes_before':free,'total_bytes':total,
                              'cupy':e.cp.__version__,'cuda_runtime':e.cp.cuda.runtime.runtimeGetVersion()}
            progress.event('preflight',memory_plan=plan)
            result['benchmark']=benchmark(e)
            progress.event('warmup_benchmark',**result['benchmark'])
            t=time.perf_counter();stmt,wit=(instance_factory(e,seed) if instance_factory else e.make_instance(seed));e.sync()
            result['stages']['instance_s']=time.perf_counter()-t
            trs=[];timings=[]
            for i in range(sessions):
                t=time.perf_counter();tr=e.session(stmt,wit,seed=seed+1+i);e.sync();t1=time.perf_counter()
                ok,why=e.verify(stmt,tr);e.sync();t2=time.perf_counter()
                if not ok:raise ArithmeticError(f'正直な証明を拒否: {why}')
                trs.append(tr);timings.append(dict(prove_s=t1-t,verify_s=t2-t1))
                progress.event('session_verified',index=i+1,**timings[-1])
            result['sessions']=timings
            # witness は触らず公開トランスクリプトだけを改ざんして独立検証する。
            for name in ('y2','gamma'):
                bad=copy.deepcopy(trs[0]);a=getattr(bad,name)
                a[0,0]=np.uint64((int(a[0,0])+1)%p.q)
                verdict=e.verify(stmt,bad)
                if verdict[0]:raise ArithmeticError('改ざんを受理')
                result['tampered_'+name]=verdict
            progress.event('tamper_checked')
            if pilot:
                # 実証明の計数不足も公開 recover で判定（s1 が未決定なら巨大 solve は作らない）。
                partial=e.recover(stmt,trs)
                result['pilot_recovery']=dict(status=partial.status,layers=partial.layers,checks=partial.checks)
                progress.event('pilot_counting_checked',status=partial.status)
                result['solve_sample']=solve_sample(e,np.random.Generator(np.random.PCG64(seed+999)))
                progress.event('solve_apply_sample_complete',**result['solve_sample'])
                result['full_experiment_completed']=False
            else:
                result['recover_runs']=[]
                K=p.r0*p.r1
                for name,sub in [('below_r0',trs[:p.r0-1]),('below_r0r1',trs[:K-1]),
                                 ('exactly_r0r1',trs[:K]),('all_plus_tampered',[bad]+trs)]:
                    progress.event('recover_start',name=name);t=time.perf_counter()
                    r=e.recover(stmt,sub)
                    truth={key:None if getattr(r,key) is None else e.equal(getattr(r,key),getattr(wit,key)[:p.L] if key=='f' else getattr(wit,key))
                           for key in ('s1','s2','f')}
                    result['recover_runs'].append(dict(name=name,status=r.status,layers=r.layers,checks=r.checks,
                                                       rejected=r.rejected,truth=truth,stages_s=r.seconds,seconds=time.perf_counter()-t))
                    progress.event('recover_complete',**result['recover_runs'][-1])
                    del r
                # legacy gate は常に適用し、派生実験の追加 check は正規化＋追加 gate で重ねる。
                apply_full_gates(result,stmt,trs,e,normalize_gate_rows=normalize_gate_rows,
                                 extra_full_gate=extra_full_gate)
                result['full_experiment_completed']=True
            result['completed']=True
    except (TimeBudget,MemoryBudget,MemoryError) as exc:
        result['aborted']=type(exc).__name__+': '+str(exc)
        progress.event('aborted',reason=result['aborted'])
    except Exception as exc:
        result['error']=type(exc).__name__+': '+str(exc)
        progress.event('error',reason=result['error'])
        raise
    finally:
        result['seconds_total']=time.perf_counter()-t0
        result['peak_rss_bytes']=peak_rss_bytes()
        result['gpu_peak_sampled_used_bytes']=progress.gpu_peak_used
        result['gpu_peak_sampled_pool_bytes']=progress.gpu_peak_pool
        if progress.engine:
            pool=progress.engine.cp.get_default_memory_pool()
            result['gpu_pool_bytes_at_end']=pool.total_bytes()
        progress.finish(result);progress.close()
    return result
