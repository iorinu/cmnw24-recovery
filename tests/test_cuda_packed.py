"""packed CUDA 統合テスト。GPU 未導入の通常環境では明示的に skip。"""
import copy
import importlib.util
import random
import unittest


def has_gpu():
    if importlib.util.find_spec('cupy') is None:
        return False
    try:
        import cupy
        return cupy.cuda.runtime.getDeviceCount() > 0
    except (ImportError, OSError, RuntimeError):
        return False


@unittest.skipUnless(has_gpu(), 'optional CUDA GPU が必要')
class PackedIntegration(unittest.TestCase):
    def test_cpu_transcript_and_public_recovery(self):
        import numpy as np
        from cmnw24_ring.packed import PackedProtocol, pack_statement, pack_transcript
        from cmnw24_ring.params import tiny_presets
        from cmnw24_ring.scheme import make_instance, Prover, run_session
        p = tiny_presets()['tiny-d4']
        rng = random.Random(71)
        stmt, wit = make_instance(p, rng)
        engine = PackedProtocol(p)
        ps = pack_statement(stmt)
        sw = engine.device_witness(wit)
        trs = []
        for _ in range(p.r0*p.r1):
            tr = run_session(p, stmt, Prover(p, stmt, wit), rng)
            pt = pack_transcript(tr)
            actual = engine.session(ps, sw, fixed=pt)
            self.assertTrue(engine.same_transcript(actual, pt))
            self.assertEqual(engine.verify(ps, pt), (True, []))
            trs.append(pt)
        res = engine.recover(ps, trs)
        self.assertEqual(res.status, 'recovered')
        np.testing.assert_array_equal(res.s1, wit.s1)
        np.testing.assert_array_equal(res.s2, wit.s2)
        np.testing.assert_array_equal(res.f, wit.f[:p.L])
        self.assertEqual(len(res.checks), 7)
        self.assertTrue(all(res.checks.values()))
        partial = engine.recover(ps, trs[:-1])
        self.assertEqual(partial.status, 'rank_deficient')
        np.testing.assert_array_equal(partial.s1, wit.s1)
        bad = copy.deepcopy(trs[0])
        bad.y2[0, 0] += np.uint64(1)
        self.assertFalse(engine.verify(ps, bad)[0])
        self.assertEqual(engine.recover(ps, [bad]+trs).rejected, [0])
        self.assertEqual(engine.recover(ps, [trs[0]]*5).status, 'rank_deficient')

    def test_seeded_projection_challenge_is_reproduced(self):
        from cmnw24_ring.packed import projection
        from cmnw24_ring.scheme import _CHI_TABLE
        seed, size = 123, 10000
        self.assertEqual(projection(seed, size).tobytes(),
                         random.Random(seed).randbytes(size).translate(_CHI_TABLE))
        self.assertEqual(projection(seed, size).nbytes, size)

    def test_mid_q64_and_generated_instance_against_cpu(self):
        import numpy as np
        from dataclasses import replace
        from cmnw24_ring.packed import PackedProtocol
        from cmnw24_ring.params import mid_presets, table4_params
        from cmnw24_ring.scheme import Statement, Witness, Prover, run_session, verify, Transcript
        for q in (mid_presets()['mid-d32'].q, table4_params(20).q):
            p = replace(mid_presets()['mid-d32'], q=q, delta=2**16 if q.bit_length()==64 else 2**20)
            e = PackedProtocol(p)
            stmt,wit=e.make_instance(17)
            # CPU oracle への変換はテストの小規模配列だけに限定する。
            cs=Statement(**{n:getattr(stmt,n).tolist() for n in ('A1','A2','t','z','x0','x1','x2','u')})
            cw=Witness(*[e.cpu(getattr(wit,n)).tolist() for n in ('s1','s2','f')])
            trs=[]
            for k in range(p.r0*p.r1):
                tr=e.session(stmt,wit,seed=100+k)
                ctr=Transcript(**{n:getattr(tr,n).tolist() for n in ('v0','c1','y1','v1','p','B','gamma','c2','y2')},P=e.p_array(tr).tobytes())
                self.assertEqual(verify(p,cs,ctr),(True,[]))
                replay=run_session(p,cs,Prover(p,cs,cw),None,fixed=ctr)
                self.assertEqual(replay,ctr)
                self.assertEqual(e.verify(stmt,tr),(True,[]))
                trs.append(tr)
            result=e.recover(stmt,trs)
            self.assertEqual(result.status,'recovered')
            np.testing.assert_array_equal(result.s2,e.cpu(wit.s2))
            np.testing.assert_array_equal(result.s1,e.cpu(wit.s1))
            np.testing.assert_array_equal(result.f,e.cpu(wit.f)[:p.L])
            self.assertTrue(all(result.checks.values()))
            for field in ('v0','y1','v1','p','gamma','y2','B','c1','c2'):
                bad=copy.deepcopy(trs[0]);a=getattr(bad,field)
                a.flat[0]=np.uint64((int(a.flat[0])+1)%p.q)
                self.assertFalse(e.verify(stmt,bad)[0],field)
            bad=copy.deepcopy(trs[0]);bad.p_seed+=1
            self.assertFalse(e.verify(stmt,bad)[0])

    def test_pilot_preflight_bounds_and_no_full_dispatch(self):
        from cmnw24_ring.cuda_experiments import memory_plan, validate_run
        from cmnw24_ring.params import table4_params
        p=table4_params(20)
        plan=memory_plan(p,814)
        self.assertLess(plan['host_peak_bytes'],16*2**30)
        self.assertLess(plan['gpu_peak_bytes'],5*2**30)
        with self.assertRaises(ValueError):validate_run(p,0,600,16,5)
        with self.assertRaises(ValueError):validate_run(p,1,600,1,5)

    def test_projection_seed_format_is_bounded_public_uint64(self):
        from cmnw24_ring.packed import PackedProtocol
        from cmnw24_ring.params import tiny_presets
        e=PackedProtocol(tiny_presets()['tiny-d4'])
        s,w=e.make_instance(0)
        t=e.session(s,w,seed=1)
        self.assertIsNone(t.P)
        for seed in (-1,2**64,'1',True):
            bad=copy.deepcopy(t);bad.p_seed=seed
            self.assertEqual(e.verify(s,bad),(False,['format_P']))

    def test_chunked_ring_accumulation_and_inconsistency(self):
        import numpy as np
        from cmnw24_ring.packed import PackedProtocol
        from cmnw24_ring.params import mid_presets,table4_params
        from dataclasses import replace
        p=replace(mid_presets()['mid-d32'],q=table4_params(20).q,delta=2**16)
        e=PackedProtocol(p,tile=127)
        # 4097*d 積の累積は uint64 で保持できない。各加算での還元を CPU oracle と比較。
        x=np.full((1,4097,p.d),p.q-1,dtype=np.uint64)
        y=np.full((4097,1,p.d),p.q-1,dtype=np.uint64)
        expected=e.R.dot(x[0].tolist(),y[:,0].tolist())
        self.assertEqual(e.cpu(e.mm(x,y))[0,0].tolist(),expected)
        sparse=np.zeros((1,1,p.d),dtype=np.uint64);sparse[0,0,-1]=p.q-1
        other=np.zeros_like(sparse);other[0,0,1]=1
        self.assertEqual(e.cpu(e.mm(sparse,other))[0,0].tolist(),[1]+[0]*(p.d-1))
        rows=np.zeros((2,1,p.d),dtype=np.uint64);rows[:,0,0]=1
        rhs=np.zeros((2,1,p.d),dtype=np.uint64);rhs[1,0,0]=1
        result,info=e.solve(rows,rhs,1)
        self.assertIsNone(result)
        self.assertEqual(info['status'],'inconsistent')

    def test_projection_large_centered_values_against_python(self):
        import numpy as np
        from cmnw24_ring.packed import PackedProtocol,projection
        from cmnw24_ring.params import mid_presets,table4_params
        from dataclasses import replace
        p=replace(mid_presets()['mid-d32'],q=table4_params(20).q,delta=2**16)
        e=PackedProtocol(p);W=p.r2*p.n*p.alpha*p.d
        P=projection(14,p.lam*W).reshape(p.lam,W)
        vals=[p.q//2,p.q-1,0,2**63-17]*(W//4)
        data=np.tile(np.asarray(vals,dtype=np.uint64),(p.r1,1))
        out=e.cp.empty((p.r1,p.lam),dtype=e.cp.uint64)
        e.launch('project',out.size,(e.cp.asarray(P),e.dev(data),out,np.uint64(p.q),np.int32(p.lam),np.int32(W),np.int32(p.r1)))
        actual=e.cpu(out)
        expected=[sum((int(x)-1)*e.R.center(v) for x,v in zip(row,vals))%p.q for row in P]
        for row in actual: self.assertEqual(row.tolist(),expected)
        B=np.full((p.l,p.lam),p.q-1,dtype=np.uint64)
        n=e.cpu(e.bp(B,P))
        raw=[[sum(int(B[i,t])*(int(P[t,w])-1) for t in range(p.lam))%p.q for w in range(W)] for i in range(p.l)]
        expected_n=[[e.R.sigma_inv(row[k:k+p.d]) for k in range(0,W,p.d)] for row in raw]
        np.testing.assert_array_equal(n,expected_n)

    def test_budget_leaves_small_progress_and_existing_output_is_protected(self):
        import json
        import signal
        import tempfile
        from pathlib import Path
        from cmnw24_ring.cuda_experiments import run_cuda,ROOT
        from cmnw24_ring.params import tiny_presets
        cache=ROOT/'.cuda-cache';cache.mkdir(exist_ok=True)
        with tempfile.TemporaryDirectory(dir=cache) as tmp:
            out=Path(tmp)/'summary.json'
            p=tiny_presets()['tiny-d4']
            old_alarm=signal.getsignal(signal.SIGALRM)
            old_usr1=signal.getsignal(signal.SIGUSR1)
            result=run_cuda(p,0,1,0.00001,2,1,out,pilot=True)
            self.assertEqual(signal.getsignal(signal.SIGALRM),old_alarm)
            self.assertEqual(signal.getsignal(signal.SIGUSR1),old_usr1)
            self.assertFalse(result['completed'])
            self.assertIn('TimeBudget',result['aborted'])
            saved=out.read_bytes()
            self.assertFalse(json.loads(saved)['completed'])
            log=Path(str(out)+'.progress.jsonl').read_text()
            self.assertIn('initialized',log)
            self.assertIn('aborted',log)
            with self.assertRaises(ValueError):run_cuda(p,0,1,1,2,1,out,pilot=True)
            self.assertEqual(out.read_bytes(),saved)
