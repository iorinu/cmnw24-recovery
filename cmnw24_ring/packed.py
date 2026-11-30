"""Appendix A の packed uint64 CUDA 実装。公開値と witness の境界は CPU 版と同じ。

大配列を Python int リストへ変換しない。観測値はホスト、計算と witness は GPU に保持する。
"""
from __future__ import annotations

import random
import time
from dataclasses import dataclass, fields

import numpy as np

from .cuda_backend import CudaBackend
from .packed_kernels import SOURCE
from .recovery import RecoveryResult, EXPANDED_RANK_LIMIT, _expanded_rank
from .ring import Ring
from .scheme import _CHI_TABLE, eval_vectors


def host(a):
    return np.ascontiguousarray(a, dtype=np.uint64)


def projection(seed, size):
    """公開 seed を標準 Random の独立ストリームで χ (-1,0,1) に変換（値+1）。"""
    return np.frombuffer(random.Random(int(seed)).randbytes(size).translate(_CHI_TABLE), dtype=np.uint8)


@dataclass
class PackedStatement:
    A1: object
    A2: object
    t: object
    z: object
    x0: object
    x1: object
    x2: object
    u: object


@dataclass
class PackedTranscript:
    v0: object
    c1: object
    y1: object
    v1: object
    p: object
    B: object
    gamma: object
    c2: object
    y2: object
    p_seed: int | None = None
    P: object = None


@dataclass
class PackedWitness:
    s1: object
    s2: object
    f: object


def pack_statement(stmt):
    return PackedStatement(**{f.name: host(getattr(stmt, f.name)) for f in fields(PackedStatement)})


def pack_transcript(tr):
    return PackedTranscript(**{f.name: host(getattr(tr, f.name)) for f in fields(PackedTranscript)
                               if f.name not in ('p_seed', 'P')}, P=np.frombuffer(tr.P, dtype=np.uint8).copy())


class PackedProtocol:
    def __init__(self, p, tile=128, notify=None):
        p.require_capacity()
        if any(getattr(p,n)<=0 for n in ('d','n','r0','r1','r2','lam','L')):
            raise ValueError('次元は正の整数が必要')
        if not all(p.checks().values()):
            raise ValueError(f'パラメータ条件を満たさない: {p.checks()}')
        if tile < 1:
            raise ValueError('tile は正の整数')
        self.p, self.tile, self.notify = p, tile, notify or (lambda *a, **k: None)
        self.backend = CudaBackend(p.q)
        self.cp = self.backend.cp
        self.R = Ring(p.q, p.d)
        self.kernels = {name: self.cp.RawKernel(SOURCE, name) for name in
                        ('matrix', 'gadget', 'project', 'bp', 'eliminate')}

    def dev(self, a):
        return self.cp.asarray(a, dtype=self.cp.uint64, order='C')

    def cpu(self, a):
        return self.cp.asnumpy(a)

    def sync(self):
        self.cp.cuda.get_current_stream().synchronize()

    def args(self):
        cp, b = self.cp, self.backend
        # 高速な折り畳みは検証した table moduli のみに限定する。
        c = b.c if self.p.q in (2**64-59, 2**60-107) else 0
        return (cp.uint64(self.p.q), cp.int32(b.k), cp.uint64(c))

    def launch(self, name, count, args):
        if count:
            self.kernels[name](((int(count)+127)//128,), (128,), args)

    def mm(self, a, b, bt=False):
        """R_q 行列積。B をブロック行として渡す bt では巨大な転置コピーを避ける。"""
        a, b = self.dev(a), self.dev(b)
        m, inner, d = a.shape
        n = b.shape[0] if bt else b.shape[1]
        if b.shape != ((n, inner, d) if bt else (inner, n, d)):
            raise ValueError('行列積の次元が不一致')
        out = self.cp.empty((m, n, d), dtype=self.cp.uint64)
        for start in range(0, inner, self.tile):
            self.launch('matrix', out.size, (a, b, out, *self.args(), np.int32(d), np.int32(m),
                        np.int32(n), np.int32(inner), np.int32(start), np.int32(min(start+self.tile, inner)), np.int32(bt)))
        return out

    def gad(self, s, inverse=False):
        p = self.p
        s = self.dev(s).reshape(-1, p.d)
        count = len(s) if inverse else len(s)//p.alpha
        out = self.cp.empty((count*p.alpha if inverse else count, p.d), dtype=self.cp.uint64)
        self.launch('gadget', count*p.d, (s, out, *self.args(), np.int32(p.d), np.int32(p.alpha),
                    np.uint64(p.delta), np.uint64(count), np.int32(inverse)))
        return out

    def blocks(self, A, s):
        width = A.shape[1]
        return self.mm(A, self.dev(s).reshape(-1, width, self.p.d), bt=True).transpose(1, 0, 2).reshape(-1, self.p.d)

    def fold(self, c, s):
        d = self.p.d
        return self.mm(self.dev(c).reshape(1, -1, d), self.dev(s).reshape(len(c), -1, d))[0]

    def dot(self, a, b):
        return self.mm(self.dev(a).reshape(1, -1, self.p.d), self.dev(b).reshape(-1, 1, self.p.d))[0, 0]

    def tensor(self, stmt, f):
        p = self.p
        inner = self.blocks(self.dev(stmt.x2).reshape(1, -1, p.d), f)
        v0 = self.blocks(self.dev(stmt.x1).reshape(1, -1, p.d), inner)
        return v0, self.dot(stmt.x0, v0)

    def xg(self, stmt):
        p = self.p
        # 桁ごとのスカラー積も同じ exact modular kernel を使用する。
        x = self.dev(stmt.x2)
        out = self.cp.empty((len(x), p.alpha, p.d), dtype=self.cp.uint64)
        for k in range(p.alpha):
            c = self.cp.zeros((1,1,p.d), dtype=self.cp.uint64)
            c[0,0,0] = pow(p.delta,k,p.q)
            out[:,k,:] = self.mm(c, x.reshape(1,-1,p.d))[0]
        return out.reshape(-1,p.d)

    def device_witness(self, wit):
        return PackedWitness(self.dev(wit.s1), self.dev(wit.s2), self.dev(wit.f))

    def make_instance(self, seed):
        p = self.p
        rng = np.random.Generator(np.random.PCG64(seed))
        def rnd(shape):
            return rng.integers(0, p.q, size=shape, dtype=np.uint64)
        A1 = rnd((p.n,p.r1*p.n*p.alpha,p.d))
        A2 = rnd((p.n,p.r2*p.n*p.alpha,p.d))
        f = self.cp.empty((p.capacity,p.d),dtype=self.cp.uint64)
        for start in range(0,p.L,16384):
            f[start:min(start+16384,p.L)] = self.dev(rnd((min(16384,p.L-start),p.d)))
        f[p.L:] = 0
        self.notify('instance_f')
        s2 = self.gad(f,True)
        self.notify('instance_s2')
        s1 = self.gad(self.blocks(A2,s2),True)
        self.notify('instance_s1')
        t = self.cpu(self.blocks(A1,s1))
        z = rnd((p.d,))
        x0,x1,x2 = eval_vectors(p,z.tolist())
        stmt = PackedStatement(A1,A2,t,z,host(x0),host(x1),host(x2),None)
        stmt.u = self.cpu(self.tensor(stmt,f)[1])
        self.notify('instance_complete')
        return stmt,PackedWitness(s1,s2,f)

    def p_array(self,tr):
        size = self.p.lam*self.p.r2*self.p.n*self.p.alpha*self.p.d
        if tr.p_seed is not None:
            if type(tr.p_seed) is not int or not 0<=tr.p_seed<2**64:
                raise ValueError('p_seed は公開 uint64 整数でなければならない')
            if tr.P is not None:
                raise ValueError('P と p_seed の二重指定')
            return projection(tr.p_seed,size).reshape(self.p.lam,-1)
        a = np.asarray(tr.P)
        if a.dtype != np.uint8 or a.size != size or np.any(a>2):
            raise ValueError('不正な P')
        # reshape は論理 C 順だが view の物理配置は残る。RawKernel は C 順序の生メモリを読むため連続化する。
        return np.ascontiguousarray(a.reshape(self.p.lam,-1))

    def bp(self,B,P):
        p = self.p
        W = P.shape[1]
        out = self.cp.empty((p.l,W),dtype=self.cp.uint64)
        self.launch('bp',out.size,(self.cp.asarray(P,order='C'), self.dev(B),out,np.uint64(p.q),
                    np.int32(p.lam),np.int32(W),np.int32(p.l)))
        a = out.reshape(p.l,-1,p.d)
        # σ_-1：定数項以外は順序を反転し、mod q の負号をつける。
        n = a.copy()
        n[:,:,1:] = self.cp.where(a[:,:,1:][:,:,::-1]==0,0,np.uint64(p.q)-a[:,:,1:][:,:,::-1])
        return n

    def session(self,stmt,wit,seed=0,fixed=None):
        p = self.p
        rng = np.random.Generator(np.random.PCG64(seed))
        c1 = fixed.c1 if fixed else self.sample_challenge(p.r0, rng)
        c2 = fixed.c2 if fixed else self.sample_challenge(p.r1, rng)
        B = fixed.B if fixed else rng.integers(0,p.q,size=(p.l,p.lam),dtype=np.uint64)
        pseed = fixed.p_seed if fixed else int(rng.bit_generator.random_raw())
        tr = PackedTranscript(None,c1,None,None,None,B,None,c2,None,pseed,fixed.P if fixed else None)
        P = self.p_array(tr)
        v0,_ = self.tensor(stmt,wit.f)
        y1 = self.fold(c1,wit.s1)
        e = self.fold(c1,wit.s2)
        w = p.r2*p.n*p.alpha
        v1 = self.blocks(self.xg(stmt).reshape(1,w,p.d),e)
        pv = self.cp.empty((p.r1,p.lam),dtype=self.cp.uint64)
        self.launch('project',pv.size,(self.cp.asarray(P,order='C'),e,pv,np.uint64(p.q),np.int32(p.lam),np.int32(w*p.d),np.int32(p.r1)))
        gamma = self.mm(self.bp(B,P),e.reshape(p.r1,w,p.d),bt=True).transpose(1,0,2).reshape(-1,p.d)
        y2 = self.fold(c2,e)
        for name,a in (('v0',v0),('y1',y1),('v1',v1),('p',pv.reshape(-1)),('gamma',gamma),('y2',y2)):
            setattr(tr,name,self.cpu(a))
        return tr

    def sample_challenge(self, count, rng):
        """既存 Table 4 の dense challenge。派生方式が分布を差し替えられる hook。"""
        x = rng.integers(-self.p.kappa,self.p.kappa+1,size=(count,self.p.d),dtype=np.int64)
        # 負の数の uint64 キャストによる 2^64 巻戻りと q の差を補正する。
        return np.where(x<0,np.uint64(self.p.q)-(-x).astype(np.uint64),x.astype(np.uint64)).astype(np.uint64)

    def equal(self,a,b):
        return bool(self.cp.array_equal(self.dev(a),self.dev(b)))

    def same_transcript(self,a,b):
        return all(np.array_equal(getattr(a,n),getattr(b,n)) for n in
                   ('v0','c1','y1','v1','p','B','gamma','c2','y2')) and np.array_equal(self.p_array(a),self.p_array(b))

    def norm(self,a):
        x=self.dev(a)
        return int(self.cp.max(self.cp.minimum(x,np.uint64(self.p.q)-x))) if x.size else 0

    def verify(self,stmt,tr):
        """witness に触れず Fig.7 の全検査を行う独立検証者。"""
        p=self.p; dm=p.dims(); fail=[]
        for name,n in [('v0',p.r0),('c1',p.r0),('y1',dm['y1']),('v1',p.r1),
                       ('gamma',dm['gamma']),('c2',p.r1),('y2',dm['y2'])]:
            a=getattr(tr,name,None)
            if not isinstance(a,np.ndarray) or a.dtype!=np.uint64 or a.shape!=(n,p.d) or np.any(a>=p.q):
                fail.append('format_'+name)
        for name,shape in [('B',(p.l,p.lam)),('p',(p.r1*p.lam,))]:
            a=getattr(tr,name,None)
            if not isinstance(a,np.ndarray) or a.dtype!=np.uint64 or a.shape!=shape or np.any(a>=p.q):
                fail.append('format_'+name)
        try:
            P=self.p_array(tr)
        except (ValueError,TypeError,OverflowError):
            fail.append('format_P')
        if fail:return False,fail
        if max(self.norm(tr.c1),self.norm(tr.c2))>p.kappa:return False,['challenge_not_in_C']
        def check(name,a,b):
            if not self.equal(a,b):fail.append(name)
        check('eval_v0',self.dot(stmt.x0,tr.v0),stmt.u)
        check('fold_v1',self.dot(stmt.x1,tr.v1),self.dot(tr.c1,tr.v0))
        check('eval_y2',self.dot(self.xg(stmt),tr.y2),self.dot(tr.c2,tr.v1))
        # B*p は小さい公開配列なので Python 多倍長整数で独立照合する。
        for j in range(p.r1):
            for i in range(p.l):
                if int(tr.gamma[j*p.l+i,0])!=sum(int(x)*int(y) for x,y in zip(tr.B[i],tr.p[j*p.lam:(j+1)*p.lam]))%p.q:
                    fail.append('gamma_const');break
        check('A1',self.blocks(stmt.A1,tr.y1),self.fold(tr.c1,stmt.t))
        check('A2',self.blocks(stmt.A2,tr.y2),self.fold(tr.c2,self.gad(tr.y1)))
        check('N',self.mm(self.bp(tr.B,P),self.dev(tr.y2).reshape(-1,1,p.d))[:,0],self.fold(tr.c2,tr.gamma))
        for name,bound in [('y1',p.beta1),('y2',p.beta2),('p',p.beta_p)]:
            if self.norm(getattr(tr,name))>bound:fail.append('norm_'+name)
        return not fail,fail

    def left_inverse(self,rows,K):
        p=self.p; cp=self.cp; m=len(rows)
        if m<K:return None,{'status':'rank_deficient','reason':'counting','m':m,'K':K}
        rows=host(rows)
        A=cp.zeros((m,K+m,p.d),dtype=cp.uint64)
        A[:,:K]=self.dev(rows)
        A[cp.arange(m),K+cp.arange(m),0]=1
        used=set(); pivots=[]
        for col in range(K):
            inv=None
            vals=self.cpu(A[:,col])
            for i in range(m):
                if i not in used:
                    inv=self.R.inv(vals[i].tolist())
                    if inv is not None:break
            if inv is None:
                rank=_expanded_rank(p,rows.tolist(),K) if K*p.d<=EXPANDED_RANK_LIMIT else None
                return None,{'status':'rank_deficient' if rank is not None and rank<K*p.d else 'undecided',
                             'zq_rank':rank,'m':m,'K':K}
            used.add(i);pivots.append(i)
            pivot=self.mm(self.dev(inv).reshape(1,1,p.d),A[i].reshape(1,K+m,p.d))[0]
            A[i]=pivot
            factors=A[:,col].copy()
            self.launch('eliminate',A.size,(A,pivot,factors,*self.args(),np.int32(p.d),np.int32(m),np.int32(K+m),np.int32(i)))
            if col%16==0:self.notify('inverse_pivot',column=col,K=K)
        T=cp.ascontiguousarray(A[cp.asarray(pivots),K:])
        # 左逆の恒等式を丸ごと厳密に検算する。
        identity=cp.zeros((K,K,p.d),dtype=cp.uint64);identity[cp.arange(K),cp.arange(K),0]=1
        if not self.equal(self.mm(T,rows),identity):raise ArithmeticError('T*M != I')
        return T,{'status':'recovered','m':m,'K':K}

    def solve(self,rows,rhs,K):
        started=time.perf_counter()
        T,info=self.left_inverse(rows,K)
        info['inverse_s']=time.perf_counter()-started
        if T is None:return None,info
        apply_start=time.perf_counter()
        p=self.p; m=len(rows); W=rhs[0].shape[0]
        out=np.empty((K,W,p.d),dtype=np.uint64)
        # 観測 RHS 全体は GPU に載せず、列タイルだけを upload する。
        for start in range(0,W,32):
            y=np.stack([a[start:start+32] for a in rhs])
            solved=self.mm(T,y)
            if not self.equal(self.mm(rows,solved),y):
                info.update(status='inconsistent',consistent=False);return None,info
            out[:,start:start+y.shape[1]]=self.cpu(solved)
            self.notify('apply_chunk',start=start,width=W,K=K)
        info['consistent']=True
        info['apply_consistency_s']=time.perf_counter()-apply_start
        return out.reshape(-1,p.d),info

    def recover(self,stmt,transcripts):
        """公開 statement/transcripts のみから復元。runner の真値は受け取らない。"""
        started=time.perf_counter()
        p=self.p;acc=[];rej=[]
        for i,tr in enumerate(transcripts):
            (acc if self.verify(stmt,tr)[0] else rej).append(i)
            if i%16==0:self.notify('recover_verify',index=i+1,total=len(transcripts))
        trs=[transcripts[i] for i in acc]
        verified=time.perf_counter()
        if not trs:
            return RecoveryResult('rank_deficient',None,None,None,acc,rej,
                                  {k:{'status':'rank_deficient','reason':'counting'} for k in ('s1','s2')})
        s1,info1=self.solve(host([t.c1 for t in trs]),[t.y1 for t in trs],p.r0)
        K=p.r0*p.r1
        if len(trs)<K:
            s2,info2=None,{'status':'rank_deficient','reason':'counting','m':len(trs),'K':K}
        else:
            rows=[]
            for tr in trs:
                rows.append(self.cpu(self.mm(self.dev(tr.c1).reshape(-1,1,p.d),self.dev(tr.c2).reshape(1,-1,p.d))).reshape(-1,p.d))
            s2,info2=self.solve(host(rows),[t.y2 for t in trs],K)
        solved=time.perf_counter()
        checks={};f=None
        if s1 is not None:
            checks['s1_digits_in_0_delta']=bool(np.all(s1<p.delta))
            checks['t_matches']=self.equal(self.blocks(stmt.A1,s1),stmt.t)
        if s2 is not None:
            fullf=self.gad(s2)
            checks['s2_digits_in_0_delta']=bool(np.all(s2<p.delta))
            checks['u_matches']=self.equal(self.tensor(stmt,fullf)[1],stmt.u)
            checks['padding_zero']=not bool(self.cp.any(fullf[p.L:]))
            if s1 is not None:
                checks['A2_relation']=self.equal(self.gad(s1),self.blocks(stmt.A2,s2))
                wit=PackedWitness(self.dev(s1),self.dev(s2),fullf)
                reproduced=True
                for i,tr in enumerate(trs):
                    reproduced=self.same_transcript(self.session(stmt,wit,fixed=tr),tr) and reproduced
                    if i%16==0:self.notify('self_check_replay',index=i+1,total=len(trs))
                checks['transcripts_reproduced']=reproduced
            f=self.cpu(fullf[:p.L])
        status=('recovered' if all(checks.values()) else 'recovered_checks_failed') if s1 is not None and s2 is not None else (
            'undecided' if 'undecided' in (info1['status'],info2['status']) else 'rank_deficient')
        return RecoveryResult(status,s1,s2,f if status=='recovered' else None,acc,rej,
                              {'s1':info1,'s2':info2},checks,
                              {'verify':verified-started,'solve':solved-verified,'self_check':time.perf_counter()-solved})
