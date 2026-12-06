"""§3.1 Definition 3 / §4 Open / Appendix D に基づく binding 調査コードのテスト。

ここでの「binding 成功」は、同じ A（pp）・同じ t に対して f ≠ f′（mod q）の有効な全層 opening を
2 つ出し、open_check と独立な密行列検査の両方が受理し、Appendix D の SIS 差分条件も満たすこと。
"""

import dataclasses
import inspect
import itertools
import math
import random
import unittest
from unittest import mock

from cmnw24_recovery import binding as B
from cmnw24_recovery import independent as IND
from cmnw24_recovery.kron import gadget
from cmnw24_recovery.params import Params
from cmnw24_recovery.recovery import RecoveryResult
from cmnw24_recovery.scheme import (
    Statement,
    Transcript,
    Witness,
    commit,
    evaluate,
    open_check,
    random_challenge,
    run_session,
    univariate_points,
    verify,
)

# 手選びの極小例（意図的に弱い A。random Setup の攻撃成功を示すものではない）
P_EX = Params(q=5, n=1, r=2, kappa=1, tau=1, ell=0, delta=2)
A_EX = [[1, 1, 0, 0, 0, 0]]
T_EX = [1]
F1, S1 = [1, 0], [[1, 0, 0, 0, 0, 0]]
F2, S2 = [2, 0], [[0, 1, 0, 0, 0, 0]]

# ℓ=1 の極小設定（α=3, L=4, |t|=1）
P_L1 = Params(q=5, n=1, r=2, kappa=1, tau=1, ell=1, delta=2)


def fake_clock(step):
    """呼ばれるたびに step 秒進む時計（時間切れを決定的に再現するため）。"""
    state = {"t": 0.0}

    def clock():
        state["t"] += step
        return state["t"]

    return clock


def strip_timing(obj):
    """再現性比較のため、所要時間（seconds を含むキー）を取り除く。"""
    if isinstance(obj, dict):
        return {k: strip_timing(v) for k, v in obj.items() if "seconds" not in k}
    if isinstance(obj, list):
        return [strip_timing(v) for v in obj]
    return obj


def cfg(**kw):
    base = dict(max_candidates=10_000, time_limit=30.0)
    base.update(kw)
    return B.SearchConfig(**base)


class TestHandpickedWeakExample(unittest.TestCase):
    def test_dimensions(self):
        self.assertEqual(P_EX.alpha, 3)
        self.assertEqual(P_EX.L, 2)
        self.assertEqual(P_EX.s_len(0), 6)
        self.assertEqual(P_EX.beta0, 2)

    def test_both_openings_pass_open_check(self):
        self.assertTrue(open_check(P_EX, A_EX, T_EX, F1, S1))
        self.assertTrue(open_check(P_EX, A_EX, T_EX, F2, S2))

    def test_both_openings_pass_independent_check(self):
        for f, s in ((F1, S1), (F2, S2)):
            r = IND.independent_open_check(P_EX, A_EX, T_EX, f, s)
            self.assertTrue(r["ok"], r["failures"])

    def test_hand_computed_gadget_matrix(self):
        # q=5, δ=2 → α=3、g=(1,2,4)。G_2 = I_2 ⊗ (g ⊗ I_1)
        G = IND.gadget_dense(P_EX, 2)
        self.assertEqual(G, [[1, 2, 4, 0, 0, 0], [0, 0, 0, 1, 2, 4]])
        # G s = (1,0), (2,0)、A s = 1
        self.assertEqual(IND.matvec(G, S1[0]), [1, 0])
        self.assertEqual(IND.matvec(G, S2[0]), [2, 0])
        self.assertEqual(IND.matvec(A_EX, S1[0]), [1])
        self.assertEqual(IND.matvec(A_EX, S2[0]), [1])

    def test_evaluations_at_zero_are_1_and_2(self):
        X = univariate_points(P_EX, 0)
        self.assertEqual(evaluate(P_EX, X, F1), [1])
        self.assertEqual(evaluate(P_EX, X, F2), [2])

    def test_ell0_evaluation_proofs_both_accepted(self):
        obs = B.evaluation_binding_observation(
            P_EX, A_EX, T_EX, B.Opening.of(F1, S1), B.Opening.of(F2, S2), points=[0], verifier_seed=0
        )
        self.assertEqual(obs["status"], "observed_distinct_values_both_accepted")
        self.assertEqual(obs["point"], 0)
        self.assertEqual(obs["u"], [[1], [2]])
        self.assertEqual(obs["accepted"], [True, True])
        self.assertEqual(obs["challenges_issued"], [0, 0])  # ℓ=0 なのでチャレンジ自体が無い

    def test_judge_reports_break_under_adversarial_label(self):
        ex = B.handpicked_weak_example()
        self.assertEqual(ex["setup"].kind, "adversarial_weak_A")
        self.assertFalse(ex["demonstrates_random_setup_break"])
        j = B.judge_binding(P_EX, ex["setup"], T_EX, B.Opening.of(F1, S1), B.Opening.of(F2, S2))
        self.assertTrue(j["binding_broken"])
        self.assertEqual(j["setup_kind"], "adversarial_weak_A")
        self.assertEqual(j["open_check"], [True, True])
        self.assertEqual([c["ok"] for c in j["independent_check"]], [True, True])
        sis = j["sis"]
        self.assertTrue(sis["ok"])
        self.assertEqual(sis["layer_j"], 0)
        self.assertEqual(sis["delta"], [1, -1, 0, 0, 0, 0])
        self.assertEqual(sis["delta_norm"], 1)
        self.assertEqual(sis["bound_2beta"], 4)
        self.assertEqual(sis["sis_block"], [1, -1, 0, 0, 0, 0])

    def test_run_example_report(self):
        rep = B.run_handpicked_example()
        self.assertTrue(rep["judge"]["binding_broken"])
        self.assertEqual(rep["evaluation"]["status"], "observed_distinct_values_both_accepted")
        self.assertFalse(rep["demonstrates_random_setup_break"])
        self.assertIn("手選び", rep["scope_note"])


class TestIndependentArithmetic(unittest.TestCase):
    PARAMS = [
        Params(q=257, n=1, r=2, kappa=1, tau=1, ell=2, delta=2),
        Params(q=97, n=2, r=2, kappa=2, tau=1, ell=1, delta=4),
        Params(q=97, n=1, r=3, kappa=1, tau=2, ell=1, delta=8),
        Params(q=97, n=2, r=2, kappa=1, tau=1, ell=1, delta=4, gadget_layout="global"),
    ]

    def test_agrees_with_open_check_on_honest_commits(self):
        for p in self.PARAMS:
            with self.subTest(p=p):
                rng = random.Random(1)
                A = B.random_setup(p, 3).A_list()
                f = [rng.randrange(p.q) for _ in range(p.L)]
                t, s = commit(p, A, f)
                self.assertTrue(open_check(p, A, t, f, s))
                self.assertTrue(IND.independent_open_check(p, A, t, f, s)["ok"])

    def test_rejects_tampering(self):
        p = self.PARAMS[0]
        A = B.random_setup(p, 4).A_list()
        f = list(range(p.L))
        t, s = commit(p, A, f)
        bad_s = [list(x) for x in s]
        bad_s[1][0] ^= 1
        bad_t = [(t[0] + 1) % p.q] + t[1:]
        bad_f = [(f[0] + 1) % p.q] + f[1:]
        for args, label in (((t, f, bad_s), "s"), ((bad_t, f, s), "t"), ((t, bad_f, s), "f")):
            with self.subTest(label=label):
                r = IND.independent_open_check(p, A, *args)
                self.assertFalse(r["ok"])
                self.assertEqual(open_check(p, A, *args), False)

    def test_norm_bound_enforced(self):
        # β=δ=2 を超える係数は、G・A 条件を満たしても拒否
        s = [[5, 0, 0, 0, 0, 0]]  # G s = (5,0) ≡ (0,0)、A s = 5 ≡ 0
        r = IND.independent_open_check(P_EX, A_EX, [0], [0, 0], s)
        self.assertFalse(r["ok"])
        self.assertTrue(any("norm" in x for x in r["failures"]))

    def test_shape_errors_do_not_raise(self):
        r = IND.independent_open_check(P_EX, A_EX, T_EX, F1, [[1, 0, 0]])
        self.assertFalse(r["ok"])
        r = IND.independent_open_check(P_EX, A_EX, T_EX, F1, [[1, 0, 0, 0, 0, 0], [0]])
        self.assertFalse(r["ok"])

    def test_too_large_is_refused(self):
        p = Params(q=2**31 - 1, n=1, r=32, kappa=1, tau=1, ell=2, delta=2)
        with self.assertRaises(IND.TooLarge):
            IND.check_feasible(p)


class TestJudgeFalsePositives(unittest.TestCase):
    def test_same_f_different_s_is_not_success(self):
        # A=[[1,2,0,...]] では k=(2,-1,0,...) が G と A の両方の核に入る
        A = [[1, 2, 0, 0, 0, 0]]
        f = [2, 0]
        s_a, s_b = [[0, 1, 0, 0, 0, 0]], [[2, 0, 0, 0, 0, 0]]
        setup = B.adversarial_setup(P_EX, A, "false positive test")
        self.assertTrue(open_check(P_EX, A, [2], f, s_a))
        self.assertTrue(open_check(P_EX, A, [2], f, s_b))
        j = B.judge_binding(P_EX, setup, [2], B.Opening.of(f, s_a), B.Opening.of(f, s_b))
        self.assertFalse(j["binding_broken"])
        self.assertEqual(j["reason"], "same_f")

    def test_f_equal_mod_q_is_same(self):
        setup = B.adversarial_setup(P_EX, A_EX, "mod q")
        j = B.judge_binding(P_EX, setup, T_EX, B.Opening.of(F1, S1), B.Opening.of([6, 5], S1))
        self.assertFalse(j["binding_broken"])
        self.assertEqual(j["reason"], "same_f")

    def test_short_kernel_vector_alone_is_not_success(self):
        # s + k（A k = 0、k 短い）は G s が変わるので f2 の opening にならない
        setup = B.adversarial_setup(P_EX, A_EX, "kernel only")
        s_plus_k = [[1, 0, 0, 1, -1, 0]]  # k = (0,0,0,1,-1,0) は A の核
        j = B.judge_binding(P_EX, setup, T_EX, B.Opening.of(F1, S1), B.Opening.of(F2, s_plus_k))
        self.assertFalse(j["binding_broken"])
        self.assertEqual(j["reason"], "invalid_opening_1")

    def test_opening_for_other_t_rejected(self):
        A = [[1, 2, 0, 0, 0, 0]]
        setup = B.adversarial_setup(P_EX, A, "different t")
        # (1,0) → t=1, (2,0) canonical → t=2: 同じ t ではない
        j = B.judge_binding(P_EX, setup, [1], B.Opening.of(F1, S1), B.Opening.of(F2, S2))
        self.assertFalse(j["binding_broken"])
        self.assertEqual(j["reason"], "invalid_opening_1")

    def test_malformed_opening_does_not_raise(self):
        setup = B.adversarial_setup(P_EX, A_EX, "malformed")
        j = B.judge_binding(P_EX, setup, T_EX, B.Opening.of(F1, S1), B.Opening.of(F2, [[0, 1]]))
        self.assertFalse(j["binding_broken"])

    def test_sis_check_rejects_equal_openings(self):
        r = IND.sis_collision_check(P_EX, A_EX, B.Opening.of(F1, S1), B.Opening.of(F1, S1))
        self.assertFalse(r["ok"])


class TestSetupLabels(unittest.TestCase):
    def test_random_setup_is_reproducible(self):
        a = B.random_setup(P_L1, 7)
        b = B.random_setup(P_L1, 7)
        self.assertEqual(a.kind, "random_setup")
        self.assertEqual(a.seed, 7)
        self.assertEqual(a.A, b.A)
        self.assertEqual((len(a.A), len(a.A[0])), P_L1.dims()["A"])

    def test_adversarial_setup_label_and_shape_check(self):
        s = B.adversarial_setup(P_EX, A_EX, "note")
        self.assertEqual(s.kind, "adversarial_weak_A")
        self.assertIsNone(s.seed)
        with self.assertRaises(ValueError):
            B.adversarial_setup(P_EX, [[1, 1]], "bad shape")

    def test_survey_takes_seeds_not_setup_objects(self):
        # survey は seed から random Setup を内部で作るだけで、外部の A（弱い A を含む）を受け取れない
        self.assertEqual(list(inspect.signature(B.survey_random_setups).parameters),
                         ["params", "setup_seed_start", "trials", "cfg", "verifier_seed", "total_time_limit"])

    def test_game_a_marks_rate_eligibility(self):
        r = B.run_game_a(P_EX, B.adversarial_setup(P_EX, A_EX, "weak"), cfg(), verifier_seed=0)
        self.assertEqual(r["setup"]["kind"], "adversarial_weak_A")
        self.assertFalse(r["counts_toward_random_setup_rate"])
        r2 = B.run_game_a(P_EX, B.random_setup(P_EX, 0), cfg(), verifier_seed=0)
        self.assertTrue(r2["counts_toward_random_setup_rate"])


class TestSearch(unittest.TestCase):
    def test_estimate_small(self):
        e = B.estimate_search(P_EX, max_candidates=100)
        self.assertEqual(e["q_pow_L"], 25)
        self.assertEqual(e["t_space"], 5)
        self.assertEqual(e["pigeonhole_bound"], 6)
        self.assertEqual(e["candidates_planned"], 25)
        self.assertTrue(e["full_enumeration_within_cap"])
        self.assertTrue(e["collision_guaranteed_within_cap"])
        self.assertEqual(e["search_scope"], "canonical_openings_only")

    def test_estimate_huge_does_not_expand(self):
        p = Params(q=2**61 - 1, n=1, r=32, kappa=1, tau=1, ell=2, delta=2**20)
        e = B.estimate_search(p, max_candidates=1000)
        self.assertIsNone(e["q_pow_L"])
        self.assertGreater(e["log2_q_pow_L"], 1e6)
        self.assertFalse(e["collision_guaranteed_within_cap"])

    def test_config_guards(self):
        with self.assertRaises(ValueError):
            B.SearchConfig(max_candidates=B.HARD_MAX_CANDIDATES + 1, time_limit=1.0)
        B.SearchConfig(max_candidates=B.HARD_MAX_CANDIDATES + 1, time_limit=1.0, allow_large=True)
        for tl in (0, -1, float("inf"), float("nan")):
            with self.assertRaises(ValueError):
                B.SearchConfig(max_candidates=10, time_limit=tl)
        with self.assertRaises(ValueError):
            B.SearchConfig(max_candidates=0, time_limit=1.0)
        with self.assertRaises(ValueError):
            B.SearchConfig(max_candidates=10, time_limit=1.0, progress_every=-1)
        with self.assertRaises(ValueError):
            B.SearchConfig(max_candidates=10, time_limit=1.0, order="random")  # seed 必須

    def test_collision_search_finds_canonical_collision(self):
        setup = B.random_setup(P_EX, 0)
        r = B.canonical_collision_search(P_EX, setup.A_list(), cfg())
        self.assertEqual(r["status"], "found")
        self.assertLessEqual(r["candidates_tried"], 6)  # 鳩の巣: q^{κnτ}+1
        t, o0, o1 = r["claim"]["t"], r["claim"]["opening0"], r["claim"]["opening1"]
        self.assertNotEqual(o0.f, o1.f)
        self.assertEqual(commit(P_EX, setup.A_list(), list(o0.f))[0], t)
        self.assertEqual(commit(P_EX, setup.A_list(), list(o1.f))[0], t)

    def test_candidate_budget(self):
        r = B.canonical_collision_search(P_EX, A_EX, cfg(max_candidates=1))
        self.assertEqual(r["status"], "candidate_budget_exhausted")
        self.assertEqual(r["candidates_tried"], 1)

    def test_time_limit(self):
        r = B.canonical_collision_search(P_L1, B.random_setup(P_L1, 0).A_list(),
                                         cfg(time_limit=0.5, clock=fake_clock(1.0)))
        self.assertEqual(r["status"], "time_limit")
        self.assertGreaterEqual(r["candidates_tried"], 0)
        self.assertLess(r["candidates_tried"], 5)

    def test_second_opening_exhausted(self):
        A0 = [[0] * 6]  # すべて t=0 にコミットされる弱い A
        r = B.canonical_second_opening_search(P_EX, A0, [1], exclude_f=[0, 0], cfg=cfg())
        self.assertEqual(r["status"], "exhausted_no_second_opening")
        self.assertEqual(r["candidates_tried"], 25)

    def test_second_opening_excludes_given_f(self):
        A0 = [[0] * 6]
        r = B.canonical_second_opening_search(P_EX, A0, [0], exclude_f=[0, 0], cfg=cfg())
        self.assertEqual(r["status"], "found")
        self.assertNotEqual(list(r["opening"].f), [0, 0])

    def test_progress_callback(self):
        seen = []
        c = cfg(max_candidates=10, progress_every=3, progress=seen.append)
        B.canonical_second_opening_search(P_EX, [[0] * 6], [1], exclude_f=[0, 0], cfg=c)
        self.assertEqual([x["candidates_tried"] for x in seen], [3, 6, 9])
        self.assertTrue(all(x["phase"] == "second_opening_search" for x in seen))

    def test_random_order_reproducible(self):
        A = B.random_setup(P_L1, 1).A_list()
        a = B.canonical_collision_search(P_L1, A, cfg(order="random", search_seed=5))
        b = B.canonical_collision_search(P_L1, A, cfg(order="random", search_seed=5))
        self.assertEqual(strip_timing(B.to_jsonable(a)), strip_timing(B.to_jsonable(b)))


class ReplayProver:
    """攻撃者が自分で選んだチャレンジで作った accepting transcript を再生するだけの証明者。"""

    def __init__(self, tr):
        self.tr = tr
        self.i = 0

    def first(self):
        return self.tr.y[0], self.tr.v[0]

    def respond(self, C):
        self.i += 1
        return self.tr.y[self.i], self.tr.v[self.i]


class TestInteractive(unittest.TestCase):
    def setUp(self):
        self.p = Params(q=257, n=1, r=2, kappa=1, tau=1, ell=2, delta=2)
        setup = B.random_setup(self.p, 2)
        f = list(range(self.p.L))
        t, s = commit(self.p, setup.A_list(), f)
        X = univariate_points(self.p, 3)
        self.stmt = Statement(A=setup.A_list(), t=t, X=X, u=evaluate(self.p, X, f))
        self.wit = Witness(s=s, f=f)

    def test_honest_prover_matches_run_session(self):
        rng = random.Random(9)
        Cs = [random_challenge(self.p, rng) for _ in range(self.p.ell)]
        ref = run_session(self.p, self.stmt, self.wit, lambda i: Cs[i])
        out = B.run_interactive(self.p, self.stmt, B.HonestProver(self.p, self.stmt, self.wit), random.Random(9))
        self.assertEqual(out["transcript"], ref)
        self.assertTrue(out["accepted"])
        self.assertEqual(out["challenges_issued"], self.p.ell)

    def test_driver_has_no_challenge_input(self):
        self.assertEqual(list(inspect.signature(B.run_interactive).parameters),
                         ["params", "stmt", "prover", "verifier_rng"])
        self.assertNotIn("challenges", inspect.signature(B.evaluation_binding_observation).parameters)

    def test_replayed_transcript_with_attacker_challenges_is_rejected(self):
        zero = [[0] * self.p.kappa for _ in range(self.p.r * self.p.kappa)]
        forged = run_session(self.p, self.stmt, self.wit, lambda i: zero)
        ok, _ = verify(self.p, self.stmt, forged)
        self.assertTrue(ok)  # 攻撃者指定チャレンジ下では accepting
        out = B.run_interactive(self.p, self.stmt, ReplayProver(forged), random.Random(0))
        self.assertNotEqual(out["transcript"].C, forged.C)  # 検証者自身のチャレンジが記録される
        self.assertFalse(out["accepted"])

    def test_ell1_observation_uses_fresh_challenges(self):
        A0 = [[0] * 6]
        f0, f1 = [1, 0, 0, 0], [2, 0, 0, 0]
        o0 = B.Opening.of(f0, commit(P_L1, A0, f0)[1])
        o1 = B.Opening.of(f1, commit(P_L1, A0, f1)[1])
        obs = B.evaluation_binding_observation(P_L1, A0, [0], o0, o1, points=[0], verifier_seed=11)
        self.assertEqual(obs["status"], "observed_distinct_values_both_accepted")
        self.assertEqual(obs["challenges_issued"], [1, 1])
        self.assertEqual(obs["verifier_seed"], 11)
        self.assertEqual(obs["u"], [[1], [2]])

    def test_same_function_not_counted(self):
        # q=3 では z^1 と z^3 は Z_3 上で同じ関数（フェルマー）
        p = Params(q=3, n=1, r=2, kappa=1, tau=1, ell=1, delta=2)
        A0 = [[0] * p.dims()["A"][1]]
        f0, f1 = [0, 1, 0, 0], [0, 0, 0, 1]
        o0 = B.Opening.of(f0, commit(p, A0, f0)[1])
        o1 = B.Opening.of(f1, commit(p, A0, f1)[1])
        setup = B.adversarial_setup(p, A0, "zero A")
        self.assertTrue(B.judge_binding(p, setup, [0], o0, o1)["binding_broken"])  # コミットの binding は破れる
        obs = B.evaluation_binding_observation(p, A0, [0], o0, o1, points=range(p.q), verifier_seed=0)
        self.assertEqual(obs["status"], "same_function_all_points")
        self.assertIsNone(obs["point"])

    def test_no_distinguishing_point_within_cap(self):
        A0 = [[0] * 6]
        f0, f1 = [0, 1, 0, 0], [0, 2, 0, 0]  # z=0 では両方 0
        o0 = B.Opening.of(f0, commit(P_L1, A0, f0)[1])
        o1 = B.Opening.of(f1, commit(P_L1, A0, f1)[1])
        obs = B.evaluation_binding_observation(P_L1, A0, [0], o0, o1, points=[0], verifier_seed=0)
        self.assertEqual(obs["status"], "no_distinguishing_point_within_cap")

    def test_invalid_opening_not_run(self):
        obs = B.evaluation_binding_observation(P_EX, A_EX, T_EX, B.Opening.of(F1, S1),
                                               B.Opening.of(F2, [[1, 0, 0, 0, 0, 0]]), points=[0], verifier_seed=0)
        self.assertEqual(obs["status"], "invalid_opening")

    def test_tau_gt_1_not_applicable(self):
        p = Params(q=97, n=1, r=2, kappa=1, tau=2, ell=0, delta=8)
        A = B.random_setup(p, 0).A_list()
        f0 = [1, 0, 0, 0]
        t, s = commit(p, A, f0)
        o = B.Opening.of(f0, s)
        obs = B.evaluation_binding_observation(p, A, t, o, o, points=[0], verifier_seed=0)
        self.assertEqual(obs["status"], "not_applicable_tau_gt_1")


class TestGameA(unittest.TestCase):
    def test_random_setup_tiny_break(self):
        r = B.run_game_a(P_EX, B.random_setup(P_EX, 3), cfg(), verifier_seed=1)
        self.assertEqual(r["outcome"], "binding_broken")
        self.assertEqual(r["setup"]["seed"], 3)
        self.assertTrue(r["judge"]["binding_broken"])
        self.assertIn(r["evaluation"]["status"], B.EVAL_STATUSES)
        self.assertEqual(r["estimate"]["search_scope"], "canonical_openings_only")
        self.assertIn("counts", r)

    def test_outcomes_for_budget_and_time(self):
        s = B.random_setup(P_L1, 0)
        r = B.run_game_a(P_L1, s, cfg(max_candidates=1), verifier_seed=0)
        self.assertEqual(r["outcome"], "candidate_budget_exhausted")
        r = B.run_game_a(P_L1, s, cfg(time_limit=0.5, clock=fake_clock(1.0)), verifier_seed=0)
        self.assertEqual(r["outcome"], "time_limit")
        self.assertIsNone(r["judge"])

    def test_reproducible(self):
        a = B.to_jsonable(B.run_game_a(P_L1, B.random_setup(P_L1, 4), cfg(), verifier_seed=2))
        b = B.to_jsonable(B.run_game_a(P_L1, B.random_setup(P_L1, 4), cfg(), verifier_seed=2))
        self.assertEqual(strip_timing(a), strip_timing(b))

    def test_survey_records_seeds_and_denominator(self):
        r = B.survey_random_setups(P_EX, 0, 5, cfg(), verifier_seed=0)
        self.assertEqual(r["setup_seed_range"], {"start": 0, "stop": 5})
        self.assertEqual([x["setup_seed"] for x in r["per_trial"]], [0, 1, 2, 3, 4])
        self.assertEqual(r["trials"], 5)
        self.assertEqual(sum(r["counts"].values()), 5)
        self.assertEqual(r["success_rate"], r["counts"].get("binding_broken", 0) / 5)
        self.assertEqual(len(r["per_trial"]), 5)

    def test_survey_overall_time_limit(self):
        r = B.survey_random_setups(P_EX, 0, 5, cfg(clock=fake_clock(1.0)), verifier_seed=0, total_time_limit=3.0)
        self.assertGreater(r["counts"].get("not_run_time_limit", 0), 0)
        self.assertEqual(r["trials"], 5)


class TestGameB(unittest.TestCase):
    def run_b(self, **kw):
        base = dict(setup_seed=0, witness_seed=1, verifier_seed=2, eval_verifier_seed=3, extra_sessions=6)
        base.update(kw)
        c = base.pop("cfg", cfg())
        return B.run_game_b(P_L1, cfg=c, **base)

    def test_end_to_end_break_after_recovery(self):
        r = self.run_b()
        self.assertEqual(r["collection"]["sessions"], P_L1.r**P_L1.ell + 6)
        self.assertTrue(all(r["collection"]["accepted"]))
        self.assertEqual(r["attack"]["recover_status"], "recovered")
        self.assertIn(r["outcome"], ("binding_broken", "exhausted_no_second_opening"))
        self.assertTrue(r["truth_check"]["recovered_f_equals_true_f"])
        if r["outcome"] == "binding_broken":
            self.assertTrue(r["judge"]["binding_broken"])
            self.assertFalse(r["truth_check"]["second_f_equals_true_f"])

    def test_some_seed_breaks(self):
        outs = [self.run_b(setup_seed=s)["outcome"] for s in range(4)]
        self.assertIn("binding_broken", outs)

    def test_public_view_fields(self):
        fields = {f.name for f in dataclasses.fields(B.PublicView)}
        self.assertEqual(fields, {"params", "A", "t", "X", "u", "transcripts"})
        self.assertEqual(list(inspect.signature(B.game_b_attack).parameters), ["view", "cfg"])

    def test_public_view_contains_no_witness(self):
        p = P_L1
        setup = B.random_setup(p, 0)
        f = [1, 2, 3, 4]
        t, s = commit(p, setup.A_list(), f)
        X = univariate_points(p, 2)
        stmt = Statement(A=setup.A_list(), t=t, X=X, u=evaluate(p, X, f))
        tr = run_session(p, stmt, Witness(s=s, f=f), lambda i: random_challenge(p, random.Random(0)))
        view = B.make_public_view(p, stmt, [tr])

        def walk(o):
            self.assertNotIsInstance(o, Witness)
            self.assertNotIsInstance(o, B.Opening)
            if isinstance(o, (list, tuple)):
                for x in o:
                    walk(x)
            elif dataclasses.is_dataclass(o) and not isinstance(o, type):
                for fld in dataclasses.fields(o):
                    walk(getattr(o, fld.name))

        walk(view)
        # 収集側のリストを後から書き換えても view は変わらない（独立コピー）
        tr.y[0][0] += 1
        self.assertNotEqual(view.transcripts[0].y[0][0], tr.y[0][0])

    def test_attack_uses_only_recover_output(self):
        fake = Witness(s=[[0] * P_L1.s_len(0), [0] * P_L1.s_len(1)], f=[4, 4, 4, 4])
        fake_res = RecoveryResult("recovered", fake, [], [])
        with mock.patch("cmnw24_recovery.recovery.recover", return_value=fake_res) as m:
            r = self.run_b()
        m.assert_called_once()
        self.assertEqual(list(r["attack"]["recovered_opening"]["f"]), [4, 4, 4, 4])
        self.assertFalse(r["truth_check"]["recovered_f_equals_true_f"])
        if r["judge"] is not None:
            self.assertFalse(r["judge"]["binding_broken"])  # 偽の opening は独立検査で落ちる
        self.assertNotEqual(r["outcome"], "binding_broken")

    def test_recovery_failure_stops_attack(self):
        fake_res = RecoveryResult("rank_deficient", None, [], [])
        with mock.patch("cmnw24_recovery.recovery.recover", return_value=fake_res):
            r = self.run_b()
        self.assertEqual(r["outcome"], "recovery_failed")
        self.assertEqual(r["attack"]["recover_status"], "rank_deficient")
        self.assertEqual(r["attack"]["candidates_tried"], 0)
        self.assertIsNone(r["judge"])

    def test_insufficient_sessions_is_recovery_failure(self):
        r = self.run_b(extra_sessions=-1)  # r^ℓ − 1 = 1 件
        self.assertEqual(r["collection"]["sessions"], 1)
        self.assertEqual(r["outcome"], "recovery_failed")
        self.assertEqual(r["attack"]["recover_status"], "rank_deficient")

    def test_rejected_transcripts_are_excluded(self):
        r = self.run_b(tamper=[0, 1])
        self.assertEqual(r["attack"]["rejected"], [0, 1])
        self.assertEqual(r["attack"]["recover_status"], "recovered")
        n = P_L1.r**P_L1.ell + 6
        r2 = self.run_b(tamper=list(range(n)))
        self.assertEqual(r2["outcome"], "recovery_failed")
        self.assertEqual(r2["attack"]["recover_status"], "no_valid_transcripts")

    def test_truth_only_in_runner(self):
        r = self.run_b()
        self.assertNotIn("truth_check", r["attack"])
        self.assertIn("truth_check", r)

    def test_time_limit(self):
        r = self.run_b(cfg=cfg(time_limit=0.5, clock=fake_clock(1.0)))
        self.assertEqual(r["outcome"], "time_limit")

    def test_reproducible(self):
        a = B.to_jsonable(self.run_b())
        b = B.to_jsonable(self.run_b())
        self.assertEqual(strip_timing(a), strip_timing(b))
        for k in ("setup_seed", "witness_seed", "verifier_seed", "eval_verifier_seed"):
            self.assertIn(k, a["seeds"])

    def test_claim_judged_against_observed_t(self):
        # 攻撃者が「別の t」に対する有効な衝突を出しても、観測した t で判定するので成功にしない
        observed_t = self.run_b()["claim"]["t"]
        A = B.random_setup(P_L1, 0).A_list()
        res = B.canonical_collision_search(P_L1, A, cfg())
        seed = 0
        while res["claim"]["t"] == observed_t:  # 観測 t と異なる衝突を作る（別 seed の search 順で）
            seed += 1
            res = B.canonical_collision_search(P_L1, A, cfg(order="random", search_seed=seed))
        fake_attack = {"status": "found", "recover_status": "recovered", "rejected": [], "candidates_tried": 0,
                       "recovered_opening": None, "claim": res["claim"]}
        with mock.patch.object(B, "game_b_attack", return_value=fake_attack):
            r = self.run_b()
        self.assertNotEqual(r["outcome"], "binding_broken")
        self.assertEqual(r["judge"]["t"], observed_t)
        self.assertFalse(r["judge"]["binding_broken"])

    def test_tamper_index_validated(self):
        with self.assertRaises(ValueError):
            self.run_b(tamper=[10_000])
        with self.assertRaises(ValueError):
            self.run_b(tamper=[-1])

    def test_session_cap(self):
        with self.assertRaises(ValueError):
            self.run_b(extra_sessions=B.MAX_SESSIONS)
        with self.assertRaises(ValueError):
            self.run_b(extra_sessions=-P_L1.r**P_L1.ell)  # 0 件


# 実験 PC 向けの大きい q（2^61−1 は素数）。巨大な列挙・行列は作らないことを確かめる。
Q_BIG = 2**61 - 1
P_BIG = Params(q=Q_BIG, n=1, r=2, kappa=1, tau=1, ell=1, delta=2**31)  # α=2, L=4


class ManualClock:
    """手で進める時計（recover の所要時間を模擬する）。"""

    def __init__(self):
        self.t = 0.0

    def __call__(self):
        return self.t


class TestLargeParameterSafety(unittest.TestCase):
    def test_game_b_eval_points_are_lazy_and_capped(self):
        # 判定・攻撃を差し替えて評価観測まで進め、渡される評価点が実体リストでないことを確認する
        dummy = B.Opening.of([0] * P_BIG.L, [[0] * P_BIG.s_len(0), [0] * P_BIG.s_len(1)])
        fake_attack = {"status": "found", "recover_status": "recovered", "rejected": [], "candidates_tried": 0,
                       "recovered_opening": None, "claim": {"t": [0], "opening0": dummy, "opening1": dummy}}
        seen = {}

        def fake_eval(p, A, t, o0, o1, points, seed, max_points):
            seen["type"] = type(points)
            seen["first"] = list(itertools.islice(points, 3))
            seen["max_points"] = max_points
            return {"status": "invalid_opening"}

        with mock.patch.object(B, "game_b_attack", return_value=fake_attack), \
                mock.patch.object(B, "judge_binding", return_value={"binding_broken": True}), \
                mock.patch.object(B, "evaluation_binding_observation", side_effect=fake_eval):
            r = B.run_game_b(P_BIG, setup_seed=0, witness_seed=1, verifier_seed=2, eval_verifier_seed=3,
                             extra_sessions=2, cfg=cfg(), eval_max_points=7)
        self.assertEqual(r["outcome"], "binding_broken")
        self.assertNotIn(seen["type"], (list, tuple))
        self.assertEqual(len(seen["first"]), 3)
        self.assertEqual(seen["max_points"], 7)

    def test_evaluation_scans_only_max_points_of_infinite_stream(self):
        A0 = [[0] * 6]
        f = [0, 1, 0, 0]
        o = B.Opening.of(f, commit(P_L1, A0, f)[1])
        obs = B.evaluation_binding_observation(P_L1, A0, [0], o, o, points=itertools.count(), verifier_seed=0,
                                               max_points=4)
        self.assertEqual(obs["points_examined"], 4)
        self.assertEqual(obs["status"], "no_distinguishing_point_within_cap")
        for bad in (0, -1, B.MAX_EVAL_POINTS + 1):
            with self.assertRaises(ValueError):
                B.evaluation_binding_observation(P_L1, A0, [0], o, o, points=[0], verifier_seed=0, max_points=bad)

    def test_estimate_large_k_no_overflow(self):
        p = Params(q=Q_BIG, n=4, r=2, kappa=32, tau=1, ell=0, delta=2**31)  # κnτ=128 → q^{κnτ} ≈ 2^7808
        e = B.estimate_search(p, max_candidates=10)
        self.assertIsNone(e["t_space"])
        self.assertIsNone(e["birthday_estimate"])
        self.assertTrue(math.isfinite(e["log2_birthday_estimate"]))
        self.assertAlmostEqual(e["log2_birthday_estimate"], 0.5 * math.log2(math.pi / 2) + 128 * math.log2(Q_BIG) / 2)
        self.assertFalse(e["collision_guaranteed_within_cap"])
        q = 2**127 - 1  # さらに大きい q と k
        e2 = B.estimate_search(Params(q=q, n=8, r=2, kappa=64, tau=2, ell=1, delta=2**64), max_candidates=10)
        self.assertIsNone(e2["birthday_estimate"])
        self.assertGreater(e2["log2_birthday_estimate"], 1e4)
        B.to_jsonable(e2)  # JSON 化でも落ちない

    def test_game_b_stops_after_recover_overruns_deadline(self):
        clock = ManualClock()
        real_recover = B._recovery.recover

        def slow_recover(*a, **k):
            res = real_recover(*a, **k)
            clock.t += 100.0  # recover が時間制限を大きく超えた
            return res

        c = cfg(time_limit=10.0, clock=clock)
        with mock.patch("cmnw24_recovery.recovery.recover", side_effect=slow_recover), \
                mock.patch.object(B, "canonical_second_opening_search") as search:
            r = B.run_game_b(P_L1, setup_seed=0, witness_seed=1, verifier_seed=2, eval_verifier_seed=3,
                             extra_sessions=6, cfg=c)
        search.assert_not_called()
        self.assertEqual(r["outcome"], "time_limit")
        self.assertEqual(r["attack"]["status"], "time_limit")
        self.assertEqual(r["attack"]["phase"], "after_recover")
        self.assertEqual(r["attack"]["candidates_tried"], 0)
        self.assertGreaterEqual(r["attack"]["recover_clock_seconds"], 100.0)
        self.assertTrue(r["time_limit_is_soft"])

    def test_search_gets_only_remaining_time_after_recover(self):
        clock = ManualClock()
        real_recover = B._recovery.recover

        def recover_6s(*a, **k):
            res = real_recover(*a, **k)
            clock.t += 6.0
            return res

        got = {}

        def fake_search(p, A, t, exclude_f, cfg):
            got["time_limit"] = cfg.time_limit
            return {"status": "candidate_budget_exhausted", "opening": None, "candidates_tried": 0,
                    "search_seconds": 0.0, "search_scope": B.SEARCH_SCOPE}

        with mock.patch("cmnw24_recovery.recovery.recover", side_effect=recover_6s), \
                mock.patch.object(B, "canonical_second_opening_search", side_effect=fake_search):
            B.run_game_b(P_L1, setup_seed=0, witness_seed=1, verifier_seed=2, eval_verifier_seed=3,
                         extra_sessions=6, cfg=cfg(time_limit=10.0, clock=clock))
        self.assertAlmostEqual(got["time_limit"], 4.0)

    def test_collection_memory_cap(self):
        with mock.patch.object(B, "MAX_RESOURCE_BYTES", 10):
            with self.assertRaises(ValueError):
                B.run_game_b(P_L1, setup_seed=0, witness_seed=1, verifier_seed=2, eval_verifier_seed=3,
                             extra_sessions=6, cfg=cfg())
        r = B.run_game_b(P_L1, setup_seed=0, witness_seed=1, verifier_seed=2, eval_verifier_seed=3,
                         extra_sessions=6, cfg=cfg())
        self.assertGreater(r["collection_estimate"]["bytes_rough"], 0)
        self.assertEqual(r["collection_estimate"]["sessions"], P_L1.r**P_L1.ell + 6)


class Sentinel(Exception):
    """preflight より前に巨大な確保が始まったことを示す（RED で実際に確保させないための番兵）。"""


def _boom(*a, **k):
    raise Sentinel("preflight 前に巨大な処理へ進んだ")


# 問題 1 の再現値: float(2^53) + 1.0 は 2^53 に丸められ、偽の (I⊗A)s_0 = t が成り立ってしまう
P_F = Params(q=2**61 - 1, n=1, r=2, kappa=1, tau=1, ell=0, delta=2**31)  # α=2, L=2, β=2^31
A_FLOAT = [[float(2**53), 1.0, float(2**53), 0.0]]
A_EXACT = [[2**53, 1, 2**53, 0]]
S0_F, S1_F = [[1, 1, 0, 0]], [[0, 0, 1, 0]]
F0_F, F1_F = [1 + 2**31, 0], [0, 1]
T_F = [2**53]


class TestStrictIntegerInputs(unittest.TestCase):
    def test_reproduction_values_by_hand(self):
        # 独立な期待値: 厳密整数では A s0 − A s1 = 1、float では差が 0 に丸められる
        self.assertEqual(P_F.alpha, 2)
        self.assertEqual(sum(a * b for a, b in zip(A_EXACT[0], S0_F[0])) - sum(a * b for a, b in zip(A_EXACT[0], S1_F[0])), 1)
        self.assertEqual(sum(a * b for a, b in zip(A_FLOAT[0], S0_F[0])), sum(a * b for a, b in zip(A_FLOAT[0], S1_F[0])))
        # G s0 = (1 + 2^31·1, 0)、G s1 = (0, 1)
        self.assertEqual(IND.matvec(IND.gadget_dense(P_F, 2), S0_F[0]), F0_F)
        self.assertEqual(IND.matvec(IND.gadget_dense(P_F, 2), S1_F[0]), F1_F)

    def test_adversarial_setup_rejects_float_and_bool(self):
        with self.assertRaises(ValueError):
            B.adversarial_setup(P_F, A_FLOAT, "float")
        with self.assertRaises(ValueError):
            B.adversarial_setup(P_EX, [[True, 1, 0, 0, 0, 0]], "bool")

    def test_independent_check_rejects_float_A(self):
        r = IND.independent_open_check(P_F, A_FLOAT, T_F, F0_F, S0_F)
        self.assertFalse(r["ok"])
        self.assertIn("type: A", r["failures"])
        # 厳密整数の A なら A s0 = 2^53 + 1 ≠ t なので不受理（s1 は受理）
        self.assertFalse(IND.independent_open_check(P_F, A_EXACT, T_F, F0_F, S0_F)["ok"])
        self.assertTrue(IND.independent_open_check(P_F, A_EXACT, T_F, F1_F, S1_F)["ok"])

    def test_judge_rejects_float_setup_record(self):
        # adversarial_setup を経由せず SetupRecord を直接作っても成功にならない
        rec = B.SetupRecord("adversarial_weak_A", tuple(tuple(r) for r in A_FLOAT), None, "direct")
        j = B.judge_binding(P_F, rec, T_F, B.Opening.of(F0_F, S0_F), B.Opening.of(F1_F, S1_F))
        self.assertFalse(j["binding_broken"])
        self.assertEqual(j["reason"], "malformed_input")
        self.assertIsNone(j["sis"])
        rec2 = B.SetupRecord("adversarial_weak_A", tuple(tuple(r) for r in A_EXACT), None, "exact")
        j2 = B.judge_binding(P_F, rec2, T_F, B.Opening.of(F0_F, S0_F), B.Opening.of(F1_F, S1_F))
        self.assertFalse(j2["binding_broken"])
        self.assertEqual(j2["reason"], "invalid_opening_0")

    def test_sis_check_rejects_float_A(self):
        r = IND.sis_collision_check(P_F, A_FLOAT, B.Opening.of(F0_F, S0_F), B.Opening.of(F1_F, S1_F))
        self.assertFalse(r["ok"])
        self.assertEqual(r["failure"], "malformed_input")

    def test_bool_and_float_in_public_values_rejected(self):
        setup = B.adversarial_setup(P_EX, A_EX, "strict")
        good0, good1 = B.Opening.of(F1, S1), B.Opening.of(F2, S2)
        cases = [
            ([True], good0, good1),                                          # t に bool
            ([1.0], good0, good1),                                           # t に float
            (T_EX, B.Opening.of([1.0, 0], S1), good1),                       # f に float
            (T_EX, B.Opening.of([True, False], S1), good1),                  # f に bool
            (T_EX, good0, B.Opening.of(F2, [[0, 1.0, 0, 0, 0, 0]])),          # s に float
            (T_EX, good0, B.Opening.of(F2, [[False, True, 0, 0, 0, 0]])),     # s に bool
        ]
        for t, o0, o1 in cases:
            with self.subTest(t=t, o0=o0, o1=o1):
                j = B.judge_binding(P_EX, setup, t, o0, o1)
                self.assertFalse(j["binding_broken"])
                self.assertEqual(j["reason"], "malformed_input")
        bad_params = dataclasses.replace(P_EX, q=5.0)
        with self.assertRaises(ValueError):
            IND.independent_open_check(bad_params, A_EX, T_EX, F1, S1)

    def test_evaluation_rejects_float_A(self):
        obs = B.evaluation_binding_observation(P_F, A_FLOAT, T_F, B.Opening.of(F0_F, S0_F),
                                               B.Opening.of(F1_F, S1_F), points=[0], verifier_seed=0)
        self.assertEqual(obs["status"], "invalid_opening")


class TestResourcePreflight(unittest.TestCase):
    P_DEEP = Params(q=5, n=1, r=2, kappa=1, tau=1, ell=30, delta=2)  # L = 2^31

    def test_game_b_rejects_before_allocation(self):
        with mock.patch.object(B, "random_setup", side_effect=_boom), mock.patch.object(B, "commit", side_effect=_boom):
            with self.assertRaises(ValueError) as cm:
                B.run_game_b(self.P_DEEP, setup_seed=0, witness_seed=1, verifier_seed=2, eval_verifier_seed=3,
                             extra_sessions=1 - 2**30, cfg=cfg())
        self.assertIn("preflight", str(cm.exception))

    def test_game_a_rejects_before_allocation(self):
        setup = B.SetupRecord("random_setup", ((0,) * 4,), 0, "dummy")
        with mock.patch.object(B, "_candidates", side_effect=_boom), mock.patch.object(B, "commit", side_effect=_boom):
            with self.assertRaises(ValueError):
                B.run_game_a(self.P_DEEP, setup, cfg(max_candidates=1), verifier_seed=0)

    def test_huge_exponent_is_not_expanded(self):
        p = Params(q=5, n=1, r=2, kappa=1, tau=1, ell=10**6, delta=2)
        e = B.estimate_search(p, max_candidates=10)
        self.assertTrue(e["too_large"])
        self.assertIsNone(e["q_pow_L"])
        self.assertAlmostEqual(e["log2_L"], (10**6 + 1) * 1.0)
        pf = B.resource_preflight(p, "B", max_candidates=10, sessions=None, extra_sessions=0)
        self.assertFalse(pf["ok"])
        self.assertIsNone(pf["bytes_rough"])
        with mock.patch.object(B, "random_setup", side_effect=_boom):
            with self.assertRaises(ValueError):
                B.run_game_b(p, setup_seed=0, witness_seed=1, verifier_seed=2, eval_verifier_seed=3,
                             extra_sessions=0, cfg=cfg())
        with self.assertRaises(ValueError):
            B.run_game_a(p, B.SetupRecord("random_setup", ((0,) * 6,), 0, "dummy"), cfg(), verifier_seed=0)

    def test_preflight_components_small(self):
        # P_L1: α=3, L=4, s_0 長 6, s_1 長 12 → witness = 4 + 6 + 12 = 22 整数
        pf = B.resource_preflight(P_L1, "A", max_candidates=100)
        self.assertTrue(pf["ok"])
        self.assertEqual(pf["components_ints"]["witness"], 22)
        # 予定候補数 min(100, 5^4=625) = 100 件 × (f 4 + t 1) 整数
        self.assertEqual(pf["components_ints"]["collision_dict"], 100 * (4 + 1))
        pb = B.resource_preflight(P_L1, "B", max_candidates=100, extra_sessions=6)
        self.assertTrue(pb["ok"])
        self.assertEqual(pb["sessions"], 8)
        for key in ("witness", "transcripts", "recover", "independent_check", "search"):
            self.assertIn(key, pb["components_ints"])
        self.assertEqual(pb["bytes_rough"], pb["bytes_per_int_assumed"] * sum(pb["components_ints"].values()))
        self.assertIn("上限を保証しない", pb["note"])


class TestSurveyLazy(unittest.TestCase):
    def test_setups_generated_lazily_within_total_budget(self):
        calls = []
        real = B.random_setup

        def spy(p, seed):
            calls.append(seed)
            return real(p, seed)

        clock = fake_clock(1.0)
        with mock.patch.object(B, "random_setup", side_effect=spy):
            r = B.survey_random_setups(P_EX, 100, 10**9, cfg(clock=clock), verifier_seed=0, total_time_limit=3.0)
        self.assertEqual(r["trials"], 10**9)
        ran = [x["setup_seed"] for x in r["per_trial"]]
        self.assertEqual(calls, ran)  # 実行した試行の分だけ生成（期限後の生成なし）
        self.assertLess(len(calls), 5)
        self.assertEqual(r["counts"]["not_run_time_limit"], 10**9 - len(ran))
        self.assertEqual(len(r["per_trial"]), len(ran))  # 未実行の試行を 1 件ずつ確保しない

    def test_trial_time_capped_by_total_budget(self):
        seen = []
        real = B.run_game_a

        def spy(p, setup, c, *a, **k):
            seen.append(c.time_limit)
            return real(p, setup, c, *a, **k)

        clock = ManualClock()
        with mock.patch.object(B, "run_game_a", side_effect=spy):
            B.survey_random_setups(P_EX, 0, 1, cfg(time_limit=30.0, clock=clock), verifier_seed=0, total_time_limit=2.0)
        self.assertEqual(seen, [2.0])


class TestEvaluationScope(unittest.TestCase):
    P_K2 = Params(q=5, n=1, r=2, kappa=2, tau=1, ell=0, delta=2)  # κn=2, L=4, |t|=2

    def test_block_vector_not_applicable_but_binding_unchanged(self):
        A0 = [[0] * 6]
        f0, f1 = [1, 0, 0, 0], [2, 0, 0, 0]
        o0 = B.Opening.of(f0, commit(self.P_K2, A0, f0)[1])
        o1 = B.Opening.of(f1, commit(self.P_K2, A0, f1)[1])
        j = B.judge_binding(self.P_K2, B.adversarial_setup(self.P_K2, A0, "zero"), [0, 0], o0, o1)
        self.assertTrue(j["binding_broken"])
        obs = B.evaluation_binding_observation(self.P_K2, A0, [0, 0], o0, o1, points=[0], verifier_seed=0)
        self.assertEqual(obs["status"], "not_applicable_block_vector")
        self.assertIn(obs["status"], B.EVAL_STATUSES)
        for p in (Params(q=97, n=2, r=2, kappa=1, tau=1, ell=0, delta=8),):
            r = B.run_game_a(p, B.random_setup(p, 0), cfg(), verifier_seed=0)
            self.assertEqual(r["outcome"], "binding_broken")
            self.assertEqual(r["evaluation"]["status"], "not_applicable_block_vector")

    def _same_at_zero(self):
        A0 = [[0] * 6]
        f0, f1 = [0, 1, 0, 0], [0, 2, 0, 0]
        return A0, B.Opening.of(f0, commit(P_L1, A0, f0)[1]), B.Opening.of(f1, commit(P_L1, A0, f1)[1])

    def test_repeated_point_stream_stops_by_consumed_cap_default(self):
        A0, o0, o1 = self._same_at_zero()
        pulls = []

        def gen():
            for _ in range(100_000):
                pulls.append(1)
                yield 0

        obs = B.evaluation_binding_observation(P_L1, A0, [0], o0, o1, points=gen(), verifier_seed=0, max_points=5)
        self.assertLessEqual(len(pulls), 20)  # 既定の消費上限 = 4 × max_points
        self.assertEqual(obs["points_examined"], 1)
        self.assertEqual(obs["status"], "no_distinguishing_point_within_cap")

    def test_repeated_point_stream_explicit_consumed_cap(self):
        A0, o0, o1 = self._same_at_zero()
        obs = B.evaluation_binding_observation(P_L1, A0, [0], o0, o1, points=itertools.repeat(0), verifier_seed=0,
                                               max_points=5, max_consumed=50)
        self.assertEqual(obs["points_consumed"], 50)
        self.assertEqual(obs["points_examined"], 1)
        with self.assertRaises(ValueError):
            B.evaluation_binding_observation(P_L1, A0, [0], o0, o1, points=[0], verifier_seed=0, max_consumed=0)


class TestGameBCopyDeadline(unittest.TestCase):
    def test_search_budget_recomputed_after_public_view_copy(self):
        clock = ManualClock()
        got = []

        def consuming_copy(*args, **kwargs):
            view = original(*args, **kwargs)
            clock.t += 6.0
            return view

        original = B.make_public_view
        real_recover = B._recovery.recover

        def consuming_recover(*args, **kwargs):
            result = real_recover(*args, **kwargs)
            clock.t += 6.0
            return result

        with mock.patch.object(B, "make_public_view", side_effect=consuming_copy), \
                mock.patch("cmnw24_recovery.recovery.recover", side_effect=consuming_recover), \
                mock.patch.object(B, "canonical_second_opening_search") as search:
            result = B.run_game_b(P_L1, setup_seed=0, witness_seed=1, verifier_seed=2, eval_verifier_seed=3,
                                  extra_sessions=6, cfg=cfg(time_limit=10.0, clock=clock))
        search.assert_not_called()
        self.assertEqual(result["outcome"], "time_limit")


class TestExpandedResourcePreflight(unittest.TestCase):
    def test_a_matrix_and_recovery_echelon_terms_are_counted_without_allocation(self):
        p = Params(q=5, n=10_000, r=2, kappa=1, tau=1, ell=0, delta=2)
        pf = B.resource_preflight(p, "A", 1)
        self.assertGreaterEqual(pf["components_ints"].get("A_matrix", 0), 600_000_000)
        p2 = Params(q=5, n=1, r=2, kappa=1, tau=1, ell=14, delta=2)
        pf2 = B.resource_preflight(p2, "B", 1, sessions=2**14)
        self.assertGreaterEqual(pf2["components_ints"].get("recover_echelon", 0), 268_435_456)


class TestSurveyTimeValidation(unittest.TestCase):
    def test_api_rejects_nonfinite_or_nonpositive_total_time_before_setup(self):
        for limit in (float("nan"), float("inf"), -1.0, 0.0):
            with self.subTest(limit=limit), mock.patch.object(B, "random_setup", side_effect=_boom):
                with self.assertRaises(ValueError):
                    B.survey_random_setups(P_EX, 0, 1, cfg(), total_time_limit=limit)

    def test_public_view_copy_overrun_skips_recover(self):
        clock = ManualClock()
        real = B.make_public_view

        def slow_copy(*a, **k):
            v = real(*a, **k)
            clock.t += 100.0
            return v

        with mock.patch.object(B, "make_public_view", side_effect=slow_copy), \
                mock.patch("cmnw24_recovery.recovery.recover", side_effect=_boom) as rec:
            r = B.run_game_b(P_L1, setup_seed=0, witness_seed=1, verifier_seed=2, eval_verifier_seed=3,
                             extra_sessions=6, cfg=cfg(time_limit=10.0, clock=clock))
        rec.assert_not_called()
        self.assertEqual(r["outcome"], "time_limit")
        self.assertEqual(r["phase"], "public_view_copy")
        self.assertTrue(r["time_limit_is_soft"])

    def test_attack_internal_copy_overrun_skips_recover(self):
        p = P_L1
        setup = B.random_setup(p, 0)
        f = [1, 2, 3, 4]
        t, s = commit(p, setup.A_list(), f)
        X = univariate_points(p, 2)
        stmt = Statement(A=setup.A_list(), t=t, X=X, u=evaluate(p, X, f))
        tr = run_session(p, stmt, Witness(s=s, f=f), lambda i: random_challenge(p, random.Random(0)))
        view = B.make_public_view(p, stmt, [tr])
        clock = ManualClock()
        real_thaw = B._thaw

        def slow_thaw(x):
            clock.t += 100.0
            return real_thaw(x)

        with mock.patch.object(B, "_thaw", side_effect=slow_thaw), \
                mock.patch("cmnw24_recovery.recovery.recover", side_effect=_boom) as rec:
            out = B.game_b_attack(view, cfg(time_limit=10.0, clock=clock))
        rec.assert_not_called()
        self.assertEqual(out["status"], "time_limit")
        self.assertEqual(out["phase"], "before_recover")
        self.assertIsNone(out["recover_status"])


class TestBlockwiseIndependentCheck(unittest.TestCase):
    def test_blockwise_agrees_with_dense_on_small_honest_and_tampered(self):
        for p in TestIndependentArithmetic.PARAMS:
            with self.subTest(p=p):
                rng = random.Random(11)
                A = B.random_setup(p, 5).A_list()
                f = [rng.randrange(p.q) for _ in range(p.L)]
                t, s = commit(p, A, f)
                dense = IND.independent_open_check(p, A, t, f, s)
                blockwise = IND.independent_open_check_blockwise(p, A, t, f, s)
                self.assertTrue(dense["ok"], dense["failures"])
                self.assertEqual(blockwise, dense)
                bad = [list(x) for x in s]
                bad[0][0] ^= 1
                self.assertFalse(IND.independent_open_check_blockwise(p, A, t, f, bad)["ok"])

    def test_blockwise_large_l15_zero_A_breaks_binding(self):
        p = Params(q=1152921504606846883, n=1, r=32, kappa=1, tau=1, ell=2, delta=2**20)
        A = [[0] * (p.r * p.n * p.alpha)]
        delta = [0] * (p.r * p.n * p.alpha)
        delta[0] = 1
        s_top = [0] * p.s_len(2)
        s_top[:len(delta)] = delta
        f = gadget(s_top, p.n, p.alpha, p.delta, p.q, p.gadget_layout)
        s1 = [[0] * p.s_len(j) for j in range(p.ell)] + [s_top]
        op0 = B.Opening.of([0] * p.L, [[0] * p.s_len(j) for j in range(p.ell + 1)])
        op1 = B.Opening.of(f, s1)
        self.assertTrue(open_check(p, A, [0], list(op0.f), [list(x) for x in op0.s]))
        self.assertTrue(open_check(p, A, [0], list(op1.f), [list(x) for x in op1.s]))
        setup = B.adversarial_setup(p, A, "blockwise L15 zero A")
        j = B.judge_binding(p, setup, [0], op0, op1, checker="blockwise")
        self.assertTrue(j["binding_broken"], j)
        self.assertEqual(j["independent_check_mode"], "blockwise")
        self.assertTrue(j["sis"]["ok"])
        self.assertEqual(j["sis"]["delta_norm"], 1)

    def test_invalid_checker_is_rejected(self):
        with self.assertRaises(ValueError):
            B.judge_binding(P_EX, B.adversarial_setup(P_EX, A_EX, "bad checker"), T_EX,
                            B.Opening.of(F1, S1), B.Opening.of(F2, S2), checker="unknown")


if __name__ == "__main__":
    unittest.main()
