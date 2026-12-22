"""chapter §1.2 の ZK/masking sketch を自然に commitment へ使った場合の監査テスト。

対象は full version ではなく、chapter の mask `y` と `w = (I⊗A)y` から
素直に作れる randomized commitment の toy モデルである。
"""

import unittest

from cmnw24_recovery.binding import random_setup
from cmnw24_recovery.mno26_hiding_variant import (
    all_box_masks,
    all_uniform_masks,
    assumed_param_audit,
    dichotomy_audit,
    exact_mask_tv,
    make_masked_commitment,
    masked_open_check,
    pair_binding_shift_attack,
    pair_commitment,
    pair_open_check,
    single_binding_shift_attack,
    zero_mask,
)
from cmnw24_recovery.params import Params


def toy_params():
    return Params(q=7, n=1, r=2, kappa=1, tau=1, ell=2, delta=2, beta=1)


class TestMaskedCommitmentHiding(unittest.TestCase):
    def setUp(self):
        self.p = toy_params()
        self.A = random_setup(self.p, 0).A_list()
        self.f0 = [0] * self.p.L
        self.f1 = [0] * self.p.L
        self.f1[0] = 1

    def test_uniform_mask_is_perfectly_hiding_in_toy(self):
        tv, _ = exact_mask_tv(self.p, self.A, self.f0, self.f1,
                              all_uniform_masks(self.p))
        self.assertEqual(tv, 0.0)

    def test_zero_mask_is_completely_distinguishable(self):
        tv, _ = exact_mask_tv(self.p, self.A, self.f0, self.f1,
                              [zero_mask(self.p)])
        self.assertEqual(tv, 1.0)

    def test_short_mask_is_not_perfectly_hiding(self):
        tv, _ = exact_mask_tv(self.p, self.A, self.f0, self.f1,
                              all_box_masks(self.p, 1))
        self.assertGreater(tv, 0.0)

    def test_masked_open_check_accepts_honest_opening(self):
        y = zero_mask(self.p)
        t_prime, s = make_masked_commitment(self.p, self.A, self.f0, y)
        self.assertTrue(masked_open_check(self.p, self.A, t_prime, self.f0, s, y,
                                          mask_bound=1))

    def test_single_commitment_binding_shift_attack_succeeds(self):
        attack = single_binding_shift_attack(self.p, self.A, self.f0, self.f1,
                                             mask_bound=1)
        self.assertTrue(attack["binding_broken"])
        self.assertTrue(attack["open0_accepted"])
        self.assertTrue(attack["open1_accepted"])
        self.assertNotEqual(attack["f0"], attack["f1"])
        self.assertEqual(attack["t_prime0"], attack["t_prime1"])

    def test_single_attack_fails_for_zero_mask_bound(self):
        attack = single_binding_shift_attack(self.p, self.A, self.f0, self.f1,
                                             mask_bound=0)
        self.assertFalse(attack["binding_broken"])

    def test_single_attack_works_for_arbitrary_short_messages(self):
        # δ=2 の canonical s_0 は 0/1 桁なので、f0=0 との差は各座標で高々1。
        # mask bound 1 なら、どの短い f1 でも同じ t' への二重 opening が作れる。
        for val in (1, 2, 3, 4, 5, 6):
            f1 = [0] * self.p.L
            f1[0] = val
            attack = single_binding_shift_attack(
                self.p, self.A, self.f0, f1, mask_bound=1)
            self.assertTrue(attack["binding_broken"], val)
            self.assertTrue(attack["open0_accepted"], val)
            self.assertTrue(attack["open1_accepted"], val)
            self.assertEqual(attack["t_prime0"], attack["t_prime1"], val)

    def test_single_attack_also_works_for_nonzero_commitment(self):
        # 「t'=0 のときだけ壊れる」という反論を避けるため、非零の t' でも
        # 同じ mask ずらしが成立することを確認する。
        f0 = [0] * self.p.L
        f1 = [0] * self.p.L
        f0[0] = 1
        f1[0] = 3
        attack = single_binding_shift_attack(self.p, self.A, f0, f1,
                                             mask_bound=1)
        self.assertTrue(attack["binding_broken"])
        self.assertNotEqual(attack["t_prime0"], [0] * len(attack["t_prime0"]))

    def test_pair_commitment_hides_nothing_but_resists_shift_attack(self):
        y = zero_mask(self.p)
        pair0, s0 = pair_commitment(self.p, self.A, self.f0, y)
        pair1, _ = pair_commitment(self.p, self.A, self.f1, y)
        self.assertNotEqual(pair0, pair1)
        self.assertTrue(pair_open_check(self.p, self.A, pair0, self.f0, s0, y,
                                        mask_bound=1))
        attack = pair_binding_shift_attack(self.p, self.A, self.f0, self.f1,
                                           mask_bound=1)
        self.assertFalse(attack["binding_broken"])
        self.assertFalse(attack["t_equal"])

    def test_dichotomy_audit_reports_both_failures(self):
        result = dichotomy_audit(self.p, self.A, self.f0, self.f1,
                                 mask_bound=1)
        self.assertEqual(result["status"], "natural_mask_dichotomy")
        self.assertTrue(result["single_vector"]["binding_broken"])
        self.assertFalse(result["pair"]["hiding"])
        self.assertFalse(result["pair"]["shift_attack"]["binding_broken"])
        self.assertIn("full version", " ".join(result["caveats"]))

    def test_assumed_param_audit_avoids_exhaustive_enumeration(self):
        result = assumed_param_audit(self.p, self.A, self.f0, self.f1,
                                     mask_bound=8, seed=0)
        self.assertEqual(result["status"],
                         "assumed_param_natural_mask_dichotomy")
        self.assertTrue(
            result["single_vector"]["zero_mask_attack"]["binding_broken"])
        self.assertTrue(
            result["single_vector"]["random_mask_attack"]["binding_broken"])
        self.assertTrue(
            result["uniform_mask_shift_invariance"]["all_samples_equal"])
        self.assertFalse(result["pair"]["hiding"])
        self.assertFalse(result["pair"]["shift_attack"]["binding_broken"])
        self.assertIn("full version", " ".join(result["caveats"]))


if __name__ == "__main__":
    unittest.main()
