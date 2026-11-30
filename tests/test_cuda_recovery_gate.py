"""scale CUDA は指定した境界・全復元自己検査を満たす場合だけ成功とする。"""
import copy
import unittest

from cmnw24_ring.cuda_experiments import (apply_full_gates, table5_legacy_gate_rows,
                                          validate_recovery_runs, validate_scale_counts,
                                          validate_table5_recovery_runs)


CHECKS = {
    's1_digits_in_0_delta': True,
    't_matches': True,
    's2_digits_in_0_delta': True,
    'u_matches': True,
    'padding_zero': True,
    'A2_relation': True,
    'transcripts_reproduced': True,
}


def run(name, status, layers, truth, checks=None, rejected=None):
    return dict(name=name, status=status, layers=layers, truth=truth,
                checks=copy.deepcopy(CHECKS if checks is None else checks),
                rejected=[] if rejected is None else rejected)


def valid_runs():
    return [
        run('below_r0', 'rank_deficient',
            {'s1': {'status':'rank_deficient'}, 's2': {'status':'rank_deficient'}},
            {'s1':None,'s2':None,'f':None}, checks={}),
        run('below_r0r1', 'rank_deficient',
            {'s1': {'status':'recovered','consistent':True}, 's2': {'status':'rank_deficient'}},
            {'s1':True,'s2':None,'f':None},
            {'s1_digits_in_0_delta':True,'t_matches':True}),
        run('exactly_r0r1', 'recovered',
            {'s1': {'status':'recovered','consistent':True}, 's2': {'status':'recovered','consistent':True}},
            {'s1':True,'s2':True,'f':True}),
        run('all_plus_tampered', 'recovered',
            {'s1': {'status':'recovered','consistent':True}, 's2': {'status':'recovered','consistent':True}},
            {'s1':True,'s2':True,'f':True}, rejected=[0]),
    ]


class TestCudaRecoveryGate(unittest.TestCase):
    def test_accepts_exact_expected_partial_and_complete_outcomes(self):
        self.assertIsNone(validate_recovery_runs(valid_runs()))

    def test_rejects_wrong_or_unverified_results(self):
        mutations = [
            lambda r: r[2].update(status='rank_deficient'),
            lambda r: r[2]['truth'].update(f=None),
            lambda r: r[2]['checks'].update(transcripts_reproduced=False),
            lambda r: r[2]['checks'].pop('padding_zero'),
            lambda r: r[2]['layers']['s2'].update(consistent=False),
            lambda r: r[1]['checks'].update(t_matches=False),
            lambda r: r[0]['truth'].update(s1=True),
            lambda r: r[0].update(rejected=[0]),
            lambda r: r[3].update(rejected=[]),
            lambda r: r.pop(),
        ]
        for mutate in mutations:
            with self.subTest(mutate=mutate):
                runs=valid_runs();mutate(runs)
                with self.assertRaisesRegex(ValueError, 'recovery validation'):
                    validate_recovery_runs(runs)

    def test_rejects_negative_extra_and_less_than_counting_bound(self):
        for extra in (-1, -100):
            with self.assertRaises(ValueError):
                validate_scale_counts(812, 812+extra, extra)
        with self.assertRaises(ValueError):
            validate_scale_counts(812, 811, 0)
        self.assertEqual(validate_scale_counts(812, 812, 0), 812)

    def test_table5_composition_gate_requires_explicit_bridge_checks(self):
        rows = valid_runs()
        for row in rows[2:]:
            row['checks'].update(bridge_public=True, bridge_statement_binding=True)
        self.assertIsNone(validate_table5_recovery_runs(rows))
        for key, value in [('bridge_public', None), ('bridge_public', False),
                           ('bridge_statement_binding', None)]:
            bad = copy.deepcopy(rows); bad[2]['checks'][key] = value
            with self.assertRaises(ValueError): validate_table5_recovery_runs(bad)
        for mutate in (lambda r: r[2]['checks'].pop('bridge_public'),
                       lambda r: r[2].update(status='undecided'),
                       lambda r: r[2]['truth'].update(f=None),
                       lambda r: r[2]['checks'].update(unexpected=False),
                       lambda r: r[3].update(rejected=[])):
            bad = copy.deepcopy(rows); mutate(bad)
            with self.assertRaises(ValueError): validate_table5_recovery_runs(bad)


class TestFullGateComposition(unittest.TestCase):
    """legacy gate の適用を追加 gate callback の自覚に委ねない（fail-open の回帰検査）。"""

    def bridged_rows(self):
        rows = valid_runs()
        for row in rows[2:]:
            row['checks'].update(bridge_public=True, bridge_statement_binding=True)
        return rows

    def test_legacy_gate_applies_even_when_callback_ignores_it(self):
        # 追加 gate が legacy gate を呼ばない実装でも、legacy 違反は捕まらなければならない。
        runs = valid_runs()
        runs[2]['truth'].update(f=None)
        called = []
        with self.assertRaisesRegex(ValueError, 'recovery validation'):
            apply_full_gates({'recover_runs': runs}, None, None, None,
                             extra_full_gate=lambda *args: called.append(args))
        self.assertEqual(called, [])  # legacy 違反なら追加 gate まで進ませない

    def test_accepts_normalization_that_only_drops_extra_check_keys(self):
        result = {'recover_runs': self.bridged_rows()}
        calls = []
        self.assertIsNone(apply_full_gates(
            result, 'stmt', 'trs', 'engine',
            normalize_gate_rows=table5_legacy_gate_rows,
            extra_full_gate=lambda *args: calls.append(args)))
        self.assertEqual(calls, [(result, 'stmt', 'trs', 'engine')])

    def test_rejects_normalization_that_relaxes_the_gate(self):
        def drop_row(rows):
            return copy.deepcopy(list(rows))[:-1]

        def forge_checks(rows):
            out = copy.deepcopy(list(rows))
            for row in out:
                row['checks'] = copy.deepcopy(CHECKS)  # 失敗/欠落 check を True に差し替える
            return out

        def forge_truth(rows):
            out = copy.deepcopy(list(rows))
            out[0]['truth'] = {'s1': None, 's2': None, 'f': None}
            out[0]['status'] = 'recovered'
            return out

        def forge_rejected(rows):
            out = copy.deepcopy(list(rows))
            out[3]['rejected'] = []
            return out

        def forge_layers(rows):
            out = copy.deepcopy(list(rows))
            out[1]['layers']['s2'] = {'status': 'recovered', 'consistent': True}
            return out

        for normalize in (drop_row, forge_checks, forge_truth, forge_rejected, forge_layers):
            with self.subTest(normalize=normalize.__name__):
                with self.assertRaisesRegex(ValueError, 'recovery validation'):
                    apply_full_gates({'recover_runs': self.bridged_rows()}, None, None, None,
                                     normalize_gate_rows=normalize)

    def test_table5_normalization_still_requires_bridge_checks(self):
        rows = self.bridged_rows()
        rows[2]['checks']['bridge_public'] = False
        with self.assertRaises(ValueError):
            apply_full_gates({'recover_runs': rows}, None, None, None,
                             normalize_gate_rows=table5_legacy_gate_rows)


if __name__ == '__main__':
    unittest.main()
