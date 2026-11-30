"""scale CUDA は指定した境界・全復元自己検査を満たす場合だけ成功とする。"""
import copy
import unittest

from cmnw24_ring.cuda_experiments import (validate_recovery_runs, validate_scale_counts,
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


if __name__ == '__main__':
    unittest.main()
