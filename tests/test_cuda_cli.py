"""CUDA CLI の入口検査。GPU や optional 依存なしでも使える回帰テスト。"""
import contextlib
import io
import importlib.util
from pathlib import Path
import tempfile
import unittest
from unittest import mock
from cmnw24_ring import cli


class CudaCli(unittest.TestCase):
    @unittest.skipUnless(importlib.util.find_spec('cupy') is None, 'CuPy を外した CPU-only 環境で検査')
    def test_explicit_cuda_fails_without_optional_extra(self):
        with tempfile.TemporaryDirectory(dir=cli.ROOT) as tmp:
            with self.assertRaises(SystemExit) as cm:
                cli.main(['scale','--preset','tiny-d4','--backend','cuda',
                          '--out',str(Path(tmp)/'unavailable.json')])
            self.assertIn('CUDA',str(cm.exception))

    def test_cuda_rejects_bad_capacity_and_output_before_import(self):
        for args in (
            ['scale','--preset','table4-16','--backend','cuda'],
            ['pilot','--preset','table4-20','--backend','cuda','--out','README.md'],
        ):
            with self.subTest(args=args), contextlib.redirect_stderr(io.StringIO()):
                with self.assertRaises(SystemExit) as cm:
                    cli.main(args)
                self.assertNotEqual(cm.exception.code,2)

    def test_cpu_still_default(self):
        fake={'seconds':{'total_with_recover_runs':0},'memory_bytes':{'total':0}}
        result={'completed':False,'phases':{},'seconds_total':0,'peak_rss_bytes':0}
        with mock.patch.object(cli,'estimate',return_value=fake),mock.patch.object(cli,'run_scale',return_value=result) as fn:
            with contextlib.redirect_stdout(io.StringIO()):cli.main(['scale','--preset','tiny-d4'])
            fn.assert_called_once()
