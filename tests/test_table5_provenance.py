"""provenance の取得失敗が Table5 実験の起動そのものを落とさない（取得不能は明示的に残す）。"""
import subprocess
import unittest
from unittest.mock import patch

from cmnw24_ring import table5_experiments
from cmnw24_ring.table5_profile import tiny_profile


GIT_ERRORS = (FileNotFoundError("git"),
              subprocess.CalledProcessError(128, ["git", "rev-parse", "HEAD"]),
              PermissionError("git"))


class Table5ProvenanceTests(unittest.TestCase):
    def test_source_manifest_records_git_failure_instead_of_raising(self):
        for error in GIT_ERRORS:
            with self.subTest(error=type(error).__name__):
                with patch("cmnw24_ring.table5_experiments.subprocess.run", side_effect=error):
                    manifest = table5_experiments._source_manifest()
                self.assertIsNone(manifest["dirty_before_launch"])
                self.assertEqual(manifest["dirty_before_launch_unavailable"],
                                 type(error).__name__)
                # ファイル hash 側は git と独立に取得できているはず
                self.assertNotIn("sha256_unavailable", manifest)
                self.assertTrue(all(len(value) == 64 for value in manifest["sha256"].values()))

    def test_source_manifest_records_unreadable_files(self):
        real = table5_experiments.Path.read_bytes

        def fail_for_lock(self):
            if self.name == "uv.lock":
                raise FileNotFoundError(str(self))
            return real(self)

        with patch.object(table5_experiments.Path, "read_bytes", fail_for_lock):
            manifest = table5_experiments._source_manifest()
        self.assertEqual(manifest["sha256_unavailable"], {"uv.lock": "FileNotFoundError"})
        self.assertNotIn("uv.lock", manifest["sha256"])

    def test_metadata_keeps_git_fields_absent_rather_than_crashing(self):
        for error in GIT_ERRORS:
            with self.subTest(error=type(error).__name__):
                with patch("cmnw24_ring.table5_experiments.subprocess.run", side_effect=error):
                    metadata = table5_experiments._experiment_metadata(tiny_profile())
                self.assertIsNone(metadata["git_head"])
                self.assertIsNone(metadata["git_branch"])
                self.assertEqual(metadata["git_provenance_unavailable"],
                                 {"git_head": type(error).__name__,
                                  "git_branch": type(error).__name__})
                self.assertEqual(metadata["profile"], tiny_profile().label)

    def test_metadata_reports_git_provenance_when_available(self):
        metadata = table5_experiments._experiment_metadata(tiny_profile())
        if metadata["git_head"] is None:  # git の無い環境ではこの検査自体を飛ばす
            self.skipTest("git provenance unavailable in this environment")
        self.assertRegex(metadata["git_head"], r"^[0-9a-f]{40}$")
        self.assertNotIn("git_provenance_unavailable", metadata)
        self.assertIsInstance(metadata["source_manifest"]["dirty_before_launch"], list)


if __name__ == "__main__":
    unittest.main()
