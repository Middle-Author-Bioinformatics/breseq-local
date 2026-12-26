"""Worker pickup/failure integration tests; all external services are mocked."""
import builtins
import importlib.util
import os
from pathlib import Path
import sqlite3
import subprocess
import sys
import tempfile
import unittest
from types import SimpleNamespace
from unittest.mock import Mock, patch

ROOT = Path(__file__).resolve().parent

class TrackingCase(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.env = patch.dict(os.environ, {
            "MAB_USAGE_DIR": str(self.root / "usage"), "MAB_USAGE_NOTIFY": "0",
            "MAB_USAGE_DISABLED": "0", "AWS_EC2_METADATA_DISABLED": "true",
        })
        self.env.start(); self.addCleanup(self.env.stop)

    def load(self, path):
        spec = importlib.util.spec_from_file_location("worker_under_test", ROOT / path)
        worker = importlib.util.module_from_spec(spec)
        sys.modules[spec.name] = worker
        real_open = builtins.open
        def local_lock(path, *args, **kwargs):
            if str(path) == "/home/ark/MAB/houndsleuth/houndsleuth.lock":
                path = self.root / "hound.lock"
            return real_open(path, *args, **kwargs)
        with patch("boto3.client", return_value=Mock()), patch("logging.basicConfig"), \
             patch("builtins.open", side_effect=local_lock), patch("atexit.register"):
            spec.loader.exec_module(worker)
        if hasattr(worker, "lock_handle"):
            self.addCleanup(worker.lock_handle.close)
        return worker

    def events(self):
        db = self.root / "usage" / "usage.sqlite3"
        if not db.exists():
            return []
        with sqlite3.connect(db) as conn:
            return conn.execute("SELECT state,detail FROM events ORDER BY id").fetchall()

class BreseqWorkerTests(TrackingCase):
    def test_both_workers_record_download_failure(self):
        for filename in ("breseq_processing.py", "breseq_processing.v2.py"):
            worker = self.load(filename)
            with patch.object(worker, "download_s3_folder", side_effect=RuntimeError("download failed")), \
                 patch.object(worker, "append_seen_folder"):
                args = ("inputs", "results") if ".v2." in filename else ("legacy",)
                result = worker.process_s3_folder(filename + "/", *args,
                    str(self.root / "input"), str(self.root / "output"))
            self.assertFalse(result)
        self.assertEqual([e[0] for e in self.events()], ["picked_up", "failed", "picked_up", "failed"])

    def test_partial_sample_failure_keeps_usable_results_and_records_failure(self):
        worker = self.load("breseq_processing.v2.py")
        reference = self.root / "ref.gb"; reference.write_text("LOCUS ref\n")
        samples = [{"key": "good", "label": "good", "reads": []},
                   {"key": "bad", "label": "bad", "reads": []}]
        form = (str(reference), "", [], "name", "", "breseq", samples)
        with patch.object(worker, "download_s3_folder"), patch.object(worker, "append_seen_folder"), \
             patch.object(worker, "extract_form_data", return_value=form), \
             patch.object(worker, "_process_one_sample", side_effect=[True, False]):
            result = worker.process_s3_folder("job/", "inputs", "results",
                str(self.root / "input"), str(self.root / "output"))
        self.assertTrue(result)
        self.assertEqual([e[0] for e in self.events()], ["picked_up", "failed"])
        self.assertIn("bad", self.events()[-1][1])

    def test_missing_samples_is_reported_as_failure(self):
        worker = self.load("breseq_processing.v2.py")
        with patch.object(worker, "download_s3_folder"), patch.object(worker, "append_seen_folder"), \
             patch.object(worker, "extract_form_data", return_value=("None", "", [], "", "", "breseq", [])):
            result = worker.process_s3_folder("job/", "inputs", "results", str(self.root), str(self.root))
        self.assertFalse(result)
        self.assertIn("No samples", self.events()[-1][1])
