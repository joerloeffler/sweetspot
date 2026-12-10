"""Optional dashboard integration checks; skipped without dashboard dependencies."""
import importlib.util
import io
import json
import tempfile
import unittest
import zipfile
from pathlib import Path

AVAILABLE = all(importlib.util.find_spec(name) for name in ("streamlit", "jsonschema"))


@unittest.skipUnless(AVAILABLE, "Install requirements-dashboard.txt to test the dashboard")
class DashboardTests(unittest.TestCase):
    def app(self):
        from streamlit.testing.v1 import AppTest
        return AppTest.from_file(str(Path(__file__).parent / "dashboard.py"), default_timeout=30).run()

    @staticmethod
    def field(elements, label):
        return next(element for element in elements if element.label == label)

    def test_preview_switches_backend_and_updates_slurm(self):
        app = self.app()
        self.assertFalse(app.exception)
        self.assertFalse(app.error)
        self.assertEqual(self.field(app.metric, "Backend").value, "ALPHAFOLD3")
        self.field(app.selectbox, "Prediction backend").select("boltz2").run()
        self.assertFalse(app.exception)
        self.assertEqual(self.field(app.metric, "Backend").value, "BOLTZ2")
        self.field(app.text_area, "Slurm settings").set_value('{"partition":"gpu","gpus":1}')
        self.field(app.button, "Apply Slurm JSON").click().run()
        self.field(app.selectbox, "Preview file").select("run.sbatch").run()
        self.assertTrue(any("#SBATCH --partition=gpu" in c.value and "#SBATCH --gpus=1" in c.value for c in app.code))

    def test_quick_controls_preserve_default_profile_on_disk(self):
        import dashboard_support as support
        path = support.ROOT / "submission.json"
        before = path.read_bytes()
        app = self.app()
        self.field(app.text_input, "Partition").set_value("another_gpu_partition").run()
        self.field(app.selectbox, "Preview file").select("run.sbatch").run()
        self.assertTrue(any("--partition=another_gpu_partition" in c.value for c in app.code))
        self.assertEqual(path.read_bytes(), before)
        self.field(app.radio, "Edit profile scope").set_value("esmfold2").run()
        self.assertFalse(app.exception)
        self.assertFalse(app.error)

    def test_invalid_json_blocks_preparation_and_recovers(self):
        app = self.app()
        self.field(app.text_area, "Slurm settings").set_value("{")
        self.field(app.button, "Apply Slurm JSON").click().run()
        self.assertTrue(app.error)
        self.assertFalse(app.exception)
        self.assertFalse(app.get("download_button"))
        self.field(app.text_area, "Slurm settings").set_value('{"nodes":1}')
        self.field(app.button, "Apply Slurm JSON").click().run()
        self.assertFalse(app.error)
        self.assertFalse(app.exception)

    def test_switch_profile_keeps_shared_variables_and_uses_new_resources(self):
        app = self.app()
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "submission.json"
            path.write_text(json.dumps({
                "slurm": {"partition": "other", "cpus_per_task": 4},
                "environment": {"variables": {"SHARED": "yes"}},
                "backends": {"alphafold3": {"environment": {"variables": {"AF3": "yes"}}}},
            }))
            self.field(app.text_input, "Cluster profile path").set_value(str(path))
            self.field(app.button, "Switch profile").click().run()
            self.assertFalse(app.exception)
            self.assertFalse(app.error)
            self.field(app.selectbox, "Preview file").select("run.sbatch").run()
            script = next(c.value for c in app.code if "#SBATCH" in c.value)
            for value in ("--partition=other", "--cpus-per-task=4", "export SHARED=yes", "export AF3=yes"):
                self.assertIn(value, script)

    def test_bundle_carries_source_inputs_and_does_not_overwrite_jobs(self):
        import dashboard_support as support
        import sweetspot_workflow as workflow
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "protein.fasta").write_text(">p\nANVTAA\n")
            job = {"backend": "alphafold3", "proteins": [{"fasta": "protein.fasta"}], "align": False}
            profile = {"slurm": {"partition": "test"}}
            files, _ = support.prepare_bundle(job, profile, root)
            self.assertEqual(json.loads(files["settings.json"]), job)
            with zipfile.ZipFile(io.BytesIO(support.zip_bundle(files))) as archive:
                snapshot = json.loads(archive.read("reprepare_settings.json"))
                self.assertIn(snapshot["proteins"][0]["fasta"], archive.namelist())
                self.assertIn("msas/", archive.namelist())
                self.assertTrue(archive.getinfo("run.sbatch").external_attr >> 16 & 0o111)
            support.save_bundle(files, root / "prepared")
            with self.assertRaises(FileExistsError):
                support.save_bundle(files, root / "prepared")
            (root / "protein.fasta").unlink()
            workflow.prepare(root / "prepared/reprepare_settings.json", root / "prepared/submission.json", root / "refreshed")
            self.assertTrue((root / "refreshed/alphafold3_input.json").is_file())


if __name__ == "__main__":
    unittest.main()
