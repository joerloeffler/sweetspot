"""Shared configuration and preparation helpers for the optional dashboard."""
from __future__ import annotations

import contextlib
import io
import json
import tempfile
import zipfile
from pathlib import Path

from jsonschema import Draft202012Validator

import sweetspot_workflow as workflow

ROOT = Path(__file__).resolve().parent


def validate(job: dict, profile: dict) -> None:
    for name, value in (("settings", job), ("submission", profile)):
        schema = workflow.read_json(ROOT / "schemas" / f"{name}.schema.json")
        errors = sorted(Draft202012Validator(schema).iter_errors(value), key=lambda e: str(e.path))
        if errors:
            error = errors[0]
            location = ".".join(str(x) for x in error.absolute_path) or "root"
            raise workflow.ConfigError(f"{name}.{location}: {error.message}")
    workflow.validate_submission(profile)


def prepare_bundle(job: dict, profile: dict, base: Path) -> tuple[dict[str, bytes], str]:
    """Call the CLI's own preparation pipeline; never execute setup or prediction."""
    validate(job, profile)
    # Preserve user-relative input semantics while preparing in an isolated directory.
    original_job = json.loads(json.dumps(job))
    job = json.loads(json.dumps(job))
    for protein in job["proteins"]:
        if "fasta" in protein:
            protein["fasta"] = str(workflow.resolve_path(base, protein["fasta"]).resolve())
    if isinstance(job.get("ligands"), dict) and job["ligands"].get("smiles_file"):
        job["ligands"]["smiles_file"] = str(workflow.resolve_path(base, job["ligands"]["smiles_file"]).resolve())
    with tempfile.TemporaryDirectory(prefix="sweetspot_dashboard_") as tmp:
        root = Path(tmp)
        workflow.write_json(root / "job.json", job)
        workflow.write_json(root / "submission.json", profile)
        log = io.StringIO()
        with contextlib.redirect_stdout(log), contextlib.redirect_stderr(log):
            workflow.prepare(root / "job.json", root / "submission.json", root / "prepared")
        files = {str(p.relative_to(root / "prepared")): p.read_bytes()
                 for p in sorted((root / "prepared").rglob("*")) if p.is_file()}
    # settings.json keeps the user's original concise settings, not temporary paths.
    files["settings.json"] = (json.dumps(original_job, indent=2) + "\n").encode()
    return files, log.getvalue()


def zip_bundle(files: dict[str, bytes]) -> bytes:
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w", zipfile.ZIP_DEFLATED) as archive:
        archive.writestr("msas/", b"")
        for name, payload in files.items():
            info = zipfile.ZipInfo(name)
            info.external_attr = (0o100755 if name == "run.sbatch" else 0o100644) << 16
            info.compress_type = zipfile.ZIP_DEFLATED
            archive.writestr(info, payload)
    return buffer.getvalue()


def save_bundle(files: dict[str, bytes], target: Path) -> None:
    """Write only to a fresh directory, keeping existing jobs intact."""
    target.mkdir(parents=True, exist_ok=False)
    (target / "msas").mkdir()
    for name, payload in files.items():
        path = target / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(payload)
        if name == "run.sbatch":
            path.chmod(0o755)
