"""Streamlit workbench for local use or a hub-managed application process."""
from __future__ import annotations

import copy
import json
from pathlib import Path

import streamlit as st

import dashboard_support as support
import sweetspot_workflow as workflow

ROOT = support.ROOT


def load_state(job: dict | None = None, profile: dict | None = None, base: Path | None = None) -> None:
    if job is not None:
        st.session_state.job = copy.deepcopy(job)
    if profile is not None:
        workflow.validate_submission(profile)
        st.session_state.profile = copy.deepcopy(profile)
    if base is not None:
        st.session_state.base = str(base)
    st.session_state.revision = st.session_state.get("revision", 0) + 1


def json_editor(label: str, value, key: str, expected= dict):
    text = st.text_area(label, json.dumps(value, indent=2), height=230, key=key)
    try:
        parsed = json.loads(text)
        if not isinstance(parsed, expected):
            raise ValueError("Unexpected JSON structure")
        return parsed
    except (ValueError, TypeError) as exc:
        st.error(f"{label}: {exc}")
        st.stop()


def number(label: str, value: int, key: str, minimum: int = 1) -> int:
    return int(st.number_input(label, min_value=minimum, value=max(minimum, int(value)), step=1, key=key))


def main() -> None:
    st.set_page_config(page_title="Sweetspot · Workbench", page_icon="⚛", layout="wide")
    st.markdown((ROOT / "assets/dashboard.css").read_text(), unsafe_allow_html=True)
    if "job" not in st.session_state:
        load_state(workflow.read_json(ROOT / "examples/workflow/10_af3_local_man9.json"),
                   workflow.read_json(ROOT / "submission.json"), ROOT / "examples/workflow")
    rev = str(st.session_state.revision)
    with st.sidebar:
        st.markdown("### ⚛ Sweetspot")
        st.caption("MOLECULAR WORKBENCH")
        st.divider()
        st.markdown("**Start from a recipe**")
        examples = sorted((ROOT / "examples/workflow").glob("*.json"))
        example = st.selectbox("Example job", examples, format_func=lambda p: p.stem.replace("_", " "))
        if st.button("Load example", use_container_width=True):
            load_state(job=workflow.read_json(example), base=example.parent)
            st.rerun()
        uploaded = st.file_uploader("Import job JSON", type="json", key="job_upload")
        if st.button("Load uploaded job", disabled=uploaded is None):
            try:
                job = json.loads(uploaded.getvalue())
                if not isinstance(job, dict):
                    raise ValueError("Job must be a JSON object")
                support.validate(job, st.session_state.profile)
                load_state(job=job)
                st.rerun()
            except (ValueError, TypeError) as exc:
                st.error(str(exc))
        base = st.text_input("Input files directory", st.session_state.base, key=f"base_{rev}",
                             help="FASTA/SMILES paths are relative to this directory on the app server. You can also paste protein sequences directly.")
        st.session_state.base = base
        st.divider()
        st.caption("Configure · inspect · prepare")

    st.markdown('<div class="hero"><div class="eyebrow">SWEETSPOT</div>'
                '<h1>Molecular workbench</h1>'
                '<p>From molecular system to prediction-ready job. Configure your experiment, '
                'choose a cluster, and inspect every input before submission.</p></div>',
                unsafe_allow_html=True)
    job = copy.deepcopy(st.session_state.job)
    profile = copy.deepcopy(st.session_state.profile)
    system_tab, prediction_tab, cluster_tab, review_tab = st.tabs(
        ["01  Molecular system", "02  Prediction", "03  Cluster profile", "04  Review & prepare"])

    with system_tab:
        st.subheader("Define your system")
        job["name"] = st.text_input("Job name", job.get("name", "sweetspot_job"), key=f"name_{rev}")
        proteins = job.setdefault("proteins", [])
        for index, protein in enumerate(proteins):
            with st.expander(f"Protein {index + 1} · {protein.get('id', ', '.join(protein.get('chains', [])) or 'automatic chain IDs')}", expanded=True):
                left, right = st.columns([2, 1])
                with left:
                    mode = st.radio("Sequence source", ["Sequence", "FASTA path"],
                                    index=1 if "fasta" in protein else 0, horizontal=True, key=f"source_{rev}_{index}")
                    if mode == "Sequence":
                        protein.pop("fasta", None)
                        protein["sequence"] = "".join(st.text_area("Protein sequence", protein.get("sequence", ""),
                                                                   key=f"seq_{rev}_{index}", height=100).split()).upper()
                    else:
                        protein.pop("sequence", None)
                        protein["fasta"] = st.text_input("FASTA path", protein.get("fasta", ""), key=f"fasta_{rev}_{index}")
                with right:
                    chains = st.text_input("Chain IDs (comma separated)", ", ".join(protein.get("chains", [])), key=f"chains_{rev}_{index}")
                    if chains.strip():
                        protein["chains"] = [c.strip() for c in chains.split(",") if c.strip()]
                        protein.pop("copies", None)
                    else:
                        protein.pop("chains", None)
                        protein["copies"] = number("Copies", protein.get("copies", 1), f"copies_{rev}_{index}")
                    glyco = protein.setdefault("glycosylation", {})
                    glyco["enabled"] = st.toggle("N-glycosylation", bool(glyco.get("enabled", False)), key=f"glyco_{rev}_{index}")
                    if glyco["enabled"]:
                        glyco["glycan"] = st.text_input("Glycan preset or CCD chain", glyco.get("glycan", "man9"), key=f"glycan_{rev}_{index}")
                        glyco["tree"] = st.selectbox("Glycan topology", ["branched", "linear"],
                                                    index=0 if glyco.get("tree", "linear") == "branched" else 1, key=f"tree_{rev}_{index}")
                st.caption("Site selection, exclusions, modifications, and NCAAs are editable in the complete job JSON below.")
                if st.button("Remove protein", key=f"remove_{rev}_{index}"):
                    proteins.pop(index)
                    load_state(job=job)
                    st.rerun()
        if st.button("＋ Add protein"):
            proteins.append({"sequence": "", "copies": 1})
            load_state(job=job)
            st.rerun()
        with st.expander("Ligands & ions"):
            job["ligands"] = json_editor("Ligands (CCD / SMILES)", job.get("ligands", []), f"ligands_{rev}", (list, dict))
            job["ions"] = json_editor("Ions", job.get("ions", {"mode": "none"}), f"ions_{rev}")

    with prediction_tab:
        st.subheader("Choose how to fold")
        backend = job.get("backend", "boltz2")
        backend = {"name": backend} if isinstance(backend, str) else backend
        names = ["boltz2", "esmfold2", "alphafold3"]
        selected = st.selectbox("Prediction backend", names, index=names.index(backend.get("name", "boltz2")), key=f"backend_{rev}")
        if selected != backend.get("name"):
            backend = {"name": selected}
        job["backend"] = backend
        if selected == "alphafold3":
            st.info("Native local AF3 JSON · explicit seeds · CCD glycans and bonds · no template search")
        else:
            st.caption("Backend installation and model assets are supplied by your cluster profile.")
        current_align = job.get("align", job.get("msa", {}))
        if isinstance(current_align, dict):
            current_align = current_align.get("source", "default")
        current_align = {False: "none", True: "default"}.get(current_align, current_align)
        choices = ["default", "none", "local"] + (["server"] if selected == "boltz2" else [])
        align = st.selectbox("Alignment policy", choices, index=choices.index(current_align) if current_align in choices else 0, key=f"align_{rev}_{selected}")
        msa = job.get("msa", {})
        msa = {"source": msa} if isinstance(msa, str) else msa
        if align == "default":
            job.pop("align", None)
            msa.pop("source", None)
        else:
            job["align"] = align
        job["msa"] = msa
        st.caption("Default follows the selected backend and profile. Local alignment uses the profile's MSA tools and databases.")
        defaults = profile.get("workflow_defaults", {}).get("prediction", {})
        defaults = workflow.merge_settings(defaults, profile.get("backends", {}).get(selected, {}).get("workflow_defaults", {}).get("prediction", {}))
        settings = job.setdefault("prediction", {})
        cols = st.columns(3)
        for col, key, label, fallback, minimum in [
            (cols[0], "diffusion_samples", "Total samples", 1, 1),
            (cols[1], "max_parallel_samples", "Parallel samples", 1, 1),
            (cols[2], "seed", "Random seed", 0, 0),
            (cols[0], "sampling_steps", "Sampling steps", 100, 1),
            (cols[1], "recycling_steps", "Recycling steps (Boltz2)", 3, 1),
            (cols[2], "num_loops", "Loops (ESMFold2)", 20, 1),
        ]:
            with col:
                default_value = defaults.get(key, fallback)
                edited = number(label, settings.get(key, default_value), f"pred_{rev}_{selected}_{key}", minimum)
                if key in settings or edited != default_value:
                    settings[key] = edited
        with st.expander("Backend options, MSA options & output"):
            job["backend"] = json_editor("Backend configuration", backend, f"backend_options_{rev}_{selected}")
            job["msa"] = json_editor("MSA options", msa, f"msa_{rev}")
            job["output"] = json_editor("Output options", job.get("output", {"directory": "results", "format": "mmcif"}), f"output_{rev}")

    with cluster_tab:
        st.subheader("One profile. Every cluster setting.")
        st.caption("The repository's current setup is loaded by default. Changes stay in this session until you export or prepare a job.")
        with st.form("load_profile"):
            path = st.text_input("Cluster profile path", str(ROOT / "submission.json"))
            upload = st.file_uploader("Or upload a submission profile", type="json", key="profile_upload")
            if st.form_submit_button("Switch profile"):
                try:
                    loaded = json.loads(upload.getvalue()) if upload else workflow.read_json(Path(path).expanduser())
                    workflow.validate_submission(loaded)
                    load_state(job=job, profile=loaded)
                    st.rerun()
                except (ValueError, OSError) as exc:
                    st.error(str(exc))
        scope = st.radio("Edit profile scope", ["Shared", "boltz2", "esmfold2", "alphafold3"], horizontal=True, key=f"scope_{rev}")
        section = profile if scope == "Shared" else profile.setdefault("backends", {}).setdefault(scope, {})
        st.caption("Backend overrides inherit shared values. Variables merge; setup commands replace the shared list. Null disables inherited Slurm options.")
        with st.expander("Quick Slurm controls", expanded=True):
            slurm = section.setdefault("slurm", {})
            shared = profile.get("slurm", {}) if scope != "Shared" else {}
            columns = st.columns(3)
            for index, (key, label) in enumerate([
                ("partition", "Partition"), ("memory", "Memory"), ("gres", "GPU resources (gres)"),
                ("account", "Account"), ("qos", "Quality of service"), ("time", "Time limit"),
                ("nodelist", "Node list"), ("cpus_per_task", "CPUs per task"), ("nodes", "Nodes"),
            ]):
                with columns[index % 3]:
                    inherited = shared.get(key)
                    current = slurm.get(key)
                    value = st.text_input(label, "" if current is None else str(current),
                                          placeholder=f"Inherited: {inherited}" if inherited is not None else "Cluster default",
                                          key=f"quick_{rev}_{scope}_{key}")
                    if value.strip():
                        if key in {"cpus_per_task", "nodes"}:
                            try:
                                slurm[key] = int(value)
                            except ValueError:
                                st.error(f"{label} must be an integer")
                                st.stop()
                        else:
                            slurm[key] = value.strip()
                    elif key in slurm and slurm[key] is not None:
                        slurm.pop(key)
            st.caption("Blank controls inherit the shared profile or cluster default. Use null in the complete profile JSON to disable an inherited option.")
        # The full Slurm JSON is applied explicitly so it cannot undo quick-control edits.
        with st.form(f"slurm_form_{rev}_{scope}"):
            slurm_text = st.text_area("Slurm settings", json.dumps(section.get("slurm", {}), indent=2), height=230)
            if st.form_submit_button("Apply Slurm JSON"):
                try:
                    slurm_value = json.loads(slurm_text)
                    candidate = copy.deepcopy(profile)
                    selected_section = candidate if scope == "Shared" else candidate["backends"][scope]
                    selected_section["slurm"] = slurm_value
                    workflow.validate_submission(candidate)
                    load_state(job=job, profile=candidate)
                    st.rerun()
                except (ValueError, TypeError) as exc:
                    st.error(str(exc))
                    st.stop()
        section["environment"] = json_editor("Environment & setup commands", section.get("environment", {}), f"env_{rev}_{scope}")
        section["workflow_defaults"] = json_editor("Workflow defaults (MSA paths, model caches, backend options)", section.get("workflow_defaults", {}), f"defaults_{rev}_{scope}")

    # Store guided edits before rendering raw editors so explicit replacement can reset widgets.
    st.session_state.job = job
    st.session_state.profile = profile
    with review_tab:
        st.subheader("Inspect before you submit")
        with st.expander("Complete JSON editors · all settings"):
            with st.form(f"raw_{rev}"):
                job_text = st.text_area("Complete job JSON", json.dumps(job, indent=2), height=350)
                profile_text = st.text_area("Complete submission JSON", json.dumps(profile, indent=2), height=350)
                if st.form_submit_button("Apply complete JSON"):
                    try:
                        new_job, new_profile = json.loads(job_text), json.loads(profile_text)
                        support.validate(new_job, new_profile)
                        load_state(new_job, new_profile)
                        st.rerun()
                    except (ValueError, TypeError) as exc:
                        st.error(str(exc))
        try:
            # Read local inputs on every rerun so external FASTA edits refresh the preview.
            files, log = support.prepare_bundle(job, profile, Path(base).expanduser().resolve())
            resolved = json.loads(files["resolved_settings.json"])
        except (ValueError, OSError, KeyError, TypeError) as exc:
            st.error(f"Cannot prepare this configuration: {exc}")
            return
        cols = st.columns(4)
        for col, label, value in zip(cols, ["Protein chains", "Glycans", "Covalent bonds", "Backend"],
                                    [len(resolved["proteins"]), len(resolved["glycans"]), len(resolved["bonds"]), resolved["backend"].upper()]):
            col.metric(label, value)
        for warning in resolved.get("warnings", []):
            st.warning(warning)
        left, right = st.columns([3, 2])
        with left:
            st.markdown("#### Generated files")
            filename = st.selectbox("Preview file", list(files), index=list(files).index(resolved["backend_input"]))
            st.code(files[filename].decode(), language="json" if filename.endswith(".json") else "yaml" if filename.endswith(".yaml") else "bash" if filename.endswith(".sbatch") else "text")
        with right:
            st.markdown("#### Ready to take with you")
            st.caption("Preparing writes inputs and a Slurm wrapper. Environment setup and prediction run later, on your chosen machine.")
            st.download_button("Download prepared job ZIP", support.zip_bundle(files), "sweetspot_prepared.zip", "application/zip", type="primary", use_container_width=True)
            st.download_button("Export job JSON", json.dumps(job, indent=2), "job.json", "application/json", use_container_width=True)
            st.download_button("Export cluster profile", json.dumps(profile, indent=2), "submission.json", "application/json", use_container_width=True)
            target = st.text_input("Prepare into a new directory", str(ROOT / "dev" / "dashboard_jobs" / job.get("name", "job")))
            if st.button("Prepare job on app server", use_container_width=True):
                try:
                    support.save_bundle(files, Path(target).expanduser().resolve())
                    st.success(f"Prepared: {target}")
                except OSError as exc:
                    st.error(f"Could not save job: {exc}")
            st.code('cd /path/to/prepared_job\nsbatch run.sbatch', language="bash")
            with st.expander("Preparation details"):
                st.text(log)
                st.json(workflow.merged_submission(profile, resolved["backend"]))


if __name__ == "__main__":
    main()
