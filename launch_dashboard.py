#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = ["streamlit>=1.40,<2", "biopython", "pyyaml", "jsonschema>=4.18"]
# ///
"""Launch Sweetspot locally or with a hub-assigned port and proxy path."""
from __future__ import annotations

import argparse
import importlib.util
import os
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent


def build_command(port: int, address: str, base_url_path: str) -> list[str]:
    if not 1 <= port <= 65535:
        raise ValueError("Port must be between 1 and 65535")
    command = [sys.executable, "-m", "streamlit", "run", str(ROOT / "dashboard.py"),
               "--server.headless=true", f"--server.port={port}", f"--server.address={address}"]
    command.append(f"--server.baseUrlPath={base_url_path.strip('/')}")
    return command


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--port", type=int, default=os.environ.get("PORT", os.environ.get("STREAMLIT_SERVER_PORT", "8501")))
    parser.add_argument("--address", default=os.environ.get("STREAMLIT_SERVER_ADDRESS", "127.0.0.1"))
    parser.add_argument("--base-url-path", default=os.environ.get("STREAMLIT_SERVER_BASE_URL_PATH", ""))
    args = parser.parse_args()
    if importlib.util.find_spec("streamlit") is None:
        parser.error("Install dashboard dependencies: python -m pip install -r requirements-dashboard.txt")
    try:
        command = build_command(args.port, args.address, args.base_url_path)
    except ValueError as exc:
        parser.error(str(exc))
    # Streamlit reads the project theme from its working directory. exec preserves
    # the process ID so the hub can stop/restart the app with normal process signals.
    os.chdir(ROOT)
    os.execv(sys.executable, command)


if __name__ == "__main__":
    main()
