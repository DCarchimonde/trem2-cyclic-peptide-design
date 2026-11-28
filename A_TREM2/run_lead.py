"""Private PyCharm entry point for the TREM2-12 lead search."""
import argparse
import os
import platform
import shutil
import subprocess
import sys
from pathlib import Path

from leadopt.files import ROOT, search_run


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("task", choices=["search", "edges", "edges-local", "dock", "dock-linux", "prepare-models",
                                   "fetch-models", "models", "models-offline", "stability-inputs",
                                   "stability-inputs-offline", "decision", "pose-repeat", "pose-repeat-linux"])
    p.add_argument("--search", help="A_05 run folder name, default is the latest completed search")
    p.add_argument("--b-project", type=Path,
                   default=Path(r"D:\Research\cyclic-peptide-edits-main\B_PAMPA") if os.name == "nt" else ROOT.parent / "B_PAMPA")
    p.add_argument("--b-python", type=Path, default=Path(r"D:\anaconda\envs\cyc_b\python.exe") if os.name == "nt" else Path(sys.executable))
    p.add_argument("--distro", default="Ubuntu-22.04")
    a = p.parse_args()
    print(f"Private lead optimization | {a.task} | {sys.executable}", flush=True)
    if a.task == "search":
        from leadopt.search import main as search
        search()
    elif a.task == "edges":
        src, _ = search_run(a.search)
        if not a.b_python.is_file():
            raise SystemExit(f"Supply --b-python for your B environment: {a.b_python}")
        subprocess.run([str(a.b_python), "-B", "-X", "utf8", "-u", str(ROOT / "run_lead.py"), "edges-local", "--search",
                        src.name, "--b-project", str(a.b_project)], check=True, cwd=ROOT)
    elif a.task == "edges-local":
        from leadopt.edge_scores import main as edges
        edges(a.search, a.b_project)
    elif a.task in ("dock", "pose-repeat") and os.name == "nt":
        source, _ = search_run(a.search)
        wsl = shutil.which("wsl.exe")
        if not wsl:
            raise SystemExit("The docking stages use the WSL2 Ubuntu environment from A_03.")
        launcher = [wsl, "-d", a.distro, "--exec"]
        mapped = subprocess.check_output(launcher + ["wslpath", "-u", str(ROOT)], text=True, encoding="utf-8").strip()
        repeat = ["--pose-repeat"] if a.task == "pose-repeat" else []
        subprocess.run(launcher + ["bash", mapped + "/lead_dock_wsl.sh", *repeat, "--search", source.name], check=True)
    elif a.task in ("dock", "dock-linux", "pose-repeat", "pose-repeat-linux"):
        if platform.system() != "Linux" or platform.machine() not in ("x86_64", "amd64"):
            raise SystemExit("The docking stages use the pinned Linux x86_64 smina build.")
        if a.task.startswith("pose-repeat"):
            from leadopt.pose_repeat import main as dock
        else:
            from leadopt.docking import main as dock
        dock(a.search)
    elif a.task == "decision":
        from leadopt.decision import main as decide
        decide(a.search)
    elif a.task == "stability-inputs-offline":
        from leadopt.stability_inputs import main as review_inputs
        review_inputs(a.search)
    else:
        from leadopt import public_models as public
        if a.task == "prepare-models":
            public.setup()
        elif a.task == "fetch-models":
            public.fetch()
        elif a.task == "models":
            public.offline_search(a.search)
        elif a.task == "stability-inputs":
            public.offline_search(a.search, task="stability-inputs-offline")
        else:
            public.main(a.search)


if __name__ == "__main__":
    main()
