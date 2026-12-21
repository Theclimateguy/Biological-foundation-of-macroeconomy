"""Rebuild the paper in an isolated directory and check available reference outputs.

Run python replicate.py from the unpacked supplement or the source repository.
The numerical examples need Python 3.12 and the packages in requirements.txt.
"""

import json
import math
import shutil
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory


def compare(reference, computed, name):
    """Compare nested JSON, allowing small numerical differences across platforms."""
    if isinstance(reference, dict):
        if not isinstance(computed, dict) or reference.keys() != computed.keys():
            raise ValueError(f"{name}: object keys differ")
        for key, value in reference.items():
            compare(value, computed[key], f"{name}.{key}")
        return
    if isinstance(reference, list):
        if not isinstance(computed, list) or len(reference) != len(computed):
            raise ValueError(f"{name}: array lengths differ")
        for i, value in enumerate(reference):
            compare(value, computed[i], f"{name}[{i}]")
        return
    if isinstance(reference, float):
        if math.isclose(reference, computed, rel_tol=1e-8, abs_tol=1e-9):
            return
    elif reference == computed:
        return
    raise ValueError(f"{name}: expected {reference!r}, got {computed!r}")


def rebuild(source, destination):
    """Run every simulation in a clean copy and retain the verified results."""
    if not __debug__:
        raise RuntimeError("Run without -O so that the model checks stay enabled")
    tasks = {
        "figures": "results",
        "nonlinear": "nonlinear",
        "audit": "audit",
        "policy": "policy",
        "corollaries": "corollaries",
    }
    with TemporaryDirectory() as folder:
        work = Path(folder)
        for name in [*tasks, "cycle"]:
            shutil.copyfile(source / f"{name}.py", work / f"{name}.py")
        shutil.copyfile(source / "parameters.json", work / "parameters.json")
        for program, output in tasks.items():
            result = subprocess.run(
                [sys.executable, f"{program}.py"],
                cwd=work,
                check=True,
                stdout=subprocess.PIPE,
                text=True,
            )
            path = work / f"{output}.json"
            if program in ("policy", "corollaries"):
                path.write_text(result.stdout, encoding="utf-8")
            expected = source / path.name
            data = json.loads(path.read_text(encoding="utf-8"))
            if expected.exists():
                compare(json.loads(expected.read_text(encoding="utf-8")), data, output)
                print(f"{output} matches the reference output", flush=True)
            else:
                print(f"{output} passed internal checks", flush=True)
        for figure in ("cycle", "stocks", "paths"):
            for suffix in (".pdf", ".png"):
                path = work / "figures" / (figure + suffix)
                if not path.is_file() or path.stat().st_size < 1024:
                    raise ValueError(f"Missing or empty figure {path.name}")
        destination.mkdir(exist_ok=True)
        for name in tasks.values():
            shutil.copyfile(work / f"{name}.json", destination / f"{name}.json")
        shutil.copytree(work / "figures", destination / "figures", dirs_exist_ok=True)


if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    rebuild(here, here / "replicated")
