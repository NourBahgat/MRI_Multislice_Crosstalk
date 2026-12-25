
from pathlib import Path
import inspect
import importlib
import sys
import json
import traceback

ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "results" / "validation" / "project_inspection.txt"

MODULES = [
    "src.pulses",
    "src.bloch",
    "src.sequence",
]

def write_section(f, title, content):
    f.write("\n\n")
    f.write("=" * 80 + "\n")
    f.write(title + "\n")
    f.write("=" * 80 + "\n")
    f.write(str(content) + "\n")

with OUTPUT.open("w", encoding="utf-8") as f:
    write_section(f, "PYTHON ENVIRONMENT", sys.version)
    write_section(f, "PROJECT ROOT", ROOT)

    for package in ["numpy", "scipy", "matplotlib", "pypulseq", "pytest"]:
        try:
            module = importlib.import_module(package)
            version = getattr(module, "__version__", "unknown")
            write_section(f, package, version)
        except Exception:
            write_section(f, package, traceback.format_exc())

    for module_name in MODULES:
        try:
            module = importlib.import_module(module_name)
            write_section(f, "MODULE: " + module_name,
                          inspect.getsource(module))
        except Exception:
            write_section(f, "MODULE ERROR: " + module_name,
                          traceback.format_exc())

    for relative in [
        "requirements.txt",
        "results/g180.json",
        "README.md",
    ]:
        path = ROOT / relative
        if path.exists():
            write_section(f, "FILE: " + relative,
                          path.read_text(encoding="utf-8"))

    tests_dir = ROOT / "tests"
    if tests_dir.exists():
        for path in sorted(tests_dir.glob("*.py")):
            write_section(f, "TEST FILE: " + str(path.relative_to(ROOT)),
                          path.read_text(encoding="utf-8"))

print("Inspection complete.")
print("Output:", OUTPUT)
