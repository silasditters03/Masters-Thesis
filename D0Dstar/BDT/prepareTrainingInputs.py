import json
from pathlib import Path
from random import Random

bdt = Path(__file__).resolve().parent
project = bdt.parent

config = json.loads((bdt / "config_dstar_training_export.json").read_text())
config["hf-tree-creator-dstar-to-d0-pi"]["selectionFlagDstarToD0Pi"] = "false"
(bdt / "config_dstar_training_rejected.json").write_text(
    json.dumps(config, indent=2) + "\n"
)

files = [
    line.strip()
    for line in (project / "input_files.txt").read_text().splitlines()
    if line.strip()
]
if len(files) != 200 or len(set(files)) != 200:
    raise ValueError("Expected 200 unique AO2D paths in input_files.txt")

Random(42).shuffle(files)

inputs = bdt / "inputs"
inputs.mkdir(exist_ok=True)
for name, group in (
    ("train", files[:120]),
    ("tune", files[120:160]),
    ("test", files[160:]),
):
    (inputs / f"{name}.txt").write_text("\n".join(group) + "\n")
    print(f"{name}: {len(group)} files")