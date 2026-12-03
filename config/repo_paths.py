"""Path roots for this repo: config/paths.env, overridden by environment variables of the same name."""
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def _load():
    vals = {}
    with open(os.path.join(ROOT, "config", "paths.env")) as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith("#") and "=" in line:
                k, v = line.split("=", 1)
                vals[k.strip()] = v.strip()
    return vals


_FILE = _load()


def get(key):
    return os.environ.get(key, _FILE[key])


REPO = ROOT
WORKSPACE = get("WORKSPACE")
COSMOS_DATA = get("COSMOS_DATA")
SCRATCH_WORK = get("SCRATCH_WORK")
CONDA_ENVS = get("CONDA_ENVS")
GEMMA_DATA = os.path.join(WORKSPACE, "get_gemma_data.nf")
PSY_H5AD = os.path.join(GEMMA_DATA, "psychencode.txt_author_false_process_samples_false", "h5ad")
