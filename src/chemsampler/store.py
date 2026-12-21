"""chemsampler's own folder on this machine: `$CHEMSAMPLER_HOME`, or `~/.chemsampler`.

It holds the cluster profiles (`hpc.json`), the images of the models that run
here (`sif/`, filled by `chemsampler fetch --local`) and the job folders of
fetches on a cluster (`fetch/`). Projects never hold machine paths: they read
this folder.
"""

import os
from pathlib import Path

#: The environment variable that moves the folder.
HOME_VARIABLE = "CHEMSAMPLER_HOME"


def home() -> Path:
    """chemsampler's folder: `$CHEMSAMPLER_HOME`, or `~/.chemsampler` without it."""
    named = os.environ.get(HOME_VARIABLE)
    return Path(named or "~/.chemsampler").expanduser()
