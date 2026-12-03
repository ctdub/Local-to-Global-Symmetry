"""Run from project root: python3 scripts/run_square.py [--plots].
Set WOLFRAM_INSTALL_PATH to the directory containing SystemFiles when the
installation cannot be found automatically. JLINK_JAR_PATH also accepts
that directory or a full JLink.jar path as input to this launcher. Wolfram Engine must be installed and activated.
"""
import glob
import json
import os
from pathlib import Path
import sys

root = Path(__file__).resolve().parents[1]
jar = os.environ.get("JLINK_JAR_PATH")
if jar and Path(jar).is_dir():
    jar = str(Path(jar) / "SystemFiles/Links/JLink/JLink.jar")
if not jar:
    installation = os.environ.get("WOLFRAM_INSTALL_PATH")
    if installation:
        jar = str(Path(installation) / "SystemFiles/Links/JLink/JLink.jar")
if not jar:
    patterns = [
        "/Applications/Wolfram Engine.app/Contents/Resources/Wolfram Player.app/Contents/SystemFiles/Links/JLink/JLink.jar",
        "/Applications/Mathematica.app/Contents/SystemFiles/Links/JLink/JLink.jar",
        "/usr/local/Wolfram/*/*/SystemFiles/Links/JLink/JLink.jar",
        "C:/Program Files/Wolfram Research/*/*/SystemFiles/Links/JLink/JLink.jar",
    ]
    candidates = [p for pattern in patterns for p in glob.glob(pattern)]
    jar = sorted(candidates)[-1] if candidates else None
if not jar or not Path(jar).is_file():
    sys.exit("Set JLINK_JAR_PATH to the full path of Wolfram's JLink.jar.")
jar = str(Path(jar).resolve())
# Wolframite 1.1.0 interprets both variables as installation roots
# even though JLINK_JAR_PATH sounds like a jar filename.
installation = str(Path(jar).parents[3])
os.environ["JLINK_JAR_PATH"] = installation
os.environ["WOLFRAM_INSTALL_PATH"] = installation
# Wolframite cannot add J/Link dynamically in a non-REPL command-line run.
extra_deps = '{:deps {wolfram/jlink {:local/root ' + json.dumps(jar) + '}}}'
os.chdir(root)
os.execvp("clojure", ["clojure", "-Sdeps", extra_deps, "-M:square", *sys.argv[1:]])
