# Local-to-Global Symmetry

Calculation code and numerical results accompanying **A Geometric Framework for
Local-to-Global Symmetry: Global Constraints on Local Dynamics**, by Connor Terry
Weatherly and Roel Tempelaar.

The square example constructs the global symmetry group from framed local site
data, builds the corresponding representation and projectors, symmetrizes a
Hamiltonian, and calculates local-sector coupling norms and time-dependent
populations. The calculations use Clojure and a local Wolfram Engine through
Wolframite [wolframite](https://github.com/scicloj/wolframite). Python is used to launch the calculation and optionally draw plots.

Detailed mathematical documentation is forthcoming. Emacs and Org-roam are not
required. Orbital rendering and the interactive visualization are not included.

## Installation

The commands below use a macOS or Linux terminal. The launcher has been used on
macOS. Native Windows execution has not been verified.

### 1. Java (JVM)

Install a Java Development Kit (JDK), which includes the JVM needed by Clojure.
Java 21 LTS is used in the development environment. Download the appropriate
[Temurin JDK installer](https://adoptium.net/temurin/releases/?version=21) for your
operating system and processor, then run it.

On macOS with [Homebrew](https://brew.sh/), an alternative is:

```sh
brew install --cask temurin@21
```

Open a new terminal and check that Java is available:

```sh
java -version
```

If Java is not found, add the JDK's `bin` directory to `PATH`, or set `JAVA_HOME`
to its installation directory. See the Java section of the
[official Clojure installation guide](https://clojure.org/guides/install_clojure#java).

### 2. Clojure CLI

Install the **Clojure command-line tools**, which read this project's `deps.edn`.
On macOS with Homebrew:

```sh
brew trust clojure/tools
brew install clojure/tools/clojure
```

On Linux, follow the installer instructions in the
[official Clojure installation guide](https://clojure.org/guides/install_clojure#_linux_instructions).
Check the installation with:

```sh
clojure -Sdescribe
```

The project specifies Clojure **1.12.0** and Wolframite **1.1.0** in
[`deps.edn`](deps.edn). The CLI downloads these and the other Clojure dependencies
automatically on the first run. They do not need to be installed separately.
An internet connection is needed for that initial download.

### 3. Wolfram Engine

Download and install [Wolfram Engine](https://www.wolfram.com/engine/), including
`wolframscript`. Obtain the appropriate license and activate the installation
using your Wolfram ID. A developer license is available subject to Wolfram's
[license terms](https://www.wolfram.com/engine/free-license/).

Follow Wolfram's platform-specific installation and activation instructions:

- [macOS](https://support.wolfram.com/46070)
- [Linux](https://support.wolfram.com/46072)
- [Windows](https://support.wolfram.com/46069)

On macOS, the installer includes a separate `wolframscript.pkg` installer.
After installation, launch Wolfram Engine and complete the activation prompts.
Verify that the kernel runs independently of this project:

```sh
wolframscript -code '1+1'
```

The expected result is `2`.

#### J/Link configuration

The launcher searches several standard installation locations for Wolfram's
`JLink.jar`. If detection fails, set `WOLFRAM_INSTALL_PATH` to the installation
directory **containing `SystemFiles`**. For example, with the macOS Wolfram Engine
layout used during development:

```sh
export WOLFRAM_INSTALL_PATH="/Applications/Wolfram Engine.app/Contents/Resources/Wolfram Player.app/Contents"
```

For other installations, use the directory for which this file exists:

```text
<WOLFRAM_INSTALL_PATH>/SystemFiles/Links/JLink/JLink.jar
```

The launcher adds the jar to Java's classpath before starting Clojure. No manual
jar copying or symlink is needed. Use the launcher rather than invoking
`clojure -M:square` directly, since Wolframite cannot dynamically add the jar in
a command-line run.

### 4. Python and plotting dependencies

Install [Python 3](https://www.python.org/downloads/) if `python3 --version` is not
available. On macOS, it can also be installed with `brew install python`.

The launcher itself uses only Python's standard library. To generate plots,
create a virtual environment and install the packages in
[`requirements.txt`](requirements.txt):

```sh
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r requirements.txt
```

The plotting bridge uses `python3` from `PATH`. With this virtual environment
activated, it uses the installed NumPy and Matplotlib packages. An alternative
Python executable can be selected through the `ORG_PLOT_PYTHON` environment
variable.

## Run the square calculation

Download or clone the repository and change into its root directory, where
`deps.edn` is located. Generate the numerical results with:

```sh
python3 scripts/run_square.py
```

To also generate plots, activate the Python environment above and run:

```sh
python3 scripts/run_square.py --plots
```

The calculation writes data to `data/square/` and plots to `figures/`. Re-running
a command replaces its generated output files. The first run also downloads
Clojure dependencies and starts a Wolfram kernel.

The model parameters are defined in [`calculations/square.clj`](calculations/square.clj):

- Four sites with local group `C2v`, generated by a quarter-turn and translation.
- Angular-momentum truncation `lmax = 2`.
- Random Hamiltonian seed `1728`, followed by a global Reynolds average.
- Initial state in the local sector labeled `Bg` at site index `0`.
- Population monitoring at site index `1`, over `0 <= t <= 12` with 200 intervals.

Site and basis indices in the output are **zero-based**. Local irrep labels retain
the Wolfram character-table notation used by the code. Time evolution uses
`hbar = 1`; `scaled-time` is `E_* t`, using the energy scale saved in
`parameters.edn`.

## Output files

The saved numerical results can be inspected without installing Clojure or
Wolfram Engine.

| File in `data/square/` | Contents |
| --- | --- |
| `parameters.edn` | Model parameters and calculated energy scale |
| `basis.edn` | Ordered site–n–l–m basis, shared by matrices and state vectors |
| `sites.edn` | Site positions, frame orientations, and local symmetry labels |
| `global-sectors.edn` | Global sector labels and adapted-basis index ranges |
| `seed-hamiltonian-real.csv`, `seed-hamiltonian-imag.csv` | Unsymmetrized Hamiltonian |
| `hamiltonian-real.csv`, `hamiltonian-imag.csv` | Globally symmetrized Hamiltonian |
| `initial-state.csv` | Basis index and complex initial-state coefficients |
| `local-channel-norms.csv` | Frobenius norms, with final sectors as rows and initial sectors as columns |
| `populations.csv` | Time, scaled time, and final-site local-sector populations |

Hamiltonian CSV files contain numeric matrices without headers. EDN files use
Clojure's structured data notation. The `--plots` option produces
`square-hamiltonian.png`, `square-local-channels.png`, and
`square-populations.png`.

## Repository layout

- `src/my_utils/`: Group constructions, character tables, representations,
  projectors, Hamiltonians, dynamics, and plotting helpers.
- `calculations/square.clj`: Square calculation and data exports.
- `scripts/`: Command-line launcher and Python plotting scripts.
- `data/square/`: Saved numerical results.
- `figures/`: Generated plots and the included manuscript figures.
- `docs/`: Reserved for detailed documentation, currently unpopulated.

## Troubleshooting

- **`java`, `clojure`, or `python3` not found:** Check the installation and `PATH`
  in the terminal from which you run the launcher.
- **J/Link jar not found:** Set `WOLFRAM_INSTALL_PATH` as described above.
- **J/Link cannot be loaded outside a REPL:** Run through
  `python3 scripts/run_square.py` so the jar is added before Clojure starts.
