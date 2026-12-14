#!/usr/bin/env bash
# Create the declared runtimes and install ENIGMA/PEER into their own R libraries.
set -euo pipefail
ROOT="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
R_ENV=imlatools
PEER_ENV=R3.6.3
PY_ENV=imlatools
ENIGMA_SRC=""
PEER_SRC=""
CHECK_ONLY=0
SKIP_CREATE=0
REINSTALL=0
CORES=2
usage() {
    cat <<'HELP'
Usage: bash setup.sh [options]
Creates imlatools (Python/bcftools, R 4.4.3, ENIGMA, fgsea) and R3.6.3 (PEER).
ENIGMA and PEER are installed from pinned public source, not copied R binaries.
  --check-only         Check actual package APIs; do not install anything
  --skip-env-create    Use existing Conda environments
  --reinstall          Rebuild ENIGMA and PEER even if their checks pass
  --enigma-src PATH    Offline ENIGMA source directory or .tar.gz archive
  --peer-src PATH      Offline PMBio/peer source directory or .tar.gz archive
  --r-env NAME         R 4.4.3 / ENIGMA environment (default imlatools)
  --peer-env NAME      PEER environment (default R3.6.3)
  --py-env NAME        Python / bcftools environment (default imlatools)
  --cores N            PEER build jobs (default 2)
  --help               Show this help
Requires Conda; online source downloads also require curl.
METAL/MetaXcan and reference data are separate release assets; not rebuilt here.
HELP
}
die() { echo "setup: $*" >&2; exit 1; }
while (($#)); do
    case "$1" in
        --help|-h) usage; exit 0 ;;
        --check-only) CHECK_ONLY=1; shift ;;
        --skip-env-create) SKIP_CREATE=1; shift ;;
        --reinstall) REINSTALL=1; shift ;;
        --r-env|--peer-env|--py-env|--enigma-src|--peer-src|--cores)
            (($# >= 2)) && [[ -n "$2" ]] || die "Missing value for $1"
            case "$1" in
                --r-env) R_ENV="$2" ;; --peer-env) PEER_ENV="$2" ;; --py-env) PY_ENV="$2" ;;
                --enigma-src) ENIGMA_SRC="$2" ;; --peer-src) PEER_SRC="$2" ;; --cores) CORES="$2" ;;
            esac
            shift 2 ;;
        *) die "Unknown option: $1 (see --help)" ;;
    esac
done
[[ "$CORES" =~ ^[1-9][0-9]*$ ]] || die '--cores must be a positive integer'
[[ "$R_ENV" != "$PEER_ENV" && "$PY_ENV" != "$PEER_ENV" ]] || die 'PEER requires a separate R 3.6.3 environment'
CONDA="${CONDA_EXE:-}"
if [[ -z "$CONDA" ]]; then
    if [[ -x "$HOME/miniforge3/bin/conda" ]]; then CONDA="$HOME/miniforge3/bin/conda"; else CONDA=conda; fi
fi
command -v "$CONDA" >/dev/null || die 'Conda executable not found; set CONDA_EXE'
# Do not inherit a library compiled for the R version active in the parent shell.
run_in() {
    local name="$1"; shift
    env -u R_HOME -u R_LIBS -u R_LIBS_USER -u R_LIBS_SITE -u LD_LIBRARY_PATH \
        "$CONDA" run -n "$name" --no-capture-output "$@"
}
check_r() { run_in "$1" Rscript --vanilla "$ROOT/script/check_runtime.R" "$2"; }
check_python() {
    run_in "$PY_ENV" python -I -c '
import numpy, pandas, scipy, sqlalchemy
import subprocess
vcf = (b"##fileformat=VCFv4.2\n##contig=<ID=1>\n"
       b"##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
       b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
       b"1\t1\trs1\tA\tG\t.\tPASS\t.\tGT\t0/1\n")
subprocess.run(["bcftools", "+fill-tags", "-Ou", "--", "-t", "AF"],
               input=vcf, stdout=subprocess.DEVNULL, check=True)
'
    run_in "$PY_ENV" bcftools --version
}
if [[ "$CHECK_ONLY" == 1 ]]; then
    check_r "$R_ENV" enigma
    check_r "$PEER_ENV" peer
    check_python
    exit 0
fi
if [[ "$SKIP_CREATE" != 1 ]]; then
    names=("$PY_ENV" "$PEER_ENV")
    files=(imlatools R3.6.3)
    if [[ "$R_ENV" != "$PY_ENV" ]]; then
        names+=("$R_ENV")
        files+=(imlatools)
    fi
    for i in "${!names[@]}"; do
        name="${names[$i]}"
        file="${files[$i]}"
        if run_in "$name" true >/dev/null 2>&1; then
            if [[ "$file" == "imlatools" && ( "$name" == "$R_ENV" || "$name" == "$PY_ENV" ) ]] && \
               ! run_in "$name" bash -c '
                   python -I -c "import numpy, pandas, scipy, sqlalchemy" >/dev/null 2>&1 &&
                   command -v bcftools >/dev/null 2>&1 &&
                   Rscript --vanilla -e "stopifnot(requireNamespace(\"fgsea\", quietly=TRUE), requireNamespace(\"SingleCellExperiment\", quietly=TRUE), requireNamespace(\"glmnet\", quietly=TRUE))" >/dev/null 2>&1'; then
                echo "Updating existing environment $name from envs/imlatools.yml"
                env -u LD_LIBRARY_PATH "$CONDA" env update -n "$name" -f "$ROOT/envs/imlatools.yml"
            else
                echo "Using existing environment: $name (not recreated or updated)"
            fi
        else
            env -u LD_LIBRARY_PATH "$CONDA" env create -n "$name" -f "$ROOT/envs/${file}.yml"
        fi
    done
fi
# Both source acquisition and safe archive extraction use the declared Python runtime.
run_in "$PY_ENV" python -I -c 'import tarfile'
WORK="$(mktemp -d "${TMPDIR:-/tmp}/medicell-setup.XXXXXX")"
trap 'rm -rf -- "$WORK"' EXIT
prepare_source() {
    # Bash 4.2 drops set -e inside command substitutions; enforce strict checks here.
    set -euo pipefail
    local role="$1" source="$2" repo="$3" revision="$4"
    local dest="$WORK/$role"
    mkdir -p "$dest"
    if [[ -d "$source" ]]; then
        cp -a "$source/." "$dest/"
        printf '%s\n' "$dest"
        return
    fi
    if [[ -z "$source" ]]; then
        local url="https://codeload.github.com/$repo/tar.gz/$revision"
        local part="$WORK/$role.tar.gz.part"
        local attempt=0
        source="$WORK/$role.tar.gz"
        for attempt in 1 2 3; do
            rm -f -- "$part" "$source"
            if env -u LD_LIBRARY_PATH curl --fail --location --retry 2 --connect-timeout 20 --max-time 900 \
                "$url" --output "$part" >&2 &&
                run_in "$PY_ENV" python -I -c 'import gzip, sys
with gzip.open(sys.argv[1], "rb") as gz:
    while gz.read(1024 * 1024):
        pass' "$part" >&2; then
                mv -f -- "$part" "$source"
                break
            fi
            rm -f -- "$part" "$source"
            echo "setup: download attempt $attempt/3 failed for $url" >&2
            if ((attempt < 3)); then
                sleep 1
            fi
        done
        [[ -f "$source" ]] || die "Failed to download valid source archive: $url"
    fi
    [[ -f "$source" ]] || die "Source does not exist: $source"
    run_in "$PY_ENV" python -I - "$source" "$dest" <<'PY'
from pathlib import Path, PurePosixPath
import sys
import tarfile
archive, dest = sys.argv[1:]
root = Path(dest).resolve()
def inside(path):
    resolved = path.resolve()
    return resolved == root or root in resolved.parents
with tarfile.open(archive, 'r:gz') as tf:
    for member in tf.getmembers():
        path = PurePosixPath(member.name)
        target = root / member.name
        # Validate at extraction time too: earlier members may have created links.
        if (path.is_absolute() or '..' in path.parts or not inside(target) or
                not (member.isfile() or member.isdir() or member.issym())):
            raise ValueError('Unsafe source archive member: ' + member.name)
        if member.issym() and (PurePosixPath(member.linkname).is_absolute() or
                              not inside(target.parent / member.linkname)):
            raise ValueError('Unsafe source archive link: ' + member.name)
        member.mode &= 0o777
        # Older Python 3.10 lacks data_filter; the checks above cover that runtime.
        filters = {'filter': 'data'} if hasattr(tarfile, 'data_filter') else {}
        tf.extract(member, dest, **filters)
roots = list(Path(dest).iterdir())
root = roots[0] if len(roots) == 1 and roots[0].is_dir() else Path(dest)
print(root.resolve())
PY
}
if [[ "$REINSTALL" != 1 ]] && check_r "$R_ENV" enigma; then
    echo 'ENIGMA already passes its runtime check; skipping installation'
else
    source_dir="$(prepare_source enigma "$ENIGMA_SRC" WWXkenmo/ENIGMA d84722d82019de54b1dc29828853d5eaac5a6d0d)"
    [[ -f "$source_dir/DESCRIPTION" && -d "$source_dir/R" ]] || die 'Invalid ENIGMA package source'
    lib="$(run_in "$R_ENV" Rscript --vanilla -e 'cat(.Library)')"
    run_in "$R_ENV" R CMD INSTALL --library="$lib" "$source_dir"
    check_r "$R_ENV" enigma
fi
if [[ "$REINSTALL" != 1 ]] && check_r "$PEER_ENV" peer; then
    echo 'PEER already passes its native fit check; skipping installation'
else
    # Old PEER CMake/SWIG code needs CMake 3 and a legacy-compatible compiler.
    if ! run_in "$PEER_ENV" bash -c '
        test -x "$CONDA_PREFIX/bin/cmake" && test -x "$CONDA_PREFIX/bin/swig" &&
        test -x "$CONDA_PREFIX/bin/make" && test -x "$CONDA_PREFIX/bin/x86_64-conda-linux-gnu-c++" &&
        cmake --version | head -1 | grep -q "version 3\."'; then
        env -u LD_LIBRARY_PATH "$CONDA" install -y -n "$PEER_ENV" -c https://conda.anaconda.org/conda-forge \
            r-base=3.6.3 'cmake>=3.16,<4' 'swig>=4,<4.3' make \
            gcc_linux-64=9 gxx_linux-64=9 gfortran_linux-64=9 zlib
    fi
    source_dir="$(prepare_source peer "$PEER_SRC" PMBio/peer 40bc4b2cd92459ce42f44dfe279717436395f3f6)"
    [[ -f "$source_dir/CMakeLists.txt" && -f "$source_dir/R/peer/DESCRIPTION" ]] || die 'Invalid PMBio/peer source'
    # Upstream hard-codes <source>/build; this is our private copy, never the user's source.
    rm -rf -- "$source_dir/build"
    mkdir "$source_dir/build"
    lib="$(run_in "$PEER_ENV" Rscript --vanilla -e 'cat(.Library)')"
    run_in "$PEER_ENV" env R_LIBS_USER="$lib" R_LIBS_SITE="$lib" bash -c '
        set -euo pipefail
        cmake -S "$1" -B "$1/build" -DBUILD_R_PACKAGE=ON -DBUILD_PYTHON_PACKAGE=OFF \
            -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_STANDARD=11 \
            -DCMAKE_SWIG_OUTDIR="$1/build/R" -DSWIG_OUTFILE_DIR="$1/build/R" \
            -DCMAKE_INSTALL_PREFIX="$1/install"
        cmake --build "$1/build" --parallel "$2"
    ' bash "$source_dir" "$CORES"
    check_r "$PEER_ENV" peer
fi
check_python
if [[ "$R_ENV" == "$PY_ENV" ]]; then
    echo "Runtime setup complete: Python/bcftools and R 4.4.3/ENIGMA in $R_ENV; PEER in $PEER_ENV"
else
    echo "Runtime setup complete: ENIGMA in $R_ENV; PEER in $PEER_ENV; Python/bcftools in $PY_ENV"
fi
