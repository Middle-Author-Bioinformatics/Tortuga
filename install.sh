#!/usr/bin/env bash
# Bootstrap Tortuga's separately maintained ITS pipeline; reuse existing software.
set -euo pipefail
SCRIPT_DIR="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
ITSME_DIR="$(dirname -- "$SCRIPT_DIR")/ITSME"
ITSME_URL="https://github.com/Middle-Author-Bioinformatics/ITSME.git"
UPDATE_ITSME=false
while [[ $# -gt 0 ]]; do
    case "$1" in
        --itsme-dir|--itsme-url)
            [[ $# -ge 2 && -n "$2" ]] || { echo "ERROR: $1 requires a value" >&2; exit 2; }
            if [[ "$1" == --itsme-dir ]]; then ITSME_DIR="$2"; else ITSME_URL="$2"; fi
            shift 2 ;;
        --update-itsme) UPDATE_ITSME=true; shift ;;
        -h|--help)
            echo "Usage: bash install.sh [--itsme-dir PATH] [--update-itsme]"
            echo "Clones missing ITSME beside Tortuga; existing installations are reused."
            echo "--update-itsme requests a fast-forward update of a clean Git checkout."
            echo "Conda software and databases follow README.md and DATABASES.md."
            exit 0 ;;
        *) echo "ERROR: Unknown option: $1" >&2; exit 2 ;;
    esac
done
command -v git >/dev/null || { echo "ERROR: git is required" >&2; exit 1; }
if [[ -f "$ITSME_DIR/itsme.v2.sh" ]]; then
    if "$UPDATE_ITSME"; then
        [[ -e "$ITSME_DIR/.git" ]] || { echo "ERROR: Existing ITSME is not a Git checkout" >&2; exit 1; }
        [[ -z "$(git -C "$ITSME_DIR" status --porcelain --untracked-files=no)" ]] || { echo "ERROR: ITSME has local changes; nothing updated" >&2; exit 1; }
        git -C "$ITSME_DIR" pull --ff-only
    else
        echo "Reusing ITSME: $ITSME_DIR"
    fi
elif [[ -e "$ITSME_DIR" || -L "$ITSME_DIR" ]]; then
    echo "ERROR: ITSME destination exists without itsme.v2.sh; nothing overwritten: $ITSME_DIR" >&2
    exit 1
else
    git clone -- "$ITSME_URL" "$ITSME_DIR"
fi
[[ -f "$ITSME_DIR/itsme.v2.sh" ]] || { echo "ERROR: ITSME entry point missing" >&2; exit 1; }
ITSME_DIR="$(cd -- "$ITSME_DIR" && pwd)"
echo "Tortuga wrapper: $SCRIPT_DIR"
echo "ITSME pipeline: $ITSME_DIR/itsme.v2.sh"
if [[ -e "$ITSME_DIR/.git" ]]; then git -C "$ITSME_DIR" rev-parse HEAD; fi
echo "Reuse existing Conda environments, or install software as described in README.md."
echo "Prepare reference databases using DATABASES.md."
echo "For a custom ITSME location, pass --itsme-script $ITSME_DIR/itsme.v2.sh"
