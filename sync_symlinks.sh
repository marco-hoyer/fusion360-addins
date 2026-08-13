#!/usr/bin/env bash
#
# sync_symlinks.sh
# -----------------
# Symlinks every script/add-in folder from this repo into the Fusion 360
# API directory so Fusion can find them - without copying files. Changes in
# the repo are therefore visible in Fusion immediately.
#
# Convention: every subfolder in the repo root that contains a .py file of
# the same name (e.g. BeeHousePattern/BeeHousePattern.py) is a candidate.
# If the folder also contains a <name>.manifest with "type": "addin", it's
# treated as an add-in (-> API/AddIns), otherwise as a script (-> API/Scripts).
#
# USAGE:
#   ./sync_symlinks.sh              Link everything (creates/repairs symlinks)
#   ./sync_symlinks.sh --dry-run    Only show what would happen
#   ./sync_symlinks.sh --remove     Remove all symlinks set by this script
#
# Real folders (not symlinks) at the target location are NEVER touched -
# only reported, so they can be checked manually.
#
# For tests (see sync_symlinks.test.sh), REPO_ROOT and FUSION_API_DIR can be
# overridden via environment variables to use a temp directory instead of
# the real Fusion installation.

set -euo pipefail

REPO_ROOT="${REPO_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"

DRY_RUN=false
REMOVE=false
for arg in "$@"; do
    case "$arg" in
        --dry-run) DRY_RUN=true ;;
        --remove) REMOVE=true ;;
        *)
            echo "Unknown option: $arg" >&2
            echo "Usage: $0 [--dry-run] [--remove]" >&2
            exit 1
            ;;
    esac
done

if [[ -n "${FUSION_API_DIR:-}" ]]; then
    API_DIR="$FUSION_API_DIR"
else
    case "$(uname -s)" in
        Darwin)
            API_DIR="$HOME/Library/Application Support/Autodesk/Autodesk Fusion 360/API"
            ;;
        *)
            echo "Error: this script currently only supports macOS." >&2
            exit 1
            ;;
    esac
fi

SCRIPTS_DIR="$API_DIR/Scripts"
ADDINS_DIR="$API_DIR/AddIns"

problems=0
found_any=false

for folder in "$REPO_ROOT"/*/; do
    name="$(basename "$folder")"
    [[ "$name" == .* ]] && continue

    py_file="${folder}${name}.py"
    [[ -f "$py_file" ]] || continue
    found_any=true

    kind="scripts"
    target_dir="$SCRIPTS_DIR"
    manifest="${folder}${name}.manifest"
    if [[ -f "$manifest" ]] && grep -q '"type"[[:space:]]*:[[:space:]]*"addin"' "$manifest"; then
        kind="addins"
        target_dir="$ADDINS_DIR"
    fi

    link_path="$target_dir/$name"
    folder_abs="$(cd "$folder" && pwd)"

    if $REMOVE; then
        if [[ -L "$link_path" ]]; then
            echo "[remove] $link_path"
            $DRY_RUN || rm "$link_path"
        fi
        continue
    fi

    $DRY_RUN || mkdir -p "$target_dir"

    if [[ -L "$link_path" ]]; then
        current_target="$(readlink "$link_path")"
        if [[ "$current_target" == "$folder_abs" ]]; then
            echo "[ok]     $name ($kind) already linked correctly"
        else
            echo "[fix]    $name: symlink points elsewhere -> fixing it"
            if ! $DRY_RUN; then
                rm "$link_path"
                ln -s "$folder_abs" "$link_path"
            fi
        fi
    elif [[ -e "$link_path" ]]; then
        echo "[SKIP]   $name: a REAL folder (not a symlink) already exists at $link_path - please check/remove it manually."
        problems=$((problems + 1))
    else
        echo "[link]   $name -> $kind/"
        $DRY_RUN || ln -s "$folder_abs" "$link_path"
    fi
done

if ! $found_any; then
    echo "No script/add-in folders found in the repo (expected a folder with a matching .py file)."
fi

exit $(( problems > 0 ? 1 : 0 ))
