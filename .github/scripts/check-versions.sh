#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="${1:-$(cd "$SCRIPT_DIR/../.." && pwd)}"

DESCRIPTION_FILE="$REPO_ROOT/DESCRIPTION"
QUARTO_FILE="$REPO_ROOT/inst/quarto/pixelatorES.qmd"
CHANGELOG_FILE="$REPO_ROOT/CHANGELOG.md"

for f in "$DESCRIPTION_FILE" "$QUARTO_FILE" "$CHANGELOG_FILE"; do
  if [[ ! -f "$f" ]]; then
    echo "Error: Required file not found: $f" >&2
    exit 1
  fi
done

desc_version="$(
  awk '
    { sub(/\r$/, "") }
    /^Version:[[:space:]]*/ {
      sub(/^Version:[[:space:]]*/, "")
      sub(/[[:space:]]*$/, "")
      print
      exit
    }
  ' "$DESCRIPTION_FILE"
)"

qmd_subtitle="$(
  awk -v sq="'" '
    { sub(/\r$/, "") }
    NR == 1 && /^---[[:space:]]*$/ { in_yaml = 1; next }
    in_yaml && /^(---|\.\.\.)[[:space:]]*$/ { exit }
    in_yaml && /^subtitle:[[:space:]]*/ {
      sub(/^subtitle:[[:space:]]*/, "")
      sub(/[[:space:]]*$/, "")
      if (length($0) >= 2 &&
          ((substr($0, 1, 1) == "\"" && substr($0, length($0), 1) == "\"") ||
           (substr($0, 1, 1) == sq && substr($0, length($0), 1) == sq))) {
        $0 = substr($0, 2, length($0) - 2)
      }
      print
      exit
    }
  ' "$QUARTO_FILE"
)"

changelog_version="$(
  awk '
    { sub(/\r$/, "") }
    /^## \[[Uu]nreleased\]/ { next }
    /^## \[[^]]+\]/ {
      sub(/^## \[/, "")
      sub(/\].*$/, "")
      print
      exit
    }
  ' "$CHANGELOG_FILE"
)"

echo "Detected version strings:"
echo "  DESCRIPTION                 : ${desc_version:-<missing>}"
echo "  inst/quarto/pixelatorES.qmd : ${qmd_subtitle:-<missing>}"
echo "  CHANGELOG.md                : ${changelog_version:-<missing>}"

failed=0

if [[ -z "$desc_version" ]] || [[ ! "$desc_version" =~ ^[0-9]+\.[0-9]+\.[0-9]+([.-][0-9A-Za-z.]+)?$ ]]; then
  echo "Error: Invalid or missing Version in DESCRIPTION: '${desc_version}'" >&2
  failed=1
fi

expected_subtitle="v${desc_version}"
if [[ "$qmd_subtitle" != "$expected_subtitle" ]]; then
  echo "Error: inst/quarto/pixelatorES.qmd subtitle ('${qmd_subtitle}') does not match expected '${expected_subtitle}'." >&2
  failed=1
fi

if [[ "$changelog_version" != "$desc_version" ]]; then
  echo "Error: Latest released version in CHANGELOG.md ('${changelog_version}') does not match DESCRIPTION ('${desc_version}')." >&2
  failed=1
fi

if [[ "${GITHUB_REF_TYPE:-}" == "tag" ]]; then
  tag_name="${GITHUB_REF_NAME:-${GITHUB_REF#refs/tags/}}"
  echo "  Git tag                     : ${tag_name:-<missing>}"
  expected_tag="v${desc_version}"
  if [[ "$tag_name" != "$expected_tag" ]]; then
    echo "Error: Git tag ('${tag_name}') does not match expected '${expected_tag}'." >&2
    failed=1
  fi
fi

if [[ "$failed" -ne 0 ]]; then
  exit 1
fi

echo "All version strings match (${desc_version})."
