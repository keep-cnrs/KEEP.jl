#!/usr/bin/env bash
# List the work-in-progress markers of the paper and of its pipeline, as file:line: text.
#   ./markers.sh            plain list (one marker per line), then a count
#   ./markers.sh --markdown the same as a Markdown table (CI job summary)
# Markers: \alter{...} (brown WIP note in the PDF), TODO, FIXME, XXX, WARNING, DRAFT, QUESTION,
# in TeX (sections, main.tex, generated tables, .sty) and Julia (main.jl, src/, web/).
# Report only: the exit status is 0 whatever is found (some markers are legitimate, e.g. the
# warning of table4.tex). old/ is not scanned (not compiled).
set -euo pipefail
cd "$(dirname "$0")"
pattern='\\alter\{|\bTODO\b|\bFIXME\b|\bXXX\b|\bWARNING\b|\bDRAFT\b|\bQUESTION\b'
files=$(ls main.tex sections/*.tex tables/*.tex *.sty main.jl src/*.jl web/*.jl 2>/dev/null)
# the definition of \alter itself is not a marker
hits=$(grep -nHE "$pattern" $files | grep -v -E '^mymacros\.sty:[0-9]+:.*\\(newcommand|renewcommand|def).*\\alter' || true)
n=$( [ -z "$hits" ] && echo 0 || printf '%s\n' "$hits" | wc -l )
if [ "${1:-}" = "--markdown" ]; then
    echo "### Work-in-progress markers ($n)"
    echo
    [ "$n" = 0 ] && exit 0
    echo "| location | text |"
    echo "|---|---|"
    printf '%s\n' "$hits" | while IFS= read -r h; do
        loc=$(cut -d: -f1,2 <<<"$h"); txt=$(cut -d: -f3- <<<"$h" | sed -E 's/^[[:space:]]+//; s/\|/\\|/g' | cut -c1-160)
        echo "| \`$loc\` | $txt |"
    done
else
    [ "$n" = 0 ] || printf '%s\n' "$hits" | sed -E 's/^([^:]+:[0-9]+):[[:space:]]*/\1: /' | cut -c1-200
    echo "$n marker(s)"
fi
