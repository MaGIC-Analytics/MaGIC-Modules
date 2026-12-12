#!/usr/bin/env bash
# Replay QUARTO_REPORT's real task script under host Apptainer (PLAN.md 14.2 item 8; task 07 V4).
#
# nfx cannot do this (its image has no Apptainer), so this host script:
#   1. finds, under $NFT_WORKDIR, the newest .command.sh of the nf-test case that sets the title
#      "MAGIC apptainer replay" (test "all synthetic bundles");
#   2. copies that .command.sh and the staged inputs (the top-level links and the bundles/ directory
#      of links, with cp -a; their targets lie under $WS) into a fresh directory under
#      $WS/.nfx-home/apptainer/task_07/, and nothing the first run produced;
#   3. runs it with apptainer exec --cleanenv --no-home on the read-only image;
#   4. applies the self-containment checks of the task 07 brief (section 6) to the HTML and checks
#      that the redirect directories .tmp, .cache, .local/share and .run were created there (all
#      hidden: Quarto's project walk skips only hidden paths) and that no tmp/ was.
# Exit status 0 and the HTML path on standard output on success; non-zero on any failure.
#
# Environment (all optional): WS (default: derived from this file's location), NFT_WORKDIR
# (default $WS/.nfx-home/nft/task_07), R_IMG (default ghcr.io/magic-analytics/magic-r-report:1.0.0).
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
WS="${WS:-$(cd "$here/../../../../../.." && pwd)}"
NFT_WORKDIR="${NFT_WORKDIR:-$WS/.nfx-home/nft/task_07}"
R_IMG="${R_IMG:-ghcr.io/magic-analytics/magic-r-report:1.0.0}"
TITLE="MAGIC apptainer replay"

die() { echo "apptainer_render: $*" >&2; exit 1; }
command -v apptainer >/dev/null || die "apptainer is not on PATH"
command -v python3 >/dev/null || die "python3 is not on PATH"
[[ -d "$NFT_WORKDIR" ]] || die "NFT_WORKDIR $NFT_WORKDIR does not exist (run the nf-test suite first)"

# 1. the task script of the test case (newest first)
src=""
while IFS= read -r -d '' cmd; do
    if grep -qF "$TITLE" "$cmd" && grep -qF "quarto render" "$cmd"; then src="$(dirname "$cmd")"; break; fi
done < <(find "$NFT_WORKDIR" -name .command.sh -printf '%T@ %p\0' 2>/dev/null | sort -z -r -n | cut -z -d' ' -f2-)
[[ -n "$src" ]] || die "no QUARTO_REPORT .command.sh with the title '$TITLE' under $NFT_WORKDIR"

# 2. a fresh directory with the script and the staged inputs only
base="$WS/.nfx-home/apptainer/task_07"
export APPTAINER_CACHEDIR="$base/cache"
export APPTAINER_TMPDIR="$base/tmp"
mkdir -p "$APPTAINER_CACHEDIR" "$APPTAINER_TMPDIR"
dir="$(mktemp -d "$base/replay.XXXXXX")"
cp -a "$src/.command.sh" "$dir/"
staged=0
while IFS= read -r -d '' link; do
    target="$(readlink -f "$link")"
    [[ "$target" == "$WS"/* ]] || die "staged input $(basename "$link") points outside the workspace"
    cp -a "$link" "$dir/"
    staged=$((staged + 1))
done < <(find "$src" -mindepth 1 -maxdepth 1 -type l -print0)
if [[ -d "$src/bundles" ]]; then
    cp -a "$src/bundles" "$dir/"
    while IFS= read -r -d '' link; do
        [[ "$(readlink -f "$link")" == "$WS"/* ]] || die "staged bundle $(basename "$link") points outside the workspace"
    done < <(find "$dir/bundles" -mindepth 1 -maxdepth 1 -print0)
fi
[[ $staged -ge 1 ]] || die "no staged template link found in $src"

# 3. the render under Apptainer: clean environment, no home directory, read-only image
( cd "$dir" && apptainer exec --cleanenv --no-home --bind "$WS" --pwd "$dir" \
      "docker-daemon:$R_IMG" bash -euo pipefail .command.sh ) > "$dir/replay.log" 2>&1 \
    || { tail -n 40 "$dir/replay.log" >&2; die "the task script failed under Apptainer (log: $dir/replay.log)"; }

# 4. checks
for d in .tmp .cache .local/share .run; do
    [[ -d "$dir/$d" ]] || die "redirect directory $d was not created in $dir"
done
[[ ! -e "$dir/tmp" ]] || die "a visible tmp/ was created in $dir (Quarto's project walk would enter it)"
mapfile -t htmls < <(find "$dir" -maxdepth 1 -name '*.html')
[[ ${#htmls[@]} -eq 1 ]] || die "expected exactly one HTML file in $dir, found ${#htmls[@]}"
[[ ! -e "$dir/report_files" ]] || die "report_files/ was left beside the report"
MAGIC_WS="$WS" python3 - "${htmls[0]}" "$TITLE" <<'PY' || die "self-containment checks failed for ${htmls[0]}"
import os, re, sys
path, title = sys.argv[1], sys.argv[2]
html = open(path, encoding="utf-8").read()
problems = []
for src in re.findall(r"""<(?:script|link|img|iframe|source|embed|object)\b[^>]*?\s(?:src|href)\s*=\s*["']([^"']*)["']""", html):
    if not (src.startswith("data:") or src.startswith("#")):
        problems.append("external src/href: " + src[:80])
text = re.sub(r"""data:[^"'\s)]*""", "data:", html)
# 'file:' alone hits embedded library code (Bootstrap Icons, jQuery); a file URI has 'file:/'.
for pattern in ["file:/", "url(http", 'url("http', "url('http", "fonts.googleapis", "cdn.", "report_files/", "bundles/", os.environ["MAGIC_WS"]]:
    if pattern in text:
        problems.append("contains " + pattern)
if len(html) <= 100 * 1024:
    problems.append("smaller than 100 KB")
if title not in text:
    problems.append("title missing")
if not re.search(r'data-magic-module="deseq2" data-magic-status="ok"', text):
    problems.append("deseq2 module hook missing")
for p in problems:
    print("FAIL: " + p, file=sys.stderr)
sys.exit(1 if problems else 0)
PY
echo "${htmls[0]}"
