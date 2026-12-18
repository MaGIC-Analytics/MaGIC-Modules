#!/usr/bin/env bash
# rebuild_report.sh: rebuild the MaGIC report of a stage-notebook project.
#
# Calling convention (the same in the QUARTO_ASSEMBLE task and in a published tree):
#
#   cd <output root>/secondary/notebooks      # the project: _quarto.yml, index.qmd, <stage>.qmd,
#                                             # <stage>.params.yml, _freeze/<stage>/, _magic_theme/
#   bash _magic_theme/rebuild_report.sh       # no arguments, no options
#
#   - Run it in the magic-quarto-assemble image (Quarto, jq, bash, coreutils; no R, no Python),
#     with no network.
#   - The caller sets HOME, TMPDIR, XDG_CACHE_HOME, XDG_DATA_HOME and XDG_RUNTIME_DIR to writable
#     folders that Quarto's project walk never enters: outside secondary/notebooks/, or under
#     hidden names. The folders must exist.
#   - The caller has already checked that every <stage>.qmd has the md5 recorded as `hash` in
#     _freeze/<stage>/execute-results/html.json; this script does not.
#   - Exit status 0: ../report/ (secondary/report/) holds the HTML pages and nothing else, each
#     page self-contained. Non-zero: one or more lines "rebuild_report: ..." on standard error,
#     naming the stage, or the page and the reference that is not embedded.
#
# Steps:
#   1. In every _freeze/<stage>/execute-results/html.json, rewrite the two CDN script tags that
#      Quarto's Jupyter engine records for an HTML cell output (RequireJS 2.3.6 and jQuery 3.5.1
#      from cdn.jsdelivr.net) to the copies in _magic_theme/vendor/, without the integrity and
#      crossorigin attributes, and drop the MathJax 3.2.2 tag (cdnjs.cloudflare.com) that
#      plotly's Python renderer adds to a figure (LaTeX in plotly labels then shows as text).
#      The text of each tag is replaced as a whole; nothing else in the file changes (the `hash`
#      stays), and a file without the tags is not written, so a second run changes nothing. A
#      remote reference left in a freeze entry's includes stops the run; URL-like strings inside
#      an inline plotly.js (any version, recognised by its banner) are not references.
#   2. quarto render (the whole project; _quarto.yml has execute: freeze: true and
#      embed-resources: true). Pandoc embeds a script a page names by a path relative to the
#      page's own .qmd, not to the project; every page is a .qmd of this folder, beside
#      _magic_theme/, so the rewritten tags name _magic_theme/vendor/<file>. The scripts end up
#      inline in each page.
#   3. Remove ../report/site_libs and ../report/search.json, which Quarto writes even with search
#      off and which no page refers to. In the site map of every page (the footer's
#      data-magic-sitemap element), mark the page's own entry with aria-current="page". When
#      _quarto.yml names a landing stage (a line "magic-landing: <stage>"), copy that stage's
#      page to index.html, so that the report opens on it. Then ../report/ must hold HTML files
#      only.
#   4. Check every page of ../report/ for self-containment (the rules are in GUARD below).
set -euo pipefail

prog="rebuild_report"
fail() {
    echo "$prog: $*" >&2
    exit 1
}

theme="_magic_theme"
[ -f _quarto.yml ] || fail "run this script from the notebook project folder (secondary/notebooks/, with _quarto.yml)"
for f in "$theme/vendor/require.min.js" "$theme/vendor/jquery.min.js"; do
    [ -f "$f" ] || fail "missing $f"
done
command -v quarto >/dev/null 2>&1 || fail "quarto is not on PATH"
command -v jq >/dev/null 2>&1 || fail "jq is not on PATH"

# 1. CDN script tags of HTML cell outputs, as they appear inside the JSON strings of html.json
# (quotes escaped). Each pair: the exact tag Quarto writes, the tag that replaces it.
cdn_require='<script src=\"https://cdn.jsdelivr.net/npm/requirejs@2.3.6/require.min.js\" integrity=\"sha384-c9c+LnTbwQ3aujuU7ULEPVvgLs+Fn6fJUvIGTsuu1ZcCf11fiEubah0ttpca4ntM sha384-6V1/AdqZRWk1KAlWbKBlGhN7VG4iE/yAZcO6NZPMF8od0vukrvr0tg4qY6NSrItx\" crossorigin=\"anonymous\"></script>'
local_require="<script src=\\\"$theme/vendor/require.min.js\\\"></script>"
cdn_jquery='<script src=\"https://cdn.jsdelivr.net/npm/jquery@3.5.1/dist/jquery.min.js\" integrity=\"sha384-ZvpUoO/+PpLXR1lu4jmpXWu80pZlYUAfxl5NsBMWOEPSjUn/6Z/hRTt8+pR6L4N2\" crossorigin=\"anonymous\" data-relocate-top=\"true\"></script>'
local_jquery="<script src=\\\"$theme/vendor/jquery.min.js\\\" data-relocate-top=\\\"true\\\"></script>"
cdn_mathjax='<script src=\"https://cdnjs.cloudflare.com/ajax/libs/mathjax/3.2.2/es5/tex-svg.min.js\"></script>'

for json in _freeze/*/execute-results/html.json; do
    [ -f "$json" ] || continue
    stage="${json#_freeze/}"
    stage="${stage%%/*}"
    hash_before="$(jq -r '.hash' "$json")" || fail "stage $stage: $json is not valid JSON"
    content=''
    IFS= read -r -d '' content <"$json" || true
    rewritten="${content//"$cdn_require"/"$local_require"}"
    rewritten="${rewritten//"$cdn_jquery"/"$local_jquery"}"
    rewritten="${rewritten//"$cdn_mathjax"/}"
    if [ "$rewritten" != "$content" ]; then
        printf '%s' "$rewritten" >"$json.rewrite"
        hash_after="$(jq -r '.hash' "$json.rewrite")" || fail "stage $stage: the rewritten $json is not valid JSON"
        [ "$hash_after" = "$hash_before" ] || fail "stage $stage: the rewrite changed the hash of $json"
        mv "$json.rewrite" "$json"
        echo "$prog: stage $stage: CDN script tags rewritten to $theme/vendor/"
    fi
    remote="$(jq -r '[.result.includes // {} | .. | strings
        | gsub("<script[^>]*>\\s*/\\*\\*\\s*\\*\\s*plotly\\.js v[0-9]+\\.[0-9]+\\.[0-9]+\\s[\\s\\S]*?</script>"; "")
        | scan("https?://[^\"\\s<>]+")] | unique | join(" ")' "$json")"
    [ -z "$remote" ] || fail "stage $stage: $json includes a remote reference this rebuild does not vendor: $remote"
done

# 2. The whole project.
quarto render

# 3. Pages only; the site map's current page; the landing page.
rm -rf ../report/site_libs ../report/search.json
for page in ../report/*.html; do
    [ -f "$page" ] || continue
    name="${page##*/}"
    name="${name%.html}"
    sed -i "0,/data-magic-sitemap-page=\"$name\"/s//& aria-current=\"page\"/" "$page"
done
landing="$(sed -n 's/^magic-landing:[[:space:]]*//p' _quarto.yml)"
if [ -n "$landing" ]; then
    [[ "$landing" =~ ^[A-Za-z0-9][A-Za-z0-9_-]{0,59}$ ]] || fail "_quarto.yml: magic-landing must name a stage, not '$landing'"
    [ -f "../report/$landing.html" ] || fail "the landing stage $landing has no page ../report/$landing.html"
    cp "../report/$landing.html" ../report/index.html
    echo "$prog: index.html is the page of the landing stage $landing"
fi
extra="$(find ../report -mindepth 1 \( -type d -o ! -name '*.html' \) -print)"
[ -z "$extra" ] || fail "../report holds more than HTML pages: $extra"

# 4. Self-containment of every page. The rules (the same as the self-containment check of the
# quarto/report module tests):
#   a. every src or href of a resource tag (script, link, img, iframe, source, embed, object,
#      video, audio, track) is a data: URI or a #fragment; navigation links (<a href>) between
#      the pages, and hyperlinks in the text, are not resources and are not checked;
#   b. CSS in data:text/css URIs (base64 or percent-encoded, decoded first) and in <style>
#      elements has no @import and no url() other than a data: URI or a #fragment;
#   c. outside data: URIs and outside embedded libraries identified by their banner (an inline
#      plotly.js of any version, in a <script> tag with or without attributes, whose code holds
#      URL-like strings it never fetches here), the page has none of:
#      file:/, url(http, fonts.googleapis, cdn., site_libs, search.json, _magic_theme/;
#   d. no script (a <script> element outside embedded libraries, or a data: script URI,
#      decoded) imports an ES module from a remote host (import "//…", import("http…"),
#      import … from "https://…"), whatever the host's name.
read -r -d '' GUARD <<'JQ' || true
def strip_data: gsub("data:[^\"'\\s)]*"; "data:");
def hexval: ascii_downcase | explode | map(if . >= 97 then . - 87 else . - 48 end) | .[0] * 16 + .[1];
# percent-decoding byte by byte (enough for the ASCII the rules look for), linear in the length
def urldecode: split("%") | .[0] + (.[1:] | map(if test("^[0-9A-Fa-f]{2}") then ([.[0:2] | hexval] | implode) + .[2:] else "%" + . end) | join(""));
def library_free: gsub("<script[^>]*>\\s*/\\*\\*\\s*\\*\\s*plotly\\.js v[0-9]+\\.[0-9]+\\.[0-9]+\\s[\\s\\S]*?</script>"; "<script></script>");
def module_imports($where):
  [scan("(?:\\bimport\\s*\\(?\\s*|\\bfrom\\s*)[\"'`]((?:https?:)?//[^\"'`\\s]*)")] | .[] | .[0]
  | "remote module imported in \($where): \(.[0:120])";
def css_problems($where):
  (if test("@import") then "@import in \($where)" else empty end),
  ([scan("url\\(\\s*[\"']?\\s*([^\"')\\s]*)")] | .[] | .[0]
   | select((startswith("data:") or startswith("#")) | not)
   | "url(\(.[0:80])) in \($where)");
. as $h
| ([$h | scan("<(?:script|link|img|iframe|source|embed|object|video|audio|track)\\b[^>]*?\\s(?:src|href)\\s*=\\s*[\"']([^\"']*)[\"']")]
   | .[] | .[0] | select((startswith("data:") or startswith("#")) | not)
   | "resource not embedded: \(.[0:120])"),
  ([$h | scan("data:text/css(;base64)?,([^\"'\\s)]*)")] | .[]
   | (if .[0] then (.[1] | @base64d) else (.[1] | urldecode) end) | css_problems("a data: stylesheet")),
  ([$h | strip_data | scan("<style[^>]*>([\\s\\S]*?)</style>")] | .[] | .[0] | css_problems("a <style> element")),
  ($h | library_free | strip_data as $text
   | ["file:/", "url(http", "url(\"http", "url('http", "fonts.googleapis", "cdn.", "site_libs", "search.json", "_magic_theme/"][]
   | select(. as $p | $text | contains($p)) | "page contains \(.)"),
  ([$h | library_free | strip_data | scan("<script[^>]*>([\\s\\S]*?)</script>")] | .[] | .[0] | module_imports("a <script> element")),
  ([$h | scan("data:(?:application|text)/(?:x-)?javascript(;base64)?,([^\"'\\s)]*)")] | .[]
   | (if .[0] then (.[1] | @base64d) else (.[1] | urldecode) end) | library_free | module_imports("a data: script"))
JQ
problems=0
for page in ../report/*.html; do
    [ -f "$page" ] || continue
    found="$(jq -Rrs "$GUARD" "$page")" || fail "page ${page#../report/}: the self-containment check could not read it"
    while IFS= read -r problem; do
        [ -n "$problem" ] || continue
        echo "$prog: page ${page#../report/} is not self-contained: $problem" >&2
        problems=$((problems + 1))
    done < <(printf '%s\n' "$found" | LC_ALL=C sort -u)
done
[ "$problems" -eq 0 ] || fail "$problems reference(s) not embedded; the report is not self-contained"
echo "$prog: $(find ../report -maxdepth 1 -name '*.html' | wc -l) page(s) written to ../report, each self-contained"
