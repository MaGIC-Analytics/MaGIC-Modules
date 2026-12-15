#!/usr/bin/env python3
"""Embed the MaGIC branding files of this folder into the default report template.

The report must stay a single HTML file, and the module stages only the template, so the marks
and the typeface are carried inside ../magic_de_report.qmd as data URIs, in three generated
blocks between the markers

    <!-- MAGIC-BRANDING-HEADER BEGIN ... -->   ...   <!-- MAGIC-BRANDING-HEADER END -->
    <!-- MAGIC-BRANDING-FOOTER BEGIN ... -->   ...   <!-- MAGIC-BRANDING-FOOTER END -->
    <!-- MAGIC-BRANDING-FONTS BEGIN ... -->    ...   <!-- MAGIC-BRANDING-FONTS END -->

Never edit those blocks by hand; edit the files here and run this script. The quarto/report
nf-test checks that the blocks decode to exactly the files of this folder.

Files used (all unmodified copies of the core's branding set):
    MaGIC_Logo_0f344c.svg     wordmark, navy, report header on light backgrounds
    MaGIC_Logo_KO.svg         wordmark, white knock-out, report header in dark mode
    MaGIC_LockUp_0f344c.png   lock-up, navy, footer on light backgrounds (754 x 369 px)
    MaGIC_LockUp_KO.png       lock-up, white knock-out, footer in dark mode (754 x 369 px)
    MaGIC_Icon_0f344c.svg     icon, navy, favicon
    font/Yantramanav-Regular.ttf, font/Yantramanav-Bold.ttf   typeface, weights 400 and 700
    font/OFL.txt              SIL Open Font License 1.1 of the typeface (ship it with the fonts)

The lock-ups are PNG, not SVG: the available vector lock-up spells its tagline "Genomic" (the core
is the Molecular and Genomics Informatics Core); the PNG lock-up is correct. The footer shows the
lock-up 64 px high (about 131 px wide), so 754 px of width stays sharp at high pixel densities.
Use an SVG lock-up again only once one with the correct tagline exists (change the two entries and
the MIME type in blocks() below).

To replace a mark: overwrite the file of the same name (keep the file name) and run this script.
To add or replace a font weight: put the TTF in font/, edit FONT_WEIGHTS below and run this script.

Usage (standard library only, Python 3.8 or later):
    python3 embed_branding.py            rewrite the blocks of ../magic_de_report.qmd
    python3 embed_branding.py --check    exit 1 if the blocks are not in step with the files
"""

import base64
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
TEMPLATE = os.path.join(HERE, "..", "magic_de_report.qmd")
FONT_WEIGHTS = ((400, "font/Yantramanav-Regular.ttf"), (700, "font/Yantramanav-Bold.ttf"))
NAME = "Molecular and Genomics Informatics Core"


def uri(rel, mime):
    with open(os.path.join(HERE, rel), "rb") as handle:
        return "data:%s;base64,%s" % (mime, base64.b64encode(handle.read()).decode("ascii"))


def svg(rel):
    return uri(rel, "image/svg+xml")


def png(rel):
    return uri(rel, "image/png")


def blocks():
    return {
        "HEADER": "\n".join([
            '<div id="magic-brand-header">',
            '<span class="magic-mark magic-mark-logo magic-mark-navy"><img alt="MaGIC" src="%s"></span>' % svg("MaGIC_Logo_0f344c.svg"),
            '<span class="magic-mark magic-mark-logo magic-mark-ko"><img alt="MaGIC" src="%s"></span>' % svg("MaGIC_Logo_KO.svg"),
            "</div>",
            '<script>(function () { var l = document.createElement("link"); l.rel = "icon"; l.type = "image/svg+xml";',
            '  l.href = "%s"; document.head.appendChild(l); })();</script>' % svg("MaGIC_Icon_0f344c.svg"),
        ]),
        "FOOTER": "\n".join([
            '<div class="magic-footer" id="magic-footer">',
            '<span class="magic-mark magic-mark-lockup magic-mark-navy"><img alt="MaGIC, %s" src="%s"></span>' % (NAME, png("MaGIC_LockUp_0f344c.png")),
            '<span class="magic-mark magic-mark-lockup magic-mark-ko"><img alt="MaGIC, %s" src="%s"></span>' % (NAME, png("MaGIC_LockUp_KO.png")),
            "</div>",
        ]),
        "FONTS": "\n".join(["<style>"] + [
            '@font-face { font-family: "Yantramanav"; font-style: normal; font-weight: %d; font-display: swap; src: url(%s) format("truetype"); }'
            % (weight, uri(rel, "font/ttf")) for weight, rel in FONT_WEIGHTS] + ["</style>"]),
    }


def render(text):
    for key, body in blocks().items():
        pattern = re.compile(r"(<!-- MAGIC-BRANDING-%s BEGIN.*?-->\n)(.*?)(<!-- MAGIC-BRANDING-%s END -->)" % (key, key), re.S)
        text, count = pattern.subn(lambda m: m.group(1) + body + "\n" + m.group(3), text)
        if count != 1:
            sys.exit("embed_branding.py: the template has %d MAGIC-BRANDING-%s block(s), expected 1" % (count, key))
    return text


def main(argv):
    if argv not in ([], ["--check"]):
        sys.exit(__doc__)
    with open(TEMPLATE, encoding="utf-8") as handle:
        current = handle.read()
    wanted = render(current)
    if argv == ["--check"]:
        if wanted != current:
            print("embed_branding.py: the branding blocks of magic_de_report.qmd are not in step with %s; run embed_branding.py" % HERE)
            return 1
        print("embed_branding.py: branding blocks in step")
        return 0
    if wanted != current:
        with open(TEMPLATE, "w", encoding="utf-8") as handle:
            handle.write(wanted)
        print("embed_branding.py: branding blocks rewritten")
    else:
        print("embed_branding.py: branding blocks already in step")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
