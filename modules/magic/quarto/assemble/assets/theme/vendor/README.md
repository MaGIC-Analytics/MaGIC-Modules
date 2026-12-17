# Vendored scripts

When a Python cell returns HTML (a pandas DataFrame as the cell's value, `IPython.display.HTML`),
Quarto's Jupyter engine stores in the stage's freeze entry an `include-in-header` with two
script tags from `cdn.jsdelivr.net`. `../rebuild_report.sh` rewrites those tags to the files
here, so that the render embeds them and every page stays self-contained without a network.

| File | Source (the URL of Quarto's tag) | Size | Subresource integrity (sha384) |
|---|---|---|---|
| `require.min.js` | `https://cdn.jsdelivr.net/npm/requirejs@2.3.6/require.min.js` (RequireJS 2.3.6, minified by jsDelivr) | 18,118 bytes | `sha384-c9c+LnTbwQ3aujuU7ULEPVvgLs+Fn6fJUvIGTsuu1ZcCf11fiEubah0ttpca4ntM` (the first of the two values in Quarto's tag) |
| `jquery.min.js` | `https://cdn.jsdelivr.net/npm/jquery@3.5.1/dist/jquery.min.js` (jQuery 3.5.1) | 89,476 bytes | `sha384-ZvpUoO/+PpLXR1lu4jmpXWu80pZlYUAfxl5NsBMWOEPSjUn/6Z/hRTt8+pR6L4N2` |

Both files are byte-for-byte the downloads, and each matches the `integrity` value of Quarto
1.11.9's own tag. The `QUARTO_ASSEMBLE` tests recompute both hashes and compare them with the
`integrity` values of a freeze entry written by the current Python tier image, so a Quarto
version that names other files fails the tests.

Licences (MIT), verbatim:

| File | Covers | Taken from |
|---|---|---|
| `LICENSE-requirejs.txt` | `require.min.js` ("RequireJS 2.3.6 Copyright jQuery Foundation and other contributors", file header) | `LICENSE` of the requirejs repository at tag `2.3.6` (`https://raw.githubusercontent.com/requirejs/requirejs/2.3.6/LICENSE`) |
| `LICENSE-jquery.txt` | `jquery.min.js` ("jQuery v3.5.1, (c) JS Foundation and other contributors", file header) | `LICENSE.txt` of the npm package `jquery@3.5.1` (`https://cdn.jsdelivr.net/npm/jquery@3.5.1/LICENSE.txt`) |
