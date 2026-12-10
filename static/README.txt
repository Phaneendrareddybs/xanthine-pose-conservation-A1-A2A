3Dmol-min.js here is 3Dmol.js v2.4.2, taken from the official npm package
(https://www.npmjs.com/package/3dmol) and shipped unmodified.

It is BSD-3-Clause licensed, which permits redistribution provided the
copyright notice is kept - see 3Dmol-LICENSE.txt in this folder and the header
comment in 3Dmol-min.js, both included unchanged. Do not delete them.

This folder is named static/ because Streamlit serves it at /app/static/ when
enableStaticServing is on (see .streamlit/config.toml). That is the only way
the 3D component iframes can reach a file from this repository. dashboard.html
loads the same file by relative path.

Both fall back to a CDN only if this copy is missing, so the 3D views work with
no internet connection.
