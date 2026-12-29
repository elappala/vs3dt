#!/bin/bash
# Opens QGIS on a map of the United States with the guided setup of VS3DT. Double-click it in the Finder.
cd "$(dirname "$0")" || exit 1
app="${QGIS_APP:-$(ls -d /Applications/QGIS*.app 2>/dev/null | awk '{print length, $0}' | sort -n | head -1 | cut -d' ' -f2-)}"
if [ -z "$app" ]; then echo "QGIS was not found in /Applications. Get it from https://qgis.org"; exit 1; fi
[ -x bin/vs3dt ] || make || exit 1
open -na "$app" --env VS3DT_TOOLS="$PWD/tools" --args --nologo --noversioncheck --code "$PWD/tools/vs3dt_start.py"
