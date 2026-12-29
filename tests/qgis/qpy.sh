#!/bin/bash
app=${QAPP:-/Applications/QGIS.app}; P=$(dirname $(find "$app/Contents/Resources" -name proj.db | head -1))
exec env -u PYTHONPATH -u PYTHONHOME -u GDAL_DATA -u GDAL_DRIVER_PATH PROJ_DATA=$P PROJ_LIB=$P QT_QPA_PLATFORM=${QPA:-offscreen} "$app/Contents/MacOS/python" "$@" </dev/null
